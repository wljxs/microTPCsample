#ifndef MICROTPC_SIM_OLS_SOLVER_AIINIT_H
#define MICROTPC_SIM_OLS_SOLVER_AIINIT_H

#include "total_charge_result_AIinit.h"

namespace SimAnalysis {
namespace total_charge {

// 等权最小二乘（OLS）固定重建模型：仅在 [first_sample, n_samples) 采样点上等权拟合。
struct OlsChargeModel {
    TMatrixD mat_a;         // 响应矩阵 A（n_samples × n_layers）。
    TMatrixD mat_m;         // 固定重建矩阵 M（n_layers × n_samples），前 first_sample 列恒为 0。
    TVectorD vec_bias;      // 可选训练波形残差均值（空向量表示不扣均值）。
    int first_sample = 1;   // 起始有效采样点（28 点 25 ns 网格常用 1，对应 25–675 ns）。
    double condition_a = 1.;

    OlsChargeModel() = default;
    OlsChargeModel(const OlsChargeModel&) = default;
    OlsChargeModel& operator=(const OlsChargeModel& other) {
        if (this != &other) {
            AssignMatrix(mat_a, other.mat_a);
            AssignMatrix(mat_m, other.mat_m);
            AssignVector(vec_bias, other.vec_bias);
            first_sample = other.first_sample;
            condition_a = other.condition_a;
        }
        return *this;
    }
};

// 构建 OLS 重建模型。底层复用 SimAnalysis::Whiten(A, V_ols)，要求有效采样点数 >= n_layers 且 A 满列秩。
inline OlsChargeModel BuildOlsChargeModel(const TMatrixD& mat_a, int first_sample = 1,
                                          const TVectorD* vec_bias = nullptr) {
    const int n_samples = mat_a.GetNrows();
    const int n_layers = mat_a.GetNcols();
    if (n_samples <= 0 || n_layers <= 0 || first_sample < 0 || n_samples - first_sample < n_layers)
        throw std::runtime_error("BuildOlsChargeModel: invalid response dimensions or insufficient active samples");
    if (!FiniteMatrix(mat_a))
        throw std::runtime_error("BuildOlsChargeModel: response matrix A contains NaN/Inf");
    TMatrixD mat_v_ols(n_samples, n_samples);
    for (int i_t = first_sample; i_t < n_samples; ++i_t)
        mat_v_ols(i_t, i_t) = 1.;
    const GLSModel gls = Whiten(mat_a, mat_v_ols);
    OlsChargeModel model;
    AssignMatrix(model.mat_a, mat_a);
    AssignMatrix(model.mat_m, gls.M);
    if (vec_bias && vec_bias->GetNrows() > 0) {
        if (vec_bias->GetNrows() != n_samples || !Finite(*vec_bias))
            throw std::runtime_error("BuildOlsChargeModel: invalid bias vector");
        AssignVector(model.vec_bias, *vec_bias);
    }
    model.first_sample = first_sample;
    model.condition_a = gls.conditionA;
    return model;
}

// 逐事例 OLS 重建：q = M * (y - bias)，可选逐层截零（use_clip_zero=true）。
// objective_norm 为有效采样点 [first_sample, n_samples) 上的残差 L2 范数（同波形单位）。
inline TotalChargeResult SolveTotalOls(const TVectorD& vec_y, const OlsChargeModel& model,
                                       bool use_clip_zero = false) {
    const TVectorD vec_y_corr = ApplyWaveformBias(vec_y, model.vec_bias.GetNrows() > 0 ? &model.vec_bias : nullptr);
    TVectorD vec_q = model.mat_m * vec_y_corr;
    if (use_clip_zero)
        vec_q = ClipNegativeCharge(vec_q);
    double active_res_sq = 0.;
    if (Finite(vec_q)) {
        const TVectorD vec_res = vec_y_corr - model.mat_a * vec_q;
        for (int i_t = model.first_sample; i_t < vec_res.GetNrows(); ++i_t)
            active_res_sq += vec_res(i_t) * vec_res(i_t);
    }
    return MakeTotalChargeResult(vec_y_corr, model.mat_a, vec_q, 1, std::sqrt(active_res_sq));
}

}  // namespace total_charge
}  // namespace SimAnalysis

#endif
