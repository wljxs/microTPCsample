#ifndef MICROTPC_SIM_GLS_SOLVER_AIINIT_H
#define MICROTPC_SIM_GLS_SOLVER_AIINIT_H

#include "total_charge_result_AIinit.h"

namespace SimAnalysis {
namespace total_charge {

// 同方差广义最小二乘（GLS）固定重建模型：支持 StableWhiten 或 WhitenWithExactConstraints。
struct GlsChargeModel {
    TMatrixD mat_a;          // 响应矩阵 A（n_samples × n_layers）。
    TMatrixD mat_m;          // 固定重建矩阵 M（n_layers × n_samples），满足 M * A = I。
    TMatrixD mat_c;          // 电荷模型协方差 C = M * Vwave * Mᵀ。
    TVectorD vec_bias;       // 可选训练波形残差均值（空向量表示不扣均值）。
    double condition_v = 1.; // 有效 Vwave 的二范数条件数。
    double condition_a = 1.; // 白化后自由响应矩阵的二范数条件数。
    bool use_exact_constraints = false;

    GlsChargeModel() = default;
    GlsChargeModel(const GlsChargeModel&) = default;
    GlsChargeModel& operator=(const GlsChargeModel& other) {
        if (this != &other) {
            AssignMatrix(mat_a, other.mat_a);
            AssignMatrix(mat_m, other.mat_m);
            AssignMatrix(mat_c, other.mat_c);
            AssignVector(vec_bias, other.vec_bias);
            condition_v = other.condition_v;
            condition_a = other.condition_a;
            use_exact_constraints = other.use_exact_constraints;
        }
        return *this;
    }
};

// 构建固定权重 GLS 重建模型。
// use_exact_constraints=false 时调用 StableWhiten；=true 时将零方差且 A 行非零的采样点作为精确约束。
inline GlsChargeModel BuildGlsChargeModel(const TMatrixD& mat_a, const TMatrixD& mat_vwave,
                                          bool use_exact_constraints = false,
                                          const TVectorD* vec_bias = nullptr) {
    const int n_samples = mat_a.GetNrows();
    if (n_samples <= 0 || mat_a.GetNcols() <= 0 ||
        mat_vwave.GetNrows() != n_samples || mat_vwave.GetNcols() != n_samples)
        throw std::runtime_error("BuildGlsChargeModel: invalid response or covariance dimensions");
    const GLSModel gls = use_exact_constraints
                             ? WhitenWithExactConstraints(mat_a, mat_vwave)
                             : StableWhiten(mat_a, mat_vwave);
    GlsChargeModel model;
    model.mat_a.ResizeTo(mat_a);
    model.mat_a = mat_a;
    model.mat_m.ResizeTo(gls.M);
    model.mat_m = gls.M;
    model.mat_c.ResizeTo(gls.C);
    model.mat_c = gls.C;
    if (vec_bias && vec_bias->GetNrows() > 0) {
        if (vec_bias->GetNrows() != n_samples)
            throw std::runtime_error("BuildGlsChargeModel: bias dimension mismatch");
        model.vec_bias.ResizeTo(*vec_bias);
        model.vec_bias = *vec_bias;
    }
    model.condition_v = gls.conditionV;
    model.condition_a = gls.conditionA;
    model.use_exact_constraints = use_exact_constraints;
    return model;
}

// 逐事例 GLS 重建：q = M * (y - bias)，use_clip_zero=false 为 GLS_signed，true 为 GLS_clipped。
inline TotalChargeResult SolveTotalGls(const TVectorD& vec_y, const GlsChargeModel& model,
                                       bool use_clip_zero = false) {
    const TVectorD vec_y_corr = ApplyWaveformBias(vec_y, model.vec_bias.GetNrows() > 0 ? &model.vec_bias : nullptr);
    TVectorD vec_q = model.mat_m * vec_y_corr;
    if (use_clip_zero)
        vec_q = ClipNegativeCharge(vec_q);
    return MakeTotalChargeResult(vec_y_corr, model.mat_a, vec_q, 1);
}

}  // namespace total_charge
}  // namespace SimAnalysis

#endif
