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
    ActiveWhitener whitener; // 正方差采样点白化因子，用于计算白化目标残差范数 sqrt(r^T V^-1 r)。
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
            whitener = other.whitener;
            condition_v = other.condition_v;
            condition_a = other.condition_a;
            use_exact_constraints = other.use_exact_constraints;
        }
        return *this;
    }
};

// 构建固定权重 GLS 重建模型。
// 校验 A 有限、Vwave 有限/对称/无负方差，且有效采样点数足够；不加任何正则化。
// use_exact_constraints=false 时调用 StableWhiten；=true 时将零方差且 A 行非零的采样点作为精确约束。
inline GlsChargeModel BuildGlsChargeModel(const TMatrixD& mat_a, const TMatrixD& mat_vwave,
                                          bool use_exact_constraints = false,
                                          const TVectorD* vec_bias = nullptr) {
    const int n_samples = mat_a.GetNrows();
    const int n_layers = mat_a.GetNcols();
    if (n_samples <= 0 || n_layers <= 0)
        throw std::runtime_error("BuildGlsChargeModel: invalid response dimensions");
    if (!FiniteMatrix(mat_a))
        throw std::runtime_error("BuildGlsChargeModel: response matrix A contains NaN/Inf");
    const ActiveWhitener whitener = BuildActiveWhitener(mat_vwave, n_samples, "BuildGlsChargeModel");
    if (!use_exact_constraints && int(whitener.vec_keep.size()) < n_layers)
        throw std::runtime_error("BuildGlsChargeModel: fewer positive-variance samples than layers");

    const GLSModel gls = use_exact_constraints
                             ? WhitenWithExactConstraints(mat_a, mat_vwave)
                             : StableWhiten(mat_a, mat_vwave);
    GlsChargeModel model;
    AssignMatrix(model.mat_a, mat_a);
    AssignMatrix(model.mat_m, gls.M);
    AssignMatrix(model.mat_c, gls.C);
    model.whitener = whitener;
    if (vec_bias && vec_bias->GetNrows() > 0) {
        if (vec_bias->GetNrows() != n_samples || !Finite(*vec_bias))
            throw std::runtime_error("BuildGlsChargeModel: invalid bias vector");
        AssignVector(model.vec_bias, *vec_bias);
    }
    model.condition_v = gls.conditionV;
    model.condition_a = gls.conditionA;
    model.use_exact_constraints = use_exact_constraints;
    return model;
}

// 逐事例 GLS 重建：q = M * (y - bias)，use_clip_zero=false 为 GLS_signed，true 为 GLS_clipped。
// objective_norm 为正方差子空间上的白化残差范数 sqrt(r^T V^-1 r)（无量纲）。
inline TotalChargeResult SolveTotalGls(const TVectorD& vec_y, const GlsChargeModel& model,
                                       bool use_clip_zero = false) {
    const TVectorD vec_y_corr = ApplyWaveformBias(vec_y, model.vec_bias.GetNrows() > 0 ? &model.vec_bias : nullptr);
    TVectorD vec_q = model.mat_m * vec_y_corr;
    if (use_clip_zero)
        vec_q = ClipNegativeCharge(vec_q);
    double white_norm = -1.;
    if (Finite(vec_q)) {
        const TVectorD vec_res = vec_y_corr - model.mat_a * vec_q;
        white_norm = ComputeWhitenedResidualNorm(vec_res, model.whitener);
    }
    return MakeTotalChargeResult(vec_y_corr, model.mat_a, vec_q, 1, white_norm);
}

}  // namespace total_charge
}  // namespace SimAnalysis

#endif
