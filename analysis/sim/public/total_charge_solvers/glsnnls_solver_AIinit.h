#ifndef MICROTPC_SIM_GLSNNLS_SOLVER_AIINIT_H
#define MICROTPC_SIM_GLSNNLS_SOLVER_AIINIT_H

#include "total_charge_result_AIinit.h"

namespace SimAnalysis {
namespace total_charge {

// 协方差白化非负最小二乘（GLSNNLS）预分解模型：
// 缓存正方差采样点的 Cholesky 白化因子与白化响应 A_white = L⁻¹*S*A，
// 避免事例循环中重复分解；在满正定 Vwave 下与 SimAnalysis::SolveGLSNNLS 数值等价。
struct GlsNnlsChargeModel {
    TMatrixD mat_a;          // 原始响应矩阵 A（n_samples × n_layers）。
    TMatrixD mat_a_white;    // 白化后的响应矩阵（n_active × n_layers）。
    ActiveWhitener whitener; // 正方差采样点对角缩放与下三角 Cholesky 因子。
    TVectorD vec_bias;       // 可选训练波形残差均值（空向量表示不扣均值）。

    GlsNnlsChargeModel() = default;
    GlsNnlsChargeModel(const GlsNnlsChargeModel&) = default;
    GlsNnlsChargeModel& operator=(const GlsNnlsChargeModel& other) {
        if (this != &other) {
            AssignMatrix(mat_a, other.mat_a);
            AssignMatrix(mat_a_white, other.mat_a_white);
            whitener = other.whitener;
            AssignVector(vec_bias, other.vec_bias);
        }
        return *this;
    }
};

// 构建 GLSNNLS 预分解模型。校验 A 有限、Vwave 有限/对称/无负方差、正方差采样点数 >= n_layers 且正定，不加 ridge。
inline GlsNnlsChargeModel BuildGlsNnlsChargeModel(const TMatrixD& mat_a, const TMatrixD& mat_vwave,
                                                  const TVectorD* vec_bias = nullptr) {
    const int n_samples = mat_a.GetNrows();
    const int n_layers = mat_a.GetNcols();
    if (n_samples <= 0 || n_layers <= 0)
        throw std::runtime_error("BuildGlsNnlsChargeModel: invalid response dimensions");
    if (!FiniteMatrix(mat_a))
        throw std::runtime_error("BuildGlsNnlsChargeModel: response matrix A contains NaN/Inf");

    GlsNnlsChargeModel model;
    model.whitener = BuildActiveWhitener(mat_vwave, n_samples, "BuildGlsNnlsChargeModel");
    const int n_active = int(model.whitener.vec_keep.size());
    if (n_active < n_layers)
        throw std::runtime_error("BuildGlsNnlsChargeModel: fewer positive-variance samples than layers");

    TMatrixD mat_a_active(n_active, n_layers);
    for (int i_row = 0; i_row < n_active; ++i_row) {
        const int src_row = model.whitener.vec_keep[i_row];
        const double inv_sd = model.whitener.vec_inv_sqrt_diag(i_row);
        for (int i_col = 0; i_col < n_layers; ++i_col)
            mat_a_active(i_row, i_col) = inv_sd * mat_a(src_row, i_col);
    }
    AssignMatrix(model.mat_a_white, TriangularSolve(model.whitener.mat_l_chol, mat_a_active, true));
    AssignMatrix(model.mat_a, mat_a);
    if (vec_bias && vec_bias->GetNrows() > 0) {
        if (vec_bias->GetNrows() != n_samples || !Finite(*vec_bias))
            throw std::runtime_error("BuildGlsNnlsChargeModel: invalid bias vector");
        AssignVector(model.vec_bias, *vec_bias);
    }
    return model;
}

// 逐事例 GLSNNLS 重建：在 q >= 0 下最小化 (y_corr - A*q)ᵀ Vwave⁻¹ (y_corr - A*q)。
// 返回真实内部迭代次数 n_iter 与白化残差范数 objective_norm = sqrt(rᵀ Vwave⁻¹ r)（无量纲）。
inline TotalChargeResult SolveTotalGlsNnls(const TVectorD& vec_y, const GlsNnlsChargeModel& model,
                                           double tolerance = 1.e-12, int max_iterations = 10000) {
    if (!(tolerance > 0.) || max_iterations < 1)
        throw std::runtime_error("SolveTotalGlsNnls: invalid tolerance or max_iterations");
    const TVectorD vec_y_corr = ApplyWaveformBias(vec_y, model.vec_bias.GetNrows() > 0 ? &model.vec_bias : nullptr);
    const int n_active = int(model.whitener.vec_keep.size());
    TMatrixD mat_y_scaled(n_active, 1);
    for (int i_row = 0; i_row < n_active; ++i_row)
        mat_y_scaled(i_row, 0) = model.whitener.vec_inv_sqrt_diag(i_row) * vec_y_corr(model.whitener.vec_keep[i_row]);
    const TMatrixD mat_y_white = TriangularSolve(model.whitener.mat_l_chol, mat_y_scaled, true);
    const TVectorD vec_y_white = TVectorD(TMatrixDColumn_const(mat_y_white, 0));
    int n_iter = 0;
    const auto [vec_q, white_res_norm] =
        SolveNNLSLawHanson(vec_y_white, model.mat_a_white, tolerance, max_iterations, &n_iter);
    return MakeTotalChargeResult(vec_y_corr, model.mat_a, vec_q, n_iter, white_res_norm);
}

}  // namespace total_charge
}  // namespace SimAnalysis

#endif
