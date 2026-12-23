#ifndef MICROTPC_SIM_GLSNNLS_SOLVER_AIINIT_H
#define MICROTPC_SIM_GLSNNLS_SOLVER_AIINIT_H

#include "total_charge_result_AIinit.h"

#include <vector>

namespace SimAnalysis {
namespace total_charge {

// 协方差白化非负最小二乘（GLSNNLS）预分解模型：
// 缓存正方差采样点的对角缩放 S、Cholesky 下三角因子 L（满足 S*V*S = L*Lᵀ）及白化响应 A_white = L⁻¹*S*A，
// 避免事例循环中重复对 Vwave 做 Cholesky 分解；在满正定 Vwave 下与 SimAnalysis::SolveGLSNNLS 数值等价。
struct GlsNnlsChargeModel {
    TMatrixD mat_a;              // 原始响应矩阵 A（n_samples × n_layers）。
    TMatrixD mat_a_white;        // 白化后的响应矩阵（n_active × n_layers）。
    TMatrixD mat_l_chol;         // 对角缩放后有效协方差的下三角 Cholesky 因子（n_active × n_active）。
    TVectorD vec_inv_sqrt_diag;  // 有效采样点的对角缩放因子 1 / sqrt(V_ii)。
    TVectorD vec_bias;           // 可选训练波形残差均值（空向量表示不扣均值）。
    std::vector<int> vec_keep;   // 正方差采样点下标。

    GlsNnlsChargeModel() = default;
    GlsNnlsChargeModel(const GlsNnlsChargeModel&) = default;
    GlsNnlsChargeModel& operator=(const GlsNnlsChargeModel& other) {
        if (this != &other) {
            AssignMatrix(mat_a, other.mat_a);
            AssignMatrix(mat_a_white, other.mat_a_white);
            AssignMatrix(mat_l_chol, other.mat_l_chol);
            AssignVector(vec_inv_sqrt_diag, other.vec_inv_sqrt_diag);
            AssignVector(vec_bias, other.vec_bias);
            vec_keep = other.vec_keep;
        }
        return *this;
    }
};

// 构建 GLSNNLS 预分解模型。仅保留 V_ii > 0 的采样点，要求有效子块对称正定，不加 ridge。
inline GlsNnlsChargeModel BuildGlsNnlsChargeModel(const TMatrixD& mat_a, const TMatrixD& mat_vwave,
                                                  const TVectorD* vec_bias = nullptr) {
    const int n_samples = mat_a.GetNrows();
    const int n_layers = mat_a.GetNcols();
    if (n_samples <= 0 || n_layers <= 0 ||
        mat_vwave.GetNrows() != n_samples || mat_vwave.GetNcols() != n_samples)
        throw std::runtime_error("BuildGlsNnlsChargeModel: invalid response or covariance dimensions");
    GlsNnlsChargeModel model;
    for (int i_row = 0; i_row < n_samples; ++i_row) {
        if (mat_vwave(i_row, i_row) > 0.)
            model.vec_keep.push_back(i_row);
    }
    const int n_active = int(model.vec_keep.size());
    if (n_active < n_layers)
        throw std::runtime_error("BuildGlsNnlsChargeModel: fewer positive-variance samples than layers");

    TMatrixD mat_a_active(n_active, n_layers);
    TMatrixD mat_v_scaled(n_active, n_active);
    model.vec_inv_sqrt_diag.ResizeTo(n_active);
    for (int i_row = 0; i_row < n_active; ++i_row) {
        const int src_row = model.vec_keep[i_row];
        model.vec_inv_sqrt_diag(i_row) = 1. / std::sqrt(mat_vwave(src_row, src_row));
        for (int i_col = 0; i_col < n_layers; ++i_col)
            mat_a_active(i_row, i_col) = model.vec_inv_sqrt_diag(i_row) * mat_a(src_row, i_col);
    }
    for (int i_row = 0; i_row < n_active; ++i_row) {
        const int src_i = model.vec_keep[i_row];
        for (int j_row = 0; j_row < n_active; ++j_row) {
            const int src_j = model.vec_keep[j_row];
            mat_v_scaled(i_row, j_row) =
                model.vec_inv_sqrt_diag(i_row) * mat_vwave(src_i, src_j) * model.vec_inv_sqrt_diag(j_row);
        }
    }
    TDecompChol chol_v(mat_v_scaled);
    if (!chol_v.Decompose())
        throw std::runtime_error("BuildGlsNnlsChargeModel: active covariance is not positive definite");
    TMatrixD mat_u_chol(chol_v.GetU());
    model.mat_l_chol.ResizeTo(n_active, n_active);
    model.mat_l_chol.Transpose(mat_u_chol);
    model.mat_a_white.ResizeTo(n_active, n_layers);
    model.mat_a_white = TriangularSolve(model.mat_l_chol, mat_a_active, true);
    model.mat_a.ResizeTo(mat_a);
    model.mat_a = mat_a;
    if (vec_bias && vec_bias->GetNrows() > 0) {
        if (vec_bias->GetNrows() != n_samples)
            throw std::runtime_error("BuildGlsNnlsChargeModel: bias dimension mismatch");
        model.vec_bias.ResizeTo(*vec_bias);
        model.vec_bias = *vec_bias;
    }
    return model;
}

// 逐事例 GLSNNLS 重建：在 q >= 0 下最小化 (y_corr - A*q)ᵀ Vwave⁻¹ (y_corr - A*q)。
// 返回结果的 objective_norm 为白化残差范数 sqrt(rᵀ Vwave⁻¹ r)。
inline TotalChargeResult SolveTotalGlsNnls(const TVectorD& vec_y, const GlsNnlsChargeModel& model,
                                           double tolerance = 1.e-12, int max_iterations = 10000) {
    const TVectorD vec_y_corr = ApplyWaveformBias(vec_y, model.vec_bias.GetNrows() > 0 ? &model.vec_bias : nullptr);
    const int n_active = int(model.vec_keep.size());
    TMatrixD mat_y_scaled(n_active, 1);
    for (int i_row = 0; i_row < n_active; ++i_row)
        mat_y_scaled(i_row, 0) = model.vec_inv_sqrt_diag(i_row) * vec_y_corr(model.vec_keep[i_row]);
    const TMatrixD mat_y_white = TriangularSolve(model.mat_l_chol, mat_y_scaled, true);
    const TVectorD vec_y_white = TVectorD(TMatrixDColumn_const(mat_y_white, 0));
    const auto [vec_q, white_res_norm] = SolveNNLSLawHanson(vec_y_white, model.mat_a_white, tolerance, max_iterations);
    return MakeTotalChargeResult(vec_y_corr, model.mat_a, vec_q, 1, white_res_norm);
}

}  // namespace total_charge
}  // namespace SimAnalysis

#endif
