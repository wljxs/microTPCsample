#ifndef MICROTPC_SIM_TOTAL_CHARGE_RESULT_AIINIT_H
#define MICROTPC_SIM_TOTAL_CHARGE_RESULT_AIINIT_H

#include "../MatrixUtils.h"

#include <TMatrixD.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace SimAnalysis {
namespace total_charge {

// ROOT TMatrixD/TVectorD 默认赋值要求尺寸一致；以下辅助先 ResizeTo 再赋值，确保模型结构体可安全拷贝赋值。
inline void AssignMatrix(TMatrixD& dst, const TMatrixD& src) {
    dst.ResizeTo(src);
    dst = src;
}

inline void AssignVector(TVectorD& dst, const TVectorD& src) {
    dst.ResizeTo(src);
    dst = src;
}

inline bool FiniteMatrix(const TMatrixD& mat) {
    for (int i_row = 0; i_row < mat.GetNrows(); ++i_row) {
        for (int i_col = 0; i_col < mat.GetNcols(); ++i_col) {
            if (!std::isfinite(mat(i_row, i_col)))
                return false;
        }
    }
    return true;
}

// 校验协方差矩阵：尺寸匹配、元素全部有限、对角元非负（禁止负方差）、数值对称。
// 不添加任何正则化或 ridge，不修改零方差物理定义；不合法时直接抛出异常。
inline std::vector<int> ValidateCovarianceMatrix(const TMatrixD& mat_v, int expected_dim,
                                                 const char* context,
                                                 double symmetry_rel_tol = 1.e-8) {
    if (expected_dim <= 0 || mat_v.GetNrows() != expected_dim || mat_v.GetNcols() != expected_dim)
        throw std::runtime_error(std::string(context) + ": covariance matrix dimension mismatch");
    double max_abs = 0.;
    std::vector<int> vec_keep;
    for (int i_row = 0; i_row < expected_dim; ++i_row) {
        for (int j_row = 0; j_row < expected_dim; ++j_row) {
            const double val = mat_v(i_row, j_row);
            if (!std::isfinite(val))
                throw std::runtime_error(std::string(context) + ": covariance matrix contains NaN/Inf");
            max_abs = std::max(max_abs, std::abs(val));
        }
        if (mat_v(i_row, i_row) < 0.)
            throw std::runtime_error(std::string(context) + ": covariance matrix has negative variance on diagonal");
        if (mat_v(i_row, i_row) > 0.)
            vec_keep.push_back(i_row);
    }
    const double sym_tol = symmetry_rel_tol * std::max(1., max_abs);
    for (int i_row = 0; i_row < expected_dim; ++i_row) {
        for (int j_row = i_row + 1; j_row < expected_dim; ++j_row) {
            if (std::abs(mat_v(i_row, j_row) - mat_v(j_row, i_row)) > sym_tol)
                throw std::runtime_error(std::string(context) + ": covariance matrix is not symmetric");
        }
    }
    return vec_keep;
}

// 正方差采样点上的 Cholesky 白化因子：S * V_active * S = L * L^T（无正则化）。
struct ActiveWhitener {
    TMatrixD mat_l_chol;        // 下三角 Cholesky 因子（n_active × n_active）。
    TVectorD vec_inv_sqrt_diag; // 对角缩放 1 / sqrt(V_ii)（n_active）。
    std::vector<int> vec_keep;  // 正方差采样点下标。

    ActiveWhitener() = default;
    ActiveWhitener(const ActiveWhitener&) = default;
    ActiveWhitener& operator=(const ActiveWhitener& other) {
        if (this != &other) {
            AssignMatrix(mat_l_chol, other.mat_l_chol);
            AssignVector(vec_inv_sqrt_diag, other.vec_inv_sqrt_diag);
            vec_keep = other.vec_keep;
        }
        return *this;
    }
};

inline ActiveWhitener BuildActiveWhitener(const TMatrixD& mat_v, int expected_dim, const char* context) {
    ActiveWhitener w;
    w.vec_keep = ValidateCovarianceMatrix(mat_v, expected_dim, context);
    const int n_active = int(w.vec_keep.size());
    if (n_active == 0)
        return w;
    w.vec_inv_sqrt_diag.ResizeTo(n_active);
    for (int i_row = 0; i_row < n_active; ++i_row)
        w.vec_inv_sqrt_diag(i_row) = 1. / std::sqrt(mat_v(w.vec_keep[i_row], w.vec_keep[i_row]));
    TMatrixD mat_v_scaled(n_active, n_active);
    for (int i_row = 0; i_row < n_active; ++i_row) {
        const int src_i = w.vec_keep[i_row];
        for (int j_row = 0; j_row < n_active; ++j_row) {
            const int src_j = w.vec_keep[j_row];
            mat_v_scaled(i_row, j_row) =
                w.vec_inv_sqrt_diag(i_row) * mat_v(src_i, src_j) * w.vec_inv_sqrt_diag(j_row);
        }
    }
    TDecompChol chol_v(mat_v_scaled);
    if (!chol_v.Decompose())
        throw std::runtime_error(std::string(context) + ": active covariance is not positive definite");
    TMatrixD mat_u_chol(chol_v.GetU());
    w.mat_l_chol.ResizeTo(n_active, n_active);
    w.mat_l_chol.Transpose(mat_u_chol);
    return w;
}

// 计算白化残差范数 sqrt(r_active^T * V_active^-1 * r_active)（无量纲）。
inline double ComputeWhitenedResidualNorm(const TVectorD& vec_res, const ActiveWhitener& w) {
    const int n_active = int(w.vec_keep.size());
    if (n_active == 0)
        return 0.;
    TMatrixD mat_r_scaled(n_active, 1);
    for (int i_row = 0; i_row < n_active; ++i_row)
        mat_r_scaled(i_row, 0) = w.vec_inv_sqrt_diag(i_row) * vec_res(w.vec_keep[i_row]);
    const TMatrixD mat_r_white = TriangularSolve(w.mat_l_chol, mat_r_scaled, true);
    double sum_sq = 0.;
    for (int i_row = 0; i_row < n_active; ++i_row)
        sum_sq += mat_r_white(i_row, 0) * mat_r_white(i_row, 0);
    return std::sqrt(sum_sq);
}

// 总波形重建多层（常用五层）电荷的统一返回结果。
// 单位约定：
// - vec_q / q_total：与响应矩阵 A 归一化一致（通常为雪崩电子数 e）；
// - wave_res_rms：与输入波形同单位（ADC 或模拟幅度 fC），定义在全采样点上；
// - objective_norm：各方法实际最小化的目标残差范数：
//   * OLS / NNLS：有效采样点 [first_sample, n_samples) 上的 ||y_corr - A*q||_2（同波形单位）；
//   * GLS / GLSNNLS / LCMV / FGLS：正方差子空间上的白化残差范数 sqrt(r^T V^-1 r)（无量纲）。
struct TotalChargeResult {
    TVectorD vec_q;            // 各层重建电荷向量，长度等于 A 的列数。
    double q_total = 0.;       // 各层重建电荷之和。
    double wave_res_rms = 0.;  // 全采样点原始波形残差 y_corr - A * vec_q 的均方根。
    double objective_norm = 0.; // 各方法实际优化目标残差范数（见上方单位约定）。
    int n_iter = 1;            // 实际迭代次数（闭式线性解为 1；NNLS/GLSNNLS/FGLS 为真实内部迭代数）。
    bool is_valid = false;     // 求解是否收敛且数值有限。
    std::string status_message; // 失败或未收敛时的诊断说明（成功时为空）。

    TotalChargeResult() = default;
    TotalChargeResult(const TotalChargeResult&) = default;
    TotalChargeResult& operator=(const TotalChargeResult& other) {
        if (this != &other) {
            AssignVector(vec_q, other.vec_q);
            q_total = other.q_total;
            wave_res_rms = other.wave_res_rms;
            objective_norm = other.objective_norm;
            n_iter = other.n_iter;
            is_valid = other.is_valid;
            status_message = other.status_message;
        }
        return *this;
    }
};

// 校验偏置向量并计算扣除偏置后的有效观测波形 y_corr = y - bias。
inline TVectorD ApplyWaveformBias(const TVectorD& vec_y, const TVectorD* vec_bias) {
    if (!Finite(vec_y))
        throw std::runtime_error("TotalCharge: input waveform contains NaN/Inf");
    if (!vec_bias || vec_bias->GetNrows() == 0)
        return vec_y;
    if (vec_bias->GetNrows() != vec_y.GetNrows())
        throw std::runtime_error("TotalCharge: waveform bias dimension mismatch");
    if (!Finite(*vec_bias))
        throw std::runtime_error("TotalCharge: waveform bias contains NaN/Inf");
    return vec_y - *vec_bias;
}

// 逐层截零：保留非负电荷，不改变原始向量长度。
inline TVectorD ClipNegativeCharge(const TVectorD& vec_q) {
    TVectorD vec_clipped(vec_q);
    for (int i_layer = 0; i_layer < vec_clipped.GetNrows(); ++i_layer) {
        if (vec_clipped(i_layer) < 0.)
            vec_clipped(i_layer) = 0.;
    }
    return vec_clipped;
}

// 构造统一返回结果，同时核对电荷有限性并计算波形残差 RMS。
inline TotalChargeResult MakeTotalChargeResult(const TVectorD& vec_y_corr, const TMatrixD& mat_a,
                                               const TVectorD& vec_q, int n_iter = 1,
                                               double objective_norm = -1.,
                                               const std::string& status_msg = "") {
    TotalChargeResult res;
    res.vec_q.ResizeTo(vec_q);
    res.vec_q = vec_q;
    res.n_iter = n_iter;
    res.status_message = status_msg;
    if (!Finite(vec_q) || vec_y_corr.GetNrows() != mat_a.GetNrows() || vec_q.GetNrows() != mat_a.GetNcols()) {
        const double nan_val = std::numeric_limits<double>::quiet_NaN();
        res.q_total = nan_val;
        res.wave_res_rms = nan_val;
        res.objective_norm = nan_val;
        res.is_valid = false;
        if (res.status_message.empty())
            res.status_message = "non-finite charge or dimension mismatch";
        return res;
    }
    const TVectorD vec_res = vec_y_corr - mat_a * vec_q;
    const double res_norm = std::sqrt(vec_res.Norm2Sqr());
    res.q_total = vec_q.Sum();
    res.wave_res_rms = vec_y_corr.GetNrows() > 0 ? res_norm / std::sqrt(double(vec_y_corr.GetNrows())) : 0.;
    res.objective_norm = objective_norm >= 0. ? objective_norm : res_norm;
    res.is_valid = std::isfinite(res.q_total) && std::isfinite(res.wave_res_rms) && std::isfinite(res.objective_norm);
    if (!res.is_valid && res.status_message.empty())
        res.status_message = "non-finite summary or objective norm";
    return res;
}

}  // namespace total_charge
}  // namespace SimAnalysis

#endif
