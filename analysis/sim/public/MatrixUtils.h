#ifndef MICROTPC_SIM_MATRIX_UTILS_H
#define MICROTPC_SIM_MATRIX_UTILS_H

#include <TDecompChol.h>
#include <TDecompSVD.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraph.h>
#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace SimAnalysis {
// matrix_tree 每条记录对应一层；A 的行是采样时间，列是层。
// 沿用线性插值、默认幅度缩放 4200 和 Y 方向反号约定。
// 要求：direction 为 0/1，samples>=1，dt>0，scale 有限；各层 t 与信号等长、有限，时间范围覆盖采样点。
inline TMatrixD BuildA(const char* path, int direction, int samples = 28,
                       double dt = 25., double scale = 4200.) {
    TDirectory::TContext context;
    TFile file_matrix(path);
    auto* t_matrix = file_matrix.Get<TTree>("matrix_tree");
    if (!t_matrix || t_matrix->GetEntries() < 1)
        throw std::runtime_error("Missing matrix_tree");
    std::vector<double>* vec_time = nullptr;
    std::vector<double>* vec_signal = nullptr;
    t_matrix->SetBranchAddress("t", &vec_time);
    t_matrix->SetBranchAddress(direction == 0 ? "sigx_conv" : "sigy_conv", &vec_signal);
    TMatrixD mat_a(samples, t_matrix->GetEntries());
    for (int i_layer = 0; i_layer < mat_a.GetNcols(); ++i_layer) {
        if (t_matrix->GetEntry(i_layer) <= 0)
            throw std::runtime_error("Cannot read template entry");
        TGraph g_signal(vec_time->size(), vec_time->data(), vec_signal->data());
        for (int i_t = 0; i_t < samples; ++i_t)
            mat_a(i_t, i_layer) = g_signal.Eval(i_t * dt) * scale * (direction == 0 ? 1. : -1.);
    }
    return mat_a;
}

// 将方阵按 (A+Aᵀ)/2 对称化，供 ROOT 对称矩阵分解使用。
// 要求：输入为有限方阵。
inline TMatrixDSym Symmetric(const TMatrixD& mat_a) {
    TMatrixDSym mat_result(mat_a.GetNrows());
    for (int i_row = 0; i_row < mat_a.GetNrows(); ++i_row) {
        for (int i_col = 0; i_col < mat_a.GetNcols(); ++i_col)
            mat_result(i_row, i_col) = .5 * (mat_a(i_row, i_col) + mat_a(i_col, i_row));
    }
    return mat_result;
}

inline bool Finite(const TVectorD& vec_a) {
    for (int i_elem = 0; i_elem < vec_a.GetNrows(); ++i_elem) {
        if (!std::isfinite(vec_a(i_elem)))
            return false;
    }
    return true;
}

// 样本逐行排列，变量（采样点或层电荷）逐列排列。
// 要求：至少一行样本，所有元素有限。
inline TVectorD Mean(const TMatrixD& mat_rows) {
    TVectorD vec_mean(mat_rows.GetNcols());
    for (int i_row = 0; i_row < mat_rows.GetNrows(); ++i_row)
        vec_mean += TVectorD(TMatrixDRow_const(mat_rows, i_row));
    vec_mean *= 1. / mat_rows.GetNrows();
    return vec_mean;
}

// 减去样本均值，以 N−1 为分母计算无偏样本协方差。
// 要求：至少两行样本，所有元素有限。
inline TMatrixD Covariance(const TMatrixD& mat_rows) {
    TVectorD vec_mean = Mean(mat_rows);
    TMatrixD mat_centered(mat_rows);
    for (int i_row = 0; i_row < mat_rows.GetNrows(); ++i_row) {
        TVectorD vec_row = TVectorD(TMatrixDRow_const(mat_rows, i_row));
        TMatrixDRow(mat_centered, i_row) = vec_row - vec_mean;
    }
    return (1. / (mat_rows.GetNrows() - 1)) * (TMatrixD(TMatrixD::kTransposed, mat_centered) * mat_centered);
}

// 要求：输入为有限方阵，方差非负；零方差变量的相关系数定义为零。
inline TMatrixD Correlation(const TMatrixD& mat_cov) {
    TMatrixD mat_corr(mat_cov);
    for (int i_row = 0; i_row < mat_corr.GetNrows(); ++i_row) {
        for (int i_col = 0; i_col < mat_corr.GetNcols(); ++i_col) {
            mat_corr(i_row, i_col) = mat_cov(i_row, i_row) > 0. && mat_cov(i_col, i_col) > 0.
                ? mat_cov(i_row, i_col) / std::sqrt(mat_cov(i_row, i_row) * mat_cov(i_col, i_col))
                : 0.;
        }
    }
    return mat_corr;
}

// 三角回代/前代只求解需要的右端，不显式求逆；ROOT Cholesky 给出 V=UᵀU。
// 要求：triangle 为三角方阵且对角元非零，rhs 行数匹配；is_lower 指明上下三角。
inline TMatrixD TriangularSolve(const TMatrixD& mat_triangle, const TMatrixD& mat_rhs, bool is_lower) {
    const int n = mat_triangle.GetNrows();
    TMatrixD mat_result(mat_rhs);
    for (int i_col = 0; i_col < mat_rhs.GetNcols(); ++i_col) {
        for (int i_step = 0; i_step < n; ++i_step) {
            const int i_row = is_lower ? i_step : n - 1 - i_step;
            for (int j_row = is_lower ? 0 : i_row + 1; j_row < (is_lower ? i_row : n); ++j_row)
                mat_result(i_row, i_col) -= mat_triangle(i_row, j_row) * mat_result(j_row, i_col);
            mat_result(i_row, i_col) /= mat_triangle(i_row, i_row);
        }
    }
    return mat_result;
}

// GLS 重建矩阵 M、电荷模型协方差 C，以及白化后的左零空间投影 N。
struct GLSModel {
    TMatrixD M, C, N;
    double conditionV, conditionA; // 输入 V 的有效子矩阵、白化后 A 的二范数条件数。
};

// 要求：A 为 m×n、m>=n>0；V 为同采样维度的有限对称矩阵，有效子块正定。
// A 满列秩；V 的零方差行及对应 A 行均为零，保留的有效行数不少于 n。
inline GLSModel Whiten(const TMatrixD& mat_a, const TMatrixD& mat_v) {
    std::vector<int> vec_keep;
    for (int i_row = 0; i_row < mat_a.GetNrows(); ++i_row) {
        if (mat_v(i_row, i_row) > 0.) {
            vec_keep.push_back(i_row); // 保留有效行。
        }
    }
    const int n_rows_active = vec_keep.size(), n_cols = mat_a.GetNcols();
    TMatrixD mat_a_active(n_rows_active, n_cols), mat_v_active(n_rows_active, n_rows_active);
    for (int i_row = 0; i_row < n_rows_active; ++i_row) {
        // 将 A 的有效行复制到 mat_a_active。
        TMatrixDRow(mat_a_active, i_row) = TVectorD(TMatrixDRow_const(mat_a, vec_keep[i_row]));
        for (int j_row = 0; j_row < n_rows_active; ++j_row)
            mat_v_active(i_row, j_row) = mat_v(vec_keep[i_row], vec_keep[j_row]);
    }
    TDecompChol chol_v(mat_v_active);
    if (!chol_v.Decompose())
        throw std::runtime_error("V is not positive definite");
    TMatrixD mat_u_chol(chol_v.GetU()); // Cholesky 上三角因子，mat_v_active=mat_u_cholᵀ*mat_u_chol。
    // mat_a_white=mat_u_chol⁻ᵀ*mat_a_active，通过三角求解实现白化。
    TMatrixD mat_a_white = TriangularSolve(TMatrixD(TMatrixD::kTransposed, mat_u_chol),
                                           mat_a_active, true);
    TDecompSVD svd_white(mat_a_white); // Awhite=Usvd*diag(vec_sigma)*Vsvdᵀ。
    if (!svd_white.Decompose())
        throw std::runtime_error("SVD failed");
    TVectorD vec_sigma(svd_white.GetSig());
    if (vec_sigma(n_cols - 1) <= vec_sigma(0) * n_rows_active * 2.3e-16)
        throw std::runtime_error("A lacks full column rank");
    const TMatrixD& mat_u_svd = svd_white.GetU(); // ROOT 给出 m×m 的完整 U，剩余列为左零空间。
    const TMatrixD& mat_v_svd = svd_white.GetV();
    TMatrixD mat_q_null; // mat_u_svd 中与响应列空间正交的列。
    if (n_rows_active > n_cols)
        mat_q_null.ResizeTo(n_rows_active, n_rows_active - n_cols);
    TMatrixD mat_m_white(n_cols, n_rows_active), mat_c(n_cols, n_cols);
    for (int i_row = 0; i_row < n_rows_active; ++i_row) {
        for (int i_col = 0; i_col < n_rows_active - n_cols; ++i_col)
            mat_q_null(i_row, i_col) = mat_u_svd(i_row, n_cols + i_col);
    }
    for (int i_row = 0; i_row < n_cols; ++i_row) {
        for (int i_col = 0; i_col < n_rows_active; ++i_col) {
            for (int i_sv = 0; i_sv < n_cols; ++i_sv)
                mat_m_white(i_row, i_col) += mat_v_svd(i_row, i_sv) * mat_u_svd(i_col, i_sv) / vec_sigma(i_sv);
                // mat_m_white=mat_v_svd*diag(1/vec_sigma)*mat_u_svdᵀ
        }
        for (int i_col = 0; i_col < n_cols; ++i_col) {
            for (int i_sv = 0; i_sv < n_cols; ++i_sv)
                mat_c(i_row, i_col) += mat_v_svd(i_row, i_sv) * mat_v_svd(i_col, i_sv) /
                                       (vec_sigma(i_sv) * vec_sigma(i_sv));
        }
    }
    TMatrixD mat_m_active = TMatrixD(TMatrixD::kTransposed,
                                     TriangularSolve(mat_u_chol,
                                                     TMatrixD(TMatrixD::kTransposed, mat_m_white), false));
    // mat_m_active=mat_m_white*mat_u_chol⁻¹
    TMatrixD mat_n_active;
    if (n_rows_active > n_cols) {
        TMatrixD mat_n_temp = TMatrixD(TMatrixD::kTransposed,
                                       TriangularSolve(mat_u_chol, mat_q_null, false));
        // mat_n_temp=mat_q_null*mat_u_chol⁻¹
        mat_n_active.ResizeTo(mat_n_temp);
        mat_n_active = mat_n_temp;
    }
    TMatrixDSymEigen eigen_v(Symmetric(mat_v_active)); // 特征值按降序排列。
    TVectorD vec_eigen(eigen_v.GetEigenValues());
    GLSModel gls_model{TMatrixD(n_cols, mat_a.GetNrows()), mat_c,
                       TMatrixD(n_rows_active - n_cols, mat_a.GetNrows()),
                       vec_eigen(0) / vec_eigen(n_rows_active - 1),
                       vec_sigma(0) / vec_sigma(n_cols - 1)};
    for (int i_row = 0; i_row < n_rows_active; ++i_row) {
        for (int i_col = 0; i_col < n_cols; ++i_col)
            gls_model.M(i_col, vec_keep[i_row]) = mat_m_active(i_col, i_row);
        for (int i_col = 0; i_col < n_rows_active - n_cols; ++i_col)
            gls_model.N(i_col, vec_keep[i_row]) = mat_n_active(i_col, i_row);
    }
    // 核对 M*A=I、N*A=0、N*V*Nᵀ=I，以及电荷估计与白化残差不相关。
    if (TMatrixD(gls_model.M * mat_a - TMatrixD(TMatrixD::kUnit, TMatrixD(n_cols, n_cols))).Abs().Max() > 1.e-9 ||
        (n_rows_active > n_cols &&
         (std::sqrt((gls_model.N * mat_a).E2Norm()) > 1.e-8 ||
          std::sqrt((gls_model.N * mat_v * TMatrixD(TMatrixD::kTransposed, gls_model.N) -
                     TMatrixD(TMatrixD::kUnit, TMatrixD(n_rows_active - n_cols, n_rows_active - n_cols))).E2Norm()) > 2.e-5 ||
          std::sqrt((gls_model.M * mat_v * TMatrixD(TMatrixD::kTransposed, gls_model.N)).E2Norm()) > 2.e-5))) {
        throw std::runtime_error("Whitening / null-space validation failed");
    }
    return gls_model;
} // 这个N比我想的有用，还想可以用看（Nb）T（Nb) 然后看协方差是不是接近I来弄

// A 为采样×层，Vwave 为波形协方差。正方差子矩阵正定，全部采样合起来能区分各层。
// 把有响应的零方差采样作为精确条件，先解决受约束的电荷分量，再白化求自由分量。
inline GLSModel WhitenWithExactConstraints(const TMatrixD& mat_a, const TMatrixD& mat_v_wave) {
    const int n_samples = mat_a.GetNrows();
    const int n_layers = mat_a.GetNcols();
    std::vector<int> vec_exact_samples;
    for (int i_sample = 0; i_sample < n_samples; ++i_sample) {
        if (mat_v_wave(i_sample, i_sample) == 0. &&
            TVectorD(TMatrixDRow_const(mat_a, i_sample)).Norm2Sqr() > 0.)
            vec_exact_samples.push_back(i_sample);
    }
    if (vec_exact_samples.empty())
        return Whiten(mat_a, mat_v_wave);

    // ===== 1. 用精确采样求特解和剩余电荷方向 =====
    const int n_exact = vec_exact_samples.size();
    TMatrixD mat_a_exact(n_exact, n_layers);
    for (int i_sample = 0; i_sample < n_exact; ++i_sample)
        TMatrixDRow(mat_a_exact, i_sample) = TVectorD(TMatrixDRow_const(mat_a, vec_exact_samples[i_sample]));
    // ROOT 的 SVD 要求行数不少于列数；转置时交换左右奇异向量的用途。
    const bool is_transposed = n_exact <= n_layers;
    const TMatrixD mat_svd_input = is_transposed ? TMatrixD(TMatrixD::kTransposed, mat_a_exact) : mat_a_exact;
    TDecompSVD svd_exact(mat_svd_input);
    if (!svd_exact.Decompose())
        throw std::runtime_error("精确采样响应 SVD 分解失败");
    const TVectorD& vec_sigma = svd_exact.GetSig();
    const TMatrixD& mat_layer_dir = is_transposed ? svd_exact.GetU() : svd_exact.GetV();
    const TMatrixD& mat_sample_dir = is_transposed ? svd_exact.GetV() : svd_exact.GetU();
    const double rank_tolerance = vec_sigma(0) * std::max(n_exact, n_layers) * 2.3e-16;
    int rank_exact = 0;
    while (rank_exact < vec_sigma.GetNrows() && vec_sigma(rank_exact) > rank_tolerance)
        ++rank_exact;
    if (rank_exact == 0)
        throw std::runtime_error("精确采样响应无有效方向");

    // 【定义】mat_m_exact 为层×采样，用 mat_a_exact 的伪逆给出特解；正方差采样列为零。
    TMatrixD mat_m_exact(n_layers, n_samples);
    for (int i_sample = 0; i_sample < n_exact; ++i_sample) {
        for (int i_layer = 0; i_layer < n_layers; ++i_layer) {
            for (int i_sv = 0; i_sv < rank_exact; ++i_sv)
                mat_m_exact(i_layer, vec_exact_samples[i_sample]) +=
                    mat_layer_dir(i_layer, i_sv) * mat_sample_dir(i_sample, i_sv) / vec_sigma(i_sv);
        }
    }
    const TMatrixD mat_identity(TMatrixD::kUnit, TMatrixD(n_samples, n_samples));
    const TMatrixD mat_after_exact = mat_identity - mat_a * mat_m_exact; // 从原观测扣除特解的回代波形。

    // ===== 2. 白化求自由电荷，再并入固定重建矩阵 =====
    const int n_free = n_layers - rank_exact;
    if (n_free > 0) {
        // 从层空间的后 n_free 列独立复制自由方向，mat_z 的尺寸为层×n_free。
        const TMatrixD mat_z = mat_layer_dir.GetSub(0, n_layers - 1, rank_exact, n_layers - 1);
        TMatrixD mat_a_free = mat_a * mat_z;
        const TVectorD vec_zero(n_free);
        for (const int i_sample : vec_exact_samples)
            TMatrixDRow(mat_a_free, i_sample) = vec_zero;
        const auto gls_free = Whiten(mat_a_free, mat_v_wave);
        const TMatrixD mat_m = mat_m_exact + mat_z * gls_free.M * mat_after_exact;
        const TMatrixD mat_v_charge = mat_m * mat_v_wave * TMatrixD(TMatrixD::kTransposed, mat_m);
        if (gls_free.N.GetNrows() == 0)
            return {mat_m, mat_v_charge, gls_free.N, gls_free.conditionV, gls_free.conditionA};
        return {mat_m, mat_v_charge, gls_free.N * mat_after_exact, gls_free.conditionV, gls_free.conditionA};
    }

    // 精确条件已确定全部电荷。正方差采样只用于白化剩余波形。
    std::vector<int> vec_pos_samples;
    for (int i_sample = 0; i_sample < n_samples; ++i_sample) {
        if (mat_v_wave(i_sample, i_sample) > 0.)
            vec_pos_samples.push_back(i_sample);
    }
    const int n_positive = vec_pos_samples.size();
    const TMatrixD mat_v_charge(n_layers, n_layers);
    if (n_positive == 0)
        return {mat_m_exact, mat_v_charge, TMatrixD(0, n_samples), 1., 1.};
    TMatrixDSym mat_v_active(n_positive);
    TMatrixD mat_res_active(n_positive, n_samples);
    for (int i_row = 0; i_row < n_positive; ++i_row) {
        TMatrixDRow(mat_res_active, i_row) =
            TVectorD(TMatrixDRow_const(mat_after_exact, vec_pos_samples[i_row]));
        for (int j_row = 0; j_row < n_positive; ++j_row)
            mat_v_active(i_row, j_row) = mat_v_wave(vec_pos_samples[i_row], vec_pos_samples[j_row]);
    }
    TDecompChol chol_v(mat_v_active);
    if (!chol_v.Decompose())
        throw std::runtime_error("有效波形协方差 Cholesky 分解失败");
    const TMatrixD mat_l_chol(TMatrixD::kTransposed, chol_v.GetU());
    const TMatrixD mat_n = TriangularSolve(mat_l_chol, mat_res_active, true);
    const TVectorD vec_eigen = TMatrixDSymEigen(mat_v_active).GetEigenValues();
    return {mat_m_exact, mat_v_charge, mat_n, vec_eigen(0) / vec_eigen(n_positive - 1), 1.};
}

// 白化前做等价的对角缩放以改善数值尺度，不加 ridge 或截断特征值。
// 输入要求同 Whiten；对角缩放仅改变数值尺度。
inline GLSModel StableWhiten(const TMatrixD& mat_a, const TMatrixD& mat_v) {
    TMatrixD mat_scale = TMatrixD(TMatrixD::kUnit, TMatrixD(mat_v.GetNrows(), mat_v.GetNrows()));
    std::vector<int> vec_keep;
    for (int i_row = 0; i_row < mat_v.GetNrows(); ++i_row)
        if (mat_v(i_row, i_row) > 0.) {
            mat_scale(i_row, i_row) = 1. / std::sqrt(mat_v(i_row, i_row));
            vec_keep.push_back(i_row);
        }
    GLSModel gls_model = Whiten(mat_scale * mat_a, mat_scale * mat_v * mat_scale);
    gls_model.M = gls_model.M * mat_scale;
    if (gls_model.N.GetNrows() > 0)
        gls_model.N = gls_model.N * mat_scale;
    // 条件数使用原始 V 的有效子矩阵，不使用缩放后的相关矩阵。
    TMatrixD mat_v_active(vec_keep.size(), vec_keep.size());
    for (int i_row = 0; i_row < int(vec_keep.size()); ++i_row)
        for (int i_col = 0; i_col < int(vec_keep.size()); ++i_col)
            mat_v_active(i_row, i_col) = mat_v(vec_keep[i_row], vec_keep[i_col]);
    TMatrixDSymEigen eigen_v(Symmetric(mat_v_active));
    TVectorD vec_eigen(eigen_v.GetEigenValues());
    gls_model.conditionV = vec_eigen(0) / vec_eigen(vec_eigen.GetNrows() - 1);
    return gls_model;
}

// 用白化方法求解 GLS 问题。
struct GLSFit {
    TVectorD charge;
    TMatrixD Vcharge;
    TVectorD residual;
    double chi2;
    int degreesOfFreedom;
};

// V 是波形协方差；返回的 Vcharge 是重建电荷的模型协方差。
// 要求：A/V 满足 Whiten 约定，waveform 有限且长度等于 A 行数；被移除零行的观测值也为零。
inline GLSFit FitGLS(const TMatrixD& mat_a, const TMatrixD& mat_v, const TVectorD& vec_waveform) {
    GLSModel gls_model = StableWhiten(mat_a, mat_v);
    TVectorD vec_q = gls_model.M * vec_waveform;
    TVectorD vec_residual = vec_waveform - mat_a * vec_q;
    // 白化会移除无信息的零方差行，这些行的观测值也必须为零。
    std::vector<int> vec_active;
    for (int i_row = 0; i_row < mat_v.GetNrows(); ++i_row) {
        if (mat_v(i_row, i_row) > 0.)
            vec_active.push_back(i_row);
    }
    TMatrixD mat_vv(vec_active.size(), vec_active.size());
    TVectorD vec_r(vec_active.size());
    for (int i_row = 0; i_row < int(vec_active.size()); ++i_row) {
        vec_r(i_row) = vec_residual(vec_active[i_row]);
        for (int i_col = 0; i_col < int(vec_active.size()); ++i_col)
            mat_vv(i_row, i_col) = mat_v(vec_active[i_row], vec_active[i_col]);
    }
    TDecompChol chol_v(Symmetric(mat_vv));
    TVectorD vec_weighted(vec_r);
    if (!chol_v.Solve(vec_weighted))
        throw std::runtime_error("GLS residual solve failed");
    return {vec_q, gls_model.C, vec_residual, vec_r * vec_weighted,
            int(vec_active.size()) - mat_a.GetNcols()};
}

struct ErrorStatistics {
    TVectorD bias, stddev, rmse;
    TMatrixD covariance, correlation;
};

// 要求：重建值与真值尺寸相同，每行一个事件，至少两个事件，所有元素有限。
inline ErrorStatistics SummarizeErrors(const TMatrixD& mat_reconstructed, const TMatrixD& mat_truth) {
    TMatrixD mat_err = mat_reconstructed - mat_truth;
    TMatrixD mat_cov = Covariance(mat_err);
    TVectorD vec_bias = Mean(mat_err), vec_sd(vec_bias.GetNrows()), vec_rmse(vec_bias.GetNrows());
    for (int i_col = 0; i_col < vec_bias.GetNrows(); ++i_col) {
        vec_sd(i_col) = std::sqrt(std::max(0., mat_cov(i_col, i_col)));
        double sum_square = 0.;
        for (int i_row = 0; i_row < mat_err.GetNrows(); ++i_row)
            sum_square += mat_err(i_row, i_col) * mat_err(i_row, i_col);
        vec_rmse(i_col) = std::sqrt(sum_square / mat_err.GetNrows());
    }
    return {vec_bias, vec_sd, vec_rmse, mat_cov, Correlation(mat_cov)};
}

struct Metrics {
    double maximum = 0., mean = 0., squares = 0.;
};

// 要求：输入满足 Correlation 的协方差约定。
inline Metrics CorrelationMetrics(const TMatrixD& mat_cov) {
    TMatrixD mat_corr = Correlation(mat_cov);
    Metrics metrics;
    int n_pairs = 0;
    for (int i_row = 0; i_row < mat_corr.GetNrows(); ++i_row) {
        for (int i_col = i_row + 1; i_col < mat_corr.GetNcols(); ++i_col) {
            double abs_corr = std::abs(mat_corr(i_row, i_col));
            metrics.maximum = std::max(metrics.maximum, abs_corr);
            metrics.mean += abs_corr;
            metrics.squares += abs_corr * abs_corr;
            ++n_pairs;
        }
    }
    if (n_pairs)
        metrics.mean /= n_pairs;
    return metrics;
}

// 沿用 AnalysisUtils 的 Lawson–Hanson 活跃集 NNLS：
// 在 q>=0 下最小化 ||A*q-waveform||₂，不加波形权重或 ridge。
// 返回电荷与残差的 L2 范数；被动集子问题使用 ROOT SVD，允许线性相关列。
// 要求：A 为非空 m×n 有限矩阵，waveform 为 m 维有限向量，tolerance>0，maximumIterations>=1。
inline std::pair<TVectorD, double> SolveNNLSLawHanson(const TVectorD& vec_waveform,
                                                      const TMatrixD& mat_a,
                                                      double tolerance = 1.e-12,
                                                      int max_iterations = 10000,
                                                      int* out_iterations = nullptr) {
    const int n_rows = mat_a.GetNrows(), n_cols = mat_a.GetNcols();
    TVectorD vec_x(n_cols);
    const TMatrixD mat_a_t(TMatrixD::kTransposed, mat_a);
    std::vector<int> vec_passive, vec_active;
    for (int i_col = 0; i_col < n_cols; ++i_col)
        vec_active.push_back(i_col);
    auto remove_index = [](std::vector<int>& vec_indices, int value) {
        vec_indices.erase(std::remove(vec_indices.begin(), vec_indices.end(), value), vec_indices.end());
    };
    const double response_norm = std::sqrt(mat_a.E2Norm());
    const double observation_norm = std::sqrt(vec_waveform.Norm2Sqr());
    int n_iterations = 0;
    TVectorD vec_w = mat_a_t * (vec_waveform - mat_a * vec_x);
    while (true) {
        int i_candidate = -1;
        // 精确拟合时，SVD/QR 舍入误差仍可能留下正梯度。
        // 使用与数值尺度有关的下限，避免零电荷列反复入集而不收敛。
        double largest_gradient = std::max(tolerance,
            64. * std::numeric_limits<double>::epsilon() * response_norm *
                (observation_norm + response_norm * std::sqrt(vec_x.Norm2Sqr())));
        for (int i_col : vec_active)
            if (vec_w(i_col) > largest_gradient) {
                largest_gradient = vec_w(i_col);
                i_candidate = i_col;
            }
        if (i_candidate < 0)
            break;
        remove_index(vec_active, i_candidate);
        vec_passive.push_back(i_candidate);
        while (!vec_passive.empty()) {
            if (++n_iterations > max_iterations)
                throw std::runtime_error("NNLS iteration limit exceeded");
            // ROOT SVD 要求行数不小于列数，补零不改变最小二乘目标。
            const int n_rows_sub = std::max(n_rows, int(vec_passive.size()));
            TMatrixD mat_response(n_rows_sub, vec_passive.size());
            TVectorD vec_observation(n_rows_sub);
            for (int i_row = 0; i_row < n_rows; ++i_row) {
                vec_observation(i_row) = vec_waveform(i_row);
                for (int i_col = 0; i_col < int(vec_passive.size()); ++i_col)
                    mat_response(i_row, i_col) = mat_a(i_row, vec_passive[i_col]);
            }
            TDecompSVD decomposition(mat_response);
            Bool_t is_ok = false;
            TVectorD vec_z = decomposition.Solve(vec_observation, is_ok);
            if (!is_ok)
                throw std::runtime_error("NNLS passive-set least squares failed");
            TVectorD vec_next(n_cols);
            bool is_positive = true;
            for (int i_col = 0; i_col < int(vec_passive.size()); ++i_col) {
                if (!std::isfinite(vec_z(i_col)))
                    throw std::runtime_error("Nonfinite NNLS subsolution");
                vec_next(vec_passive[i_col]) = vec_z(i_col);
                if (vec_z(i_col) <= 0.)
                    is_positive = false;
            }
            if (is_positive) {
                vec_x = vec_next;
                break;
            }
            double alpha = 1.;
            for (int i_col : vec_passive)
                if (vec_next(i_col) <= 0. && vec_x(i_col) - vec_next(i_col) > 0.)
                    alpha = std::min(alpha, vec_x(i_col) / (vec_x(i_col) - vec_next(i_col)));
            vec_x += alpha * (vec_next - vec_x);
            std::vector<int> vec_to_move;
            for (int i_col : vec_passive)
                if (vec_x(i_col) <= tolerance) {
                    vec_x(i_col) = 0.;
                    vec_to_move.push_back(i_col);
                }
            for (int i_col : vec_to_move) {
                remove_index(vec_passive, i_col);
                vec_active.push_back(i_col);
            }
        }
        vec_w = mat_a_t * (vec_waveform - mat_a * vec_x);
    }
    if (out_iterations)
        *out_iterations = n_iterations;
    TVectorD vec_residual = vec_waveform - mat_a * vec_x;
    return {vec_x, std::sqrt(vec_residual.Norm2Sqr())};
}

// 非负GLS：在q>=0下最小化(y-Aq)ᵀ*Vwave⁻¹*(y-Aq)，复用Lawson–Hanson NNLS。
// 要求：A为非空m×n有限矩阵，waveform为m维有限向量，Vwave为m×m有限对称正定矩阵；
// tolerance>0，maximumIterations>=1。分解失败或NNLS不收敛时抛出求解错误。
// 返回电荷与白化残差范数sqrt(rᵀ*Vwave⁻¹*r)，不是原始波形残差范数。
// 每次调用均分解Vwave；对角缩放只改善数值尺度，不加ridge或改变协方差模型。
inline std::pair<TVectorD, double> SolveGLSNNLS(const TVectorD& vec_waveform, const TMatrixD& mat_a,
                                               const TMatrixD& mat_v_wave, double tolerance = 1.e-12,
                                               int max_iterations = 10000) {
    TMatrixD mat_scale(TMatrixD::kUnit, TMatrixD(mat_v_wave.GetNrows(), mat_v_wave.GetNrows()));
    for (int i_row = 0; i_row < mat_scale.GetNrows(); ++i_row)
        mat_scale(i_row, i_row) = 1. / std::sqrt(mat_v_wave(i_row, i_row));
    TDecompChol chol_v(mat_scale * mat_v_wave * mat_scale);
    if (!chol_v.Decompose())
        throw std::runtime_error("GLS NNLS covariance is not positive definite");
    TMatrixD mat_u_chol(chol_v.GetU()); // S*Vwave*S=Ucholᵀ*Uchol。
    TMatrixD mat_l_chol(TMatrixD::kTransposed, mat_u_chol);
    TMatrixD mat_a_white = TriangularSolve(mat_l_chol, mat_scale * mat_a, true);
    TMatrixD mat_samples(vec_waveform.GetNrows(), 1);
    TMatrixDColumn(mat_samples, 0) = mat_scale * vec_waveform;
    TMatrixD mat_white_samples = TriangularSolve(mat_l_chol, mat_samples, true);
    TVectorD vec_y_white = TVectorD(TMatrixDColumn_const(mat_white_samples, 0));
    return SolveNNLSLawHanson(vec_y_white, mat_a_white, tolerance, max_iterations);
}

// 使用与实验分析相同的波形/电荷容器，响应矩阵仍为 ROOT 矩阵。
inline std::pair<std::vector<double>, double> SolveNNLSLawHanson(const std::vector<double>& vec_waveform,
                                                                 const TMatrixD& mat_a,
                                                                 double tolerance = 1.e-12,
                                                                 int max_iterations = 10000) {
    TVectorD vec_samples(vec_waveform.size(), vec_waveform.data());
    auto fit = SolveNNLSLawHanson(vec_samples, mat_a, tolerance, max_iterations);
    std::vector<double> vec_charge(fit.first.GetMatrixArray(),
                                   fit.first.GetMatrixArray() + fit.first.GetNrows());
    return {vec_charge, fit.second};
}

} // namespace SimAnalysis
#endif
