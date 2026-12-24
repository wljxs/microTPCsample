#ifndef MICROTPC_SIM_NNLS_SOLVER_AIINIT_H
#define MICROTPC_SIM_NNLS_SOLVER_AIINIT_H

#include "total_charge_result_AIinit.h"

namespace SimAnalysis {
namespace total_charge {

// 无权非负最小二乘（NNLS）：min ||A*q - (y - bias)||_2^2, q >= 0。
// first_sample 指定参与拟合的起始采样点（0 表示全部采样点，1 表示 25–675 ns）。
// 底层调用 SimAnalysis::SolveNNLSLawHanson，返回真实内部迭代次数 n_iter 与有效采样点残差范数 objective_norm。
inline TotalChargeResult SolveTotalNnls(const TVectorD& vec_y, const TMatrixD& mat_a,
                                        int first_sample = 0, const TVectorD* vec_bias = nullptr,
                                        double tolerance = 1.e-12, int max_iterations = 10000) {
    const int n_samples = mat_a.GetNrows();
    const int n_layers = mat_a.GetNcols();
    if (n_samples <= 0 || n_layers <= 0 || vec_y.GetNrows() != n_samples ||
        first_sample < 0 || first_sample >= n_samples || !(tolerance > 0.) || max_iterations < 1)
        throw std::runtime_error("SolveTotalNnls: invalid dimensions or solver parameters");
    if (!FiniteMatrix(mat_a))
        throw std::runtime_error("SolveTotalNnls: response matrix A contains NaN/Inf");
    const TVectorD vec_y_corr = ApplyWaveformBias(vec_y, vec_bias);
    int n_iter = 0;
    if (first_sample == 0) {
        const auto [vec_q, res_norm] = SolveNNLSLawHanson(vec_y_corr, mat_a, tolerance, max_iterations, &n_iter);
        return MakeTotalChargeResult(vec_y_corr, mat_a, vec_q, n_iter, res_norm);
    }
    TMatrixD mat_a_sub = mat_a.GetSub(first_sample, n_samples - 1, 0, n_layers - 1);
    TVectorD vec_y_sub = vec_y_corr.GetSub(first_sample, n_samples - 1);
    const auto [vec_q, res_norm] = SolveNNLSLawHanson(vec_y_sub, mat_a_sub, tolerance, max_iterations, &n_iter);
    return MakeTotalChargeResult(vec_y_corr, mat_a, vec_q, n_iter, res_norm);
}

}  // namespace total_charge
}  // namespace SimAnalysis

#endif
