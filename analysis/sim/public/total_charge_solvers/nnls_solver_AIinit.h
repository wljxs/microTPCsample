#ifndef MICROTPC_SIM_NNLS_SOLVER_AIINIT_H
#define MICROTPC_SIM_NNLS_SOLVER_AIINIT_H

#include "total_charge_result_AIinit.h"

namespace SimAnalysis {
namespace total_charge {

// 无权非负最小二乘（NNLS）：min ||A*q - (y - bias)||_2^2, q >= 0。
// first_sample 指定参与拟合的起始采样点（0 表示全部采样点，1 表示 25–675 ns）。
// 底层直接调用 SimAnalysis::SolveNNLSLawHanson，不加正则化或协方差权重。
inline TotalChargeResult SolveTotalNnls(const TVectorD& vec_y, const TMatrixD& mat_a,
                                        int first_sample = 0, const TVectorD* vec_bias = nullptr,
                                        double tolerance = 1.e-12, int max_iterations = 10000) {
    const int n_samples = mat_a.GetNrows();
    const int n_layers = mat_a.GetNcols();
    if (n_samples <= 0 || n_layers <= 0 || vec_y.GetNrows() != n_samples ||
        first_sample < 0 || first_sample >= n_samples)
        throw std::runtime_error("SolveTotalNnls: invalid dimensions or first_sample");
    const TVectorD vec_y_corr = ApplyWaveformBias(vec_y, vec_bias);
    if (first_sample == 0) {
        const auto [vec_q, res_norm] = SolveNNLSLawHanson(vec_y_corr, mat_a, tolerance, max_iterations);
        return MakeTotalChargeResult(vec_y_corr, mat_a, vec_q, 1, res_norm);
    }
    const int n_active = n_samples - first_sample;
    TMatrixD mat_a_sub = mat_a.GetSub(first_sample, n_samples - 1, 0, n_layers - 1);
    TVectorD vec_y_sub = vec_y_corr.GetSub(first_sample, n_samples - 1);
    const auto [vec_q, res_norm] = SolveNNLSLawHanson(vec_y_sub, mat_a_sub, tolerance, max_iterations);
    return MakeTotalChargeResult(vec_y_corr, mat_a, vec_q, 1, res_norm);
}

}  // namespace total_charge
}  // namespace SimAnalysis

#endif
