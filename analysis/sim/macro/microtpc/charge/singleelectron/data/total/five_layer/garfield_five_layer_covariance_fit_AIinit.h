#ifndef GARFIELD_FIVE_LAYER_COVARIANCE_FIT_AIINIT_H
#define GARFIELD_FIVE_LAYER_COVARIANCE_FIT_AIINIT_H

#include "../../../../../../../pubilc/MatrixUtils.h"

#include <numeric>

namespace FiveLayer {
// 至少两个有效档，矩阵使用同一套有效采样。输出 V0、V2 已按有效采样数定好尺寸。
// 以档中心平方为自变量，按协方差迹标准误的逆平方加权，并约束系数半正定。
inline void fit_charge_covariance(const std::vector<TMatrixD>& bin_covariances, const std::vector<double>& bin_center_q2,
                                const std::vector<double>& bin_fit_weights, TMatrixD& V0, TMatrixD& V2) {
    const int fitted_bins = bin_covariances.size();
    const int n_active = V0.GetNrows();
    const double fit_scale = bin_center_q2.back(); // 分档按电荷升序，取最高有效档。
    const double sum_weight = std::accumulate(bin_fit_weights.begin(), bin_fit_weights.end(), 0.);
    TMatrixD mat_c0(n_active, n_active), mat_c1(n_active, n_active); // 档内协方差的加权矩。
    double mean_x = 0., mean_x2 = 0.;
    for (int i_bin = 0; i_bin < fitted_bins; ++i_bin) {
        const double x = bin_center_q2[i_bin] / fit_scale;
        const double weight = bin_fit_weights[i_bin] / sum_weight;
        mat_c0 += weight * bin_covariances[i_bin];
        mat_c1 += (weight * x) * bin_covariances[i_bin];
        mean_x += weight * x;
        mean_x2 += weight * x * x;
    }
    const double contraction = mean_x * mean_x / mean_x2;
    if (!(mean_x2 > 0.) || !(contraction < 1.))
        throw std::runtime_error("有效电荷档中心的 Q² 无法确定两个系数");

    // 交替做加权最小二乘更新，并把系数投影到半正定矩阵。
    const double scale = std::max(std::sqrt(mat_c0.E2Norm()), std::sqrt(mat_c1.E2Norm()) / mean_x2);
    const double fit_tolerance = 64. * std::numeric_limits<double>::epsilon() * scale * (1. - contraction);
    TMatrixD mat_w2(n_active, n_active);
    V0.Zero();
    double fit_step = 0.;
    do {
        for (int i_coefficient = 0; i_coefficient < 2; ++i_coefficient) {
            const TMatrixD mat_unconstrained = i_coefficient == 0
                ? mat_c0 - mean_x * mat_w2 : (1. / mean_x2) * (mat_c1 - mean_x * V0);
            const TMatrixDSymEigen eigen(SimAnalysis::Symmetric(mat_unconstrained));
            const auto& eigenvalues = eigen.GetEigenValues();
            const auto& eigenvectors = eigen.GetEigenVectors();
            if (!SimAnalysis::Finite(eigenvalues) || !std::isfinite(eigenvectors.E2Norm()))
                throw std::runtime_error("协方差系数特征分解含非有限值");
            TMatrixD mat_projected(mat_unconstrained);
            if (eigenvalues.Min() < 0.) {
                mat_projected.Zero();
                for (int i_active = 0; i_active < n_active; ++i_active) {
                    if (eigenvalues[i_active] > 0.) {
                        const TVectorD vec_direction(TMatrixDColumn_const(eigenvectors, i_active));
                        mat_projected.Rank1Update(vec_direction, eigenvalues[i_active]); // 仅重建正特征值方向。
                    }
                }
            }
            if (i_coefficient == 0) {
                V0 = mat_projected;
            } else {
                fit_step = std::sqrt((mat_projected - mat_w2).E2Norm());
                mat_w2 = mat_projected;
            }
        }
    } while (fit_step > fit_tolerance);

    V2 = (1. / fit_scale) * mat_w2;
}
}

#endif
