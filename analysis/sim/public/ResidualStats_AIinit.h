#ifndef SIM_PUBLIC_RESIDUAL_STATS_AIINIT_H
#define SIM_PUBLIC_RESIDUAL_STATS_AIINIT_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace SimAnalysis {

// 线性插值百分位数（q in [0, 100]），空输入返回 NaN。
inline double Percentile(std::vector<double> vec_vals, double q) {
    if (vec_vals.empty())
        return std::numeric_limits<double>::quiet_NaN();
    std::sort(vec_vals.begin(), vec_vals.end());
    const double pos = (q / 100.0) * static_cast<double>(vec_vals.size() - 1);
    const std::size_t idx_lo = static_cast<std::size_t>(std::floor(pos));
    const std::size_t idx_hi = static_cast<std::size_t>(std::ceil(pos));
    const double frac = pos - static_cast<double>(idx_lo);
    return vec_vals[idx_lo] * (1.0 - frac) + vec_vals[idx_hi] * frac;
}

struct ResidualSummary {
    std::size_t count = 0;
    double bias = std::numeric_limits<double>::quiet_NaN();
    double sd = std::numeric_limits<double>::quiet_NaN();
    double rmse = std::numeric_limits<double>::quiet_NaN();
};

// 基础残差统计量：bias、标准差（is_sample_std_dev=true 用 N-1，false 用 N）与 RMSE。
inline ResidualSummary ComputeResidualSummary(const std::vector<double>& vec_values,
                                              bool is_sample_std_dev = true) {
    ResidualSummary summary;
    summary.count = vec_values.size();
    if (vec_values.empty())
        return summary;
    double sum_value = 0.0, sum_square = 0.0;
    for (double value : vec_values) {
        sum_value += value;
        sum_square += value * value;
    }
    const double n_values = static_cast<double>(vec_values.size());
    summary.bias = sum_value / n_values;
    double sum_square_centered = 0.0;
    for (double value : vec_values) {
        const double deviation = value - summary.bias;
        sum_square_centered += deviation * deviation;
    }
    if (!is_sample_std_dev) {
        summary.sd = std::sqrt(sum_square_centered / n_values);
    } else if (vec_values.size() > 1) {
        summary.sd = std::sqrt(sum_square_centered / static_cast<double>(vec_values.size() - 1));
    }
    summary.rmse = std::sqrt(sum_square / n_values);
    return summary;
}

}  // namespace SimAnalysis

#endif
