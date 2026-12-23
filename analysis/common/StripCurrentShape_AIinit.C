#ifndef STRIP_CURRENT_SHAPE_AIINIT_C
#define STRIP_CURRENT_SHAPE_AIINIT_C

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

// 输入为 t=k*dt 的电流 (fC/ns)，输出同一网格上的整形信号 (fC)。
// 沿用 RawSample_AIinit.C 的单位峰值一阶单极核，无极性变换、补尾或采样。
template <class T>
std::vector<double> ShapeStripCurrent(const T* current, std::size_t length, double dt = .5,
                                      double tau = 50.) {
    if (!current || !length || !std::isfinite(dt) || !std::isfinite(tau) || dt <= 0 || tau <= 0)
        throw std::invalid_argument("Expected a waveform and finite positive dt and tau");
    std::vector<double> vec_shaped(length);
    const double decay = std::exp(-dt / tau);
    const double scale = dt * std::exp(1.) * (dt / tau);
    // 对 m=i_t-j>0，sum_i 累加 I[j] decay^m，sum_mi 累加 I[j] m decay^m。m=0 时核为零。
    double sum_i = 0, sum_mi = 0;
    for (std::size_t i_t = 0; i_t < length; ++i_t) {
        if (!std::isfinite(current[i_t]))
            throw std::invalid_argument("Nonfinite current");
        if (i_t > 0) {
            sum_i = decay * (sum_i + current[i_t - 1]);
            sum_mi = decay * sum_mi + sum_i;
        }
        vec_shaped[i_t] = scale * sum_mi;
        if (!std::isfinite(vec_shaped[i_t]))
            throw std::overflow_error("Nonfinite shaped signal");
    }
    return vec_shaped;
}

inline std::vector<double> StripCurrentShape_AIinit(const std::vector<double>& vec_current = {2., 0., 0.},
                                                    double dt = .5, double tau = 50.) {
    return ShapeStripCurrent(vec_current.data(), vec_current.size(), dt, tau);
}
#endif
