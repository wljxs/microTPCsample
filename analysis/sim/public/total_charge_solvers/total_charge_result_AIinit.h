#ifndef MICROTPC_SIM_TOTAL_CHARGE_RESULT_AIINIT_H
#define MICROTPC_SIM_TOTAL_CHARGE_RESULT_AIINIT_H

#include "../MatrixUtils.h"

#include <TMatrixD.h>
#include <TVectorD.h>

#include <cmath>
#include <limits>
#include <stdexcept>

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

// 总波形重建多层（常用五层）电荷的统一返回结果。
// vec_q 与 q_total 的单位与响应矩阵 A 的归一化一致（通常为雪崩电子数）。
struct TotalChargeResult {
    TVectorD vec_q;            // 各层重建电荷向量，长度等于 A 的列数。
    double q_total = 0.;       // 各层重建电荷之和。
    double wave_res_rms = 0.;  // 波形残差 y_corr - A * vec_q 的均方根。
    double objective_norm = 0.; // 优化目标范数（无权方法为残差二范数，白化方法为白化残差二范数）。
    int n_iter = 1;            // 实际迭代次数（闭式线性解为 1）。
    bool is_valid = false;     // 求解是否收敛且数值有限。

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
        }
        return *this;
    }
};

// 校验偏置向量并计算扣除偏置后的有效观测波形 y_corr = y - bias。
inline TVectorD ApplyWaveformBias(const TVectorD& vec_y, const TVectorD* vec_bias) {
    if (!vec_bias || vec_bias->GetNrows() == 0)
        return vec_y;
    if (vec_bias->GetNrows() != vec_y.GetNrows())
        throw std::runtime_error("TotalCharge: waveform bias dimension mismatch");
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
                                               double objective_norm = -1.) {
    TotalChargeResult res;
    res.vec_q.ResizeTo(vec_q);
    res.vec_q = vec_q;
    res.n_iter = n_iter;
    if (!Finite(vec_q) || vec_y_corr.GetNrows() != mat_a.GetNrows() || vec_q.GetNrows() != mat_a.GetNcols()) {
        const double nan_val = std::numeric_limits<double>::quiet_NaN();
        res.q_total = nan_val;
        res.wave_res_rms = nan_val;
        res.objective_norm = nan_val;
        res.is_valid = false;
        return res;
    }
    const TVectorD vec_res = vec_y_corr - mat_a * vec_q;
    const double res_norm = std::sqrt(vec_res.Norm2Sqr());
    res.q_total = vec_q.Sum();
    res.wave_res_rms = vec_y_corr.GetNrows() > 0 ? res_norm / std::sqrt(double(vec_y_corr.GetNrows())) : 0.;
    res.objective_norm = objective_norm >= 0. ? objective_norm : res_norm;
    res.is_valid = std::isfinite(res.q_total) && std::isfinite(res.wave_res_rms);
    return res;
}

}  // namespace total_charge
}  // namespace SimAnalysis

#endif
