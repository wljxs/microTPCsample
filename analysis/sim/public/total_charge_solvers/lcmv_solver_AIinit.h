#ifndef MICROTPC_SIM_LCMV_SOLVER_AIINIT_H
#define MICROTPC_SIM_LCMV_SOLVER_AIINIT_H

#include "gls_solver_AIinit.h"

namespace SimAnalysis {
namespace total_charge {

// 线性约束最小方差（LCMV）固定重建模型：
// 与 GLS 共享无偏线性约束 M * A = I，但协方差矩阵使用训练集观测总波形的边际协方差 V_obs（不依赖真值电荷）。
struct LcmvChargeModel {
    GlsChargeModel gls;  // 底层白化与重建矩阵 M（基于观测协方差 V_obs 构造）。
};

// 由已计算的观测波形协方差 V_obs 构建 LCMV 重建模型。默认启用精确零方差约束，与五层单电子 LCMV 口径一致。
inline LcmvChargeModel BuildLcmvChargeModel(const TMatrixD& mat_a, const TMatrixD& mat_v_obs,
                                            bool use_exact_constraints = true,
                                            const TVectorD* vec_bias = nullptr) {
    return LcmvChargeModel{BuildGlsChargeModel(mat_a, mat_v_obs, use_exact_constraints, vec_bias)};
}

// 直接由训练观测波形矩阵（每事例一行）估计无偏样本协方差 V_obs 并构建 LCMV 重建模型。
inline LcmvChargeModel BuildLcmvChargeModelFromWaveforms(const TMatrixD& mat_a,
                                                         const TMatrixD& mat_training_waveforms,
                                                         bool use_exact_constraints = true,
                                                         const TVectorD* vec_bias = nullptr) {
    if (mat_training_waveforms.GetNrows() < 2 || mat_training_waveforms.GetNcols() != mat_a.GetNrows())
        throw std::runtime_error("BuildLcmvChargeModelFromWaveforms: invalid training waveform matrix");
    const TMatrixD mat_v_obs = Covariance(mat_training_waveforms);
    return BuildLcmvChargeModel(mat_a, mat_v_obs, use_exact_constraints, vec_bias);
}

// 逐事例 LCMV 重建：q = M_lcmv * (y - bias)，可选逐层截零。
inline TotalChargeResult SolveTotalLcmv(const TVectorD& vec_y, const LcmvChargeModel& model,
                                        bool use_clip_zero = false) {
    return SolveTotalGls(vec_y, model.gls, use_clip_zero);
}

}  // namespace total_charge
}  // namespace SimAnalysis

#endif
