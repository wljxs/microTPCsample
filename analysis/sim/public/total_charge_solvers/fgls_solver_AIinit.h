#ifndef MICROTPC_SIM_FGLS_SOLVER_AIINIT_H
#define MICROTPC_SIM_FGLS_SOLVER_AIINIT_H

#include "total_charge_result_AIinit.h"

namespace SimAnalysis {
namespace total_charge {

// 异方差可行广义最小二乘（FGLS / 迭代重加权 GLS）模型：
// 协方差随总电荷二次变化 V(Q) = V0 + Q^2 * V2，从初值矩阵 M_init 出发逐事例迭代更新权重，
// 直至多层电荷最大绝对变化 ||q_next - q||_inf <= charge_tolerance。
struct FglsChargeModel {
    TMatrixD mat_a;                    // 响应矩阵 A（n_samples × n_layers）。
    TMatrixD mat_m_init;               // 初值重建矩阵 M0（如固定 GLS 或同方差 LCMV）。
    TMatrixD mat_v0;                   // 常数协方差项 V0（如电子学 ADC 噪声或基线残差协方差）。
    TMatrixD mat_v2;                   // 随总电荷平方缩放的协方差项 V2。
    TVectorD vec_bias;                 // 可选训练波形残差均值（空向量表示不扣均值）。
    double charge_tolerance = 1.e-3;   // 收敛阈值（与电荷同单位，通常为电子数）。
    int max_iterations = 20;           // 单事例最大权重更新次数。
    bool use_exact_constraints = true; // true 使用 WhitenWithExactConstraints，false 使用 StableWhiten。

    FglsChargeModel() = default;
    FglsChargeModel(const FglsChargeModel&) = default;
    FglsChargeModel& operator=(const FglsChargeModel& other) {
        if (this != &other) {
            AssignMatrix(mat_a, other.mat_a);
            AssignMatrix(mat_m_init, other.mat_m_init);
            AssignMatrix(mat_v0, other.mat_v0);
            AssignMatrix(mat_v2, other.mat_v2);
            AssignVector(vec_bias, other.vec_bias);
            charge_tolerance = other.charge_tolerance;
            max_iterations = other.max_iterations;
            use_exact_constraints = other.use_exact_constraints;
        }
        return *this;
    }
};

// 逐事例迭代 FGLS 重建。达到 max_iterations 仍未满足 charge_tolerance 时返回 is_valid=false（不静默截断）。
inline TotalChargeResult SolveTotalFgls(const TVectorD& vec_y, const FglsChargeModel& model,
                                        double* out_last_change = nullptr) {
    const int n_samples = model.mat_a.GetNrows();
    const int n_layers = model.mat_a.GetNcols();
    if (n_samples <= 0 || n_layers <= 0 || vec_y.GetNrows() != n_samples ||
        model.mat_m_init.GetNrows() != n_layers || model.mat_m_init.GetNcols() != n_samples ||
        model.mat_v0.GetNrows() != n_samples || model.mat_v0.GetNcols() != n_samples ||
        model.mat_v2.GetNrows() != n_samples || model.mat_v2.GetNcols() != n_samples ||
        model.max_iterations < 1 || !(model.charge_tolerance > 0.))
        throw std::runtime_error("SolveTotalFgls: invalid FGLS model dimensions or parameters");

    const TVectorD vec_y_corr = ApplyWaveformBias(vec_y, model.vec_bias.GetNrows() > 0 ? &model.vec_bias : nullptr);
    TVectorD vec_q = model.mat_m_init * vec_y_corr;
    if (!Finite(vec_q))
        return MakeTotalChargeResult(vec_y_corr, model.mat_a, vec_q, 0);

    bool is_converged = false;
    int n_updates = 0;
    double last_change = std::numeric_limits<double>::infinity();
    for (n_updates = 1; n_updates <= model.max_iterations; ++n_updates) {
        const double q_tot = vec_q.Sum();
        const TMatrixD mat_vwave = model.mat_v0 + (q_tot * q_tot) * model.mat_v2;
        const GLSModel gls = model.use_exact_constraints
                                 ? WhitenWithExactConstraints(model.mat_a, mat_vwave)
                                 : StableWhiten(model.mat_a, mat_vwave);
        const TVectorD vec_q_next = gls.M * vec_y_corr;
        if (!Finite(vec_q_next)) {
            if (out_last_change)
                *out_last_change = std::numeric_limits<double>::quiet_NaN();
            return MakeTotalChargeResult(vec_y_corr, model.mat_a, vec_q_next, n_updates);
        }
        last_change = (vec_q_next - vec_q).NormInf();
        vec_q = vec_q_next;
        if (last_change <= model.charge_tolerance) {
            is_converged = true;
            break;
        }
    }
    if (out_last_change)
        *out_last_change = last_change;
    TotalChargeResult res = MakeTotalChargeResult(vec_y_corr, model.mat_a, vec_q,
                                                  is_converged ? n_updates : model.max_iterations);
    if (!is_converged)
        res.is_valid = false;
    return res;
}

}  // namespace total_charge
}  // namespace SimAnalysis

#endif
