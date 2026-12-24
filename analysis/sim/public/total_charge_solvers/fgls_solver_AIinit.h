#ifndef MICROTPC_SIM_FGLS_SOLVER_AIINIT_H
#define MICROTPC_SIM_FGLS_SOLVER_AIINIT_H

#include "total_charge_result_AIinit.h"

#include <sstream>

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

// 逐事例迭代 FGLS 重建。
// 遇到初值异常、V(Q) 非正定/分解失败、数值溢出或达到 max_iterations 未收敛时，返回 is_valid=false 并填充 status_message。
// 成功时 objective_norm 为末轮协方差 V(Q) 下的白化残差范数 sqrt(r^T V(Q)^-1 r)（无量纲）。
inline TotalChargeResult SolveTotalFgls(const TVectorD& vec_y, const FglsChargeModel& model,
                                        double* out_last_change = nullptr) {
    const int n_samples = model.mat_a.GetNrows();
    const int n_layers = model.mat_a.GetNcols();
    if (n_samples <= 0 || n_layers <= 0 || vec_y.GetNrows() != n_samples ||
        model.mat_m_init.GetNrows() != n_layers || model.mat_m_init.GetNcols() != n_samples ||
        model.max_iterations < 1 || !(model.charge_tolerance > 0.))
        throw std::runtime_error("SolveTotalFgls: invalid FGLS model dimensions or parameters");
    if (!FiniteMatrix(model.mat_a) || !FiniteMatrix(model.mat_m_init))
        throw std::runtime_error("SolveTotalFgls: A or M_init contains NaN/Inf");
    ValidateCovarianceMatrix(model.mat_v0, n_samples, "SolveTotalFgls(V0)");
    ValidateCovarianceMatrix(model.mat_v2, n_samples, "SolveTotalFgls(V2)");

    const TVectorD vec_y_corr = ApplyWaveformBias(vec_y, model.vec_bias.GetNrows() > 0 ? &model.vec_bias : nullptr);
    TVectorD vec_q = model.mat_m_init * vec_y_corr;
    if (!Finite(vec_q)) {
        if (out_last_change)
            *out_last_change = std::numeric_limits<double>::quiet_NaN();
        return MakeTotalChargeResult(vec_y_corr, model.mat_a, vec_q, 0, -1., "initial charge estimate is non-finite");
    }

    bool is_converged = false;
    int n_updates = 0;
    double last_change = std::numeric_limits<double>::infinity();
    ActiveWhitener last_whitener;
    for (n_updates = 1; n_updates <= model.max_iterations; ++n_updates) {
        const double q_tot = vec_q.Sum();
        const double q_sq = q_tot * q_tot;
        if (!std::isfinite(q_sq)) {
            if (out_last_change)
                *out_last_change = std::numeric_limits<double>::quiet_NaN();
            std::ostringstream oss;
            oss << "overflow in q_tot^2 at iter " << n_updates << " (q_tot=" << q_tot << ")";
            return MakeTotalChargeResult(vec_y_corr, model.mat_a, vec_q, n_updates, -1., oss.str());
        }
        const TMatrixD mat_vwave = model.mat_v0 + q_sq * model.mat_v2;
        TVectorD vec_q_next(n_layers);
        try {
            last_whitener = BuildActiveWhitener(mat_vwave, n_samples, "SolveTotalFgls");
            const GLSModel gls = model.use_exact_constraints
                                     ? WhitenWithExactConstraints(model.mat_a, mat_vwave)
                                     : StableWhiten(model.mat_a, mat_vwave);
            vec_q_next = gls.M * vec_y_corr;
        } catch (const std::exception& ex) {
            if (out_last_change)
                *out_last_change = std::numeric_limits<double>::quiet_NaN();
            std::ostringstream oss;
            oss << "decomposition failed at iter " << n_updates << " (q_tot=" << q_tot << "): " << ex.what();
            TotalChargeResult fail = MakeTotalChargeResult(vec_y_corr, model.mat_a, vec_q, n_updates, -1., oss.str());
            fail.is_valid = false;
            return fail;
        }
        if (!Finite(vec_q_next)) {
            if (out_last_change)
                *out_last_change = std::numeric_limits<double>::quiet_NaN();
            std::ostringstream oss;
            oss << "non-finite charge update at iter " << n_updates << " (q_tot=" << q_tot << ")";
            return MakeTotalChargeResult(vec_y_corr, model.mat_a, vec_q_next, n_updates, -1., oss.str());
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
    const TVectorD vec_res = vec_y_corr - model.mat_a * vec_q;
    const double white_norm = ComputeWhitenedResidualNorm(vec_res, last_whitener);
    if (!is_converged) {
        std::ostringstream oss;
        oss << "did not converge within " << model.max_iterations << " iterations (last_change=" << last_change
            << ", tol=" << model.charge_tolerance << ")";
        TotalChargeResult res = MakeTotalChargeResult(vec_y_corr, model.mat_a, vec_q,
                                                      model.max_iterations, white_norm, oss.str());
        res.is_valid = false;
        return res;
    }
    return MakeTotalChargeResult(vec_y_corr, model.mat_a, vec_q, n_updates, white_norm);
}

}  // namespace total_charge
}  // namespace SimAnalysis

#endif
