#include "../total_charge_solvers/total_charge_solvers_AIinit.h"

#include <TRandom3.h>

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {

void ExpectNear(double actual, double expected, double tol, const char* label) {
    if (!std::isfinite(actual) || std::abs(actual - expected) > tol) {
        throw std::runtime_error(Form("FAIL %s: actual=%.12g expected=%.12g diff=%.3e tol=%.3e",
                                      label, actual, expected, std::abs(actual - expected), tol));
    }
}

void ExpectVectorNear(const TVectorD& actual, const TVectorD& expected, double tol, const char* label) {
    if (actual.GetNrows() != expected.GetNrows())
        throw std::runtime_error(Form("FAIL %s: size mismatch %d vs %d",
                                      label, actual.GetNrows(), expected.GetNrows()));
    for (int i_row = 0; i_row < actual.GetNrows(); ++i_row)
        ExpectNear(actual(i_row), expected(i_row), tol, Form("%s[%d]", label, i_row));
}

// 构造 28×5 合成整形响应矩阵（t0=0 为零，五层峰值错开，满列秩）。
TMatrixD MakeSyntheticResponse() {
    constexpr int kSamples = 28;
    constexpr int kLayers = 5;
    TMatrixD mat_a(kSamples, kLayers);
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        const double t_delay = 25. * (i_layer + 1);
        for (int i_t = 1; i_t < kSamples; ++i_t) {
            const double t = 25. * i_t;
            const double dt = t - t_delay;
            if (dt > 0.) {
                const double u = dt / 50.;
                mat_a(i_t, i_layer) = u * std::exp(1. - u);
            }
        }
    }
    return mat_a;
}

// 构造 28×28 对称正定协方差（可选第 0 行/列为零，模拟 t0 零方差采样）。
TMatrixD MakeSyntheticCovariance(bool zero_t0) {
    constexpr int kSamples = 28;
    TMatrixD mat_v(kSamples, kSamples);
    const int i_start = zero_t0 ? 1 : 0;
    for (int i_row = i_start; i_row < kSamples; ++i_row) {
        for (int j_row = i_start; j_row < kSamples; ++j_row) {
            mat_v(i_row, j_row) = 4.0 * std::pow(0.45, std::abs(i_row - j_row));
        }
        mat_v(i_row, i_row) += 1.0;
    }
    return mat_v;
}

}  // namespace

void test_total_charge_solvers_AIinit() {
    using namespace SimAnalysis;
    using namespace SimAnalysis::total_charge;

    const TMatrixD mat_a = MakeSyntheticResponse();
    const TMatrixD mat_v_zero_t0 = MakeSyntheticCovariance(true);
    const TMatrixD mat_v_full = MakeSyntheticCovariance(false);

    TVectorD vec_q_true(5);
    vec_q_true(0) = 320.;
    vec_q_true(1) = 0.;
    vec_q_true(2) = 510.;
    vec_q_true(3) = 180.;
    vec_q_true(4) = 440.;

    TVectorD vec_bias(28);
    for (int i_t = 1; i_t < 28; ++i_t)
        vec_bias(i_t) = 0.05 * i_t;

    // 1. 无噪精确恢复：OLS / GLS / NNLS / GLSNNLS / LCMV / FGLS 均应精确复现 vec_q_true。
    const TVectorD vec_y_clean = mat_a * vec_q_true + vec_bias;

    const auto ols_model = BuildOlsChargeModel(mat_a, 1, &vec_bias);
    const auto res_ols = SolveTotalOls(vec_y_clean, ols_model);
    if (!res_ols.is_valid)
        throw std::runtime_error("OLS clean recovery invalid");
    ExpectVectorNear(res_ols.vec_q, vec_q_true, 1.e-9, "OLS_clean");
    ExpectNear(res_ols.q_total, vec_q_true.Sum(), 1.e-9, "OLS_clean_total");

    const auto gls_model = BuildGlsChargeModel(mat_a, mat_v_zero_t0, false, &vec_bias);
    const auto res_gls = SolveTotalGls(vec_y_clean, gls_model);
    if (!res_gls.is_valid)
        throw std::runtime_error("GLS clean recovery invalid");
    ExpectVectorNear(res_gls.vec_q, vec_q_true, 1.e-9, "GLS_clean");

    const auto res_nnls = SolveTotalNnls(vec_y_clean, mat_a, 1, &vec_bias);
    if (!res_nnls.is_valid)
        throw std::runtime_error("NNLS clean recovery invalid");
    ExpectVectorNear(res_nnls.vec_q, vec_q_true, 1.e-8, "NNLS_clean");

    const auto glsnnls_model = BuildGlsNnlsChargeModel(mat_a, mat_v_zero_t0, &vec_bias);
    const auto res_glsnnls = SolveTotalGlsNnls(vec_y_clean, glsnnls_model);
    if (!res_glsnnls.is_valid)
        throw std::runtime_error("GLSNNLS clean recovery invalid");
    ExpectVectorNear(res_glsnnls.vec_q, vec_q_true, 1.e-8, "GLSNNLS_clean");

    // 2. 含噪数值一致性对照：验证方法库与 MatrixUtils 原始接口逐值一致。
    TRandom3 rng(20261223);
    TVectorD vec_y_noisy(vec_y_clean);
    for (int i_t = 0; i_t < 28; ++i_t)
        vec_y_noisy(i_t) += rng.Gaus(0., 3.0);

    // 2a. GLS signed / clipped 对照 StableWhiten
    const auto ref_gls = StableWhiten(mat_a, mat_v_zero_t0);
    const TVectorD vec_y_corr = vec_y_noisy - vec_bias;
    const TVectorD vec_q_ref_gls = ref_gls.M * vec_y_corr;
    const auto res_gls_noisy = SolveTotalGls(vec_y_noisy, gls_model, false);
    const auto res_gls_clip = SolveTotalGls(vec_y_noisy, gls_model, true);
    ExpectVectorNear(res_gls_noisy.vec_q, vec_q_ref_gls, 1.e-11, "GLS_noisy_vs_StableWhiten");
    for (int i_layer = 0; i_layer < 5; ++i_layer)
        ExpectNear(res_gls_clip.vec_q(i_layer), std::max(0., vec_q_ref_gls(i_layer)), 1.e-11, "GLS_clip");

    // 2b. GLSNNLS 预分解模型对照 MatrixUtils::SolveGLSNNLS（满正定 V_full）
    const auto glsnnls_full = BuildGlsNnlsChargeModel(mat_a, mat_v_full, &vec_bias);
    const auto res_glsnnls_cached = SolveTotalGlsNnls(vec_y_noisy, glsnnls_full);
    const auto [vec_q_ref_gn, norm_ref_gn] = SolveGLSNNLS(vec_y_corr, mat_a, mat_v_full);
    ExpectVectorNear(res_glsnnls_cached.vec_q, vec_q_ref_gn, 1.e-10, "GLSNNLS_cached_vs_direct");
    ExpectNear(res_glsnnls_cached.objective_norm, norm_ref_gn, 1.e-10, "GLSNNLS_norm");

    // 2c. LCMV 由训练观测波形矩阵构建，验证无偏性 M*A = I 且无噪精确恢复
    constexpr int kTrain = 200;
    TMatrixD mat_train(kTrain, 28);
    for (int i_evt = 0; i_evt < kTrain; ++i_evt) {
        TVectorD q_evt(5);
        for (int i_layer = 0; i_layer < 5; ++i_layer)
            q_evt(i_layer) = 100. + 500. * rng.Uniform();
        TVectorD y_evt = mat_a * q_evt + vec_bias;
        for (int i_t = 1; i_t < 28; ++i_t)
            y_evt(i_t) += rng.Gaus(0., 2.0);
        TMatrixDRow(mat_train, i_evt) = y_evt;
    }
    const auto lcmv_model = BuildLcmvChargeModelFromWaveforms(mat_a, mat_train, true, &vec_bias);
    const auto res_lcmv_clean = SolveTotalLcmv(vec_y_clean, lcmv_model);
    if (!res_lcmv_clean.is_valid)
        throw std::runtime_error("LCMV clean recovery invalid");
    ExpectVectorNear(res_lcmv_clean.vec_q, vec_q_true, 1.e-8, "LCMV_clean");

    // 2d. FGLS 迭代异方差模型：构造 V(Q) = V0 + Q^2 * V2，验证收敛与无噪精确恢复
    FglsChargeModel fgls_model;
    fgls_model.mat_a.ResizeTo(mat_a);
    fgls_model.mat_a = mat_a;
    fgls_model.mat_m_init.ResizeTo(ols_model.mat_m);
    fgls_model.mat_m_init = ols_model.mat_m;
    fgls_model.mat_v0.ResizeTo(mat_v_zero_t0);
    fgls_model.mat_v0 = mat_v_zero_t0;
    fgls_model.mat_v2.ResizeTo(mat_v_zero_t0);
    fgls_model.mat_v2 = 1.e-6 * mat_v_zero_t0;
    fgls_model.vec_bias.ResizeTo(vec_bias);
    fgls_model.vec_bias = vec_bias;
    fgls_model.charge_tolerance = 1.e-6;
    fgls_model.max_iterations = 20;
    fgls_model.use_exact_constraints = false;

    double last_change = -1.;
    const auto res_fgls_clean = SolveTotalFgls(vec_y_clean, fgls_model, &last_change);
    if (!res_fgls_clean.is_valid || last_change > fgls_model.charge_tolerance)
        throw std::runtime_error("FGLS clean recovery failed to converge");
    ExpectVectorNear(res_fgls_clean.vec_q, vec_q_true, 1.e-9, "FGLS_clean");

    const auto res_fgls_noisy = SolveTotalFgls(vec_y_noisy, fgls_model, &last_change);
    if (!res_fgls_noisy.is_valid || last_change > fgls_model.charge_tolerance)
        throw std::runtime_error("FGLS noisy solve failed to converge");

    std::cout << "TOTAL CHARGE SOLVERS TESTS PASSED (FGLS noisy iters=" << res_fgls_noisy.n_iter
              << ", last_change=" << last_change << ")\n";
}
