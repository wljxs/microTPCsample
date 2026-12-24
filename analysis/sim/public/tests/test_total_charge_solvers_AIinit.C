#include "../total_charge_solvers/total_charge_solvers_AIinit.h"
#include "../../track/total_charge/data/xy/TrackTotalSolver_AIinit.h"
#include "../../track/total_charge/observed_y_phase/ObservedYPhaseUtils_AIinit.h"

#include <TRandom3.h>

#include <cmath>
#include <iostream>
#include <limits>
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

template <typename Fn>
void ExpectThrows(Fn&& fn, const char* label) {
    bool did_throw = false;
    try {
        fn();
    } catch (const std::exception&) {
        did_throw = true;
    }
    if (!did_throw)
        throw std::runtime_error(std::string("FAIL expected throw: ") + label);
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
TMatrixD MakeSyntheticCovariance(bool zero_t0, double rho = 0.45, double diag_boost = 1.0) {
    constexpr int kSamples = 28;
    TMatrixD mat_v(kSamples, kSamples);
    const int i_start = zero_t0 ? 1 : 0;
    for (int i_row = i_start; i_row < kSamples; ++i_row) {
        for (int j_row = i_start; j_row < kSamples; ++j_row)
            mat_v(i_row, j_row) = 4.0 * std::pow(rho, std::abs(i_row - j_row));
        mat_v(i_row, i_row) += diag_boost;
    }
    return mat_v;
}

// 构造与 V0 非比例的异方差项 V2（随时间递增权重 + 不同相关长度），用于真实检验 FGLS 重新加权。
TMatrixD MakeNonProportionalV2(bool zero_t0) {
    constexpr int kSamples = 28;
    TMatrixD mat_v2(kSamples, kSamples);
    const int i_start = zero_t0 ? 1 : 0;
    for (int i_row = i_start; i_row < kSamples; ++i_row) {
        const double w_i = 0.5 + 0.15 * i_row;
        for (int j_row = i_start; j_row < kSamples; ++j_row) {
            const double w_j = 0.5 + 0.15 * j_row;
            mat_v2(i_row, j_row) = 1.e-5 * w_i * w_j * std::pow(0.75, std::abs(i_row - j_row));
        }
        mat_v2(i_row, i_row) += 2.e-6 * (1. + 0.1 * i_row);
    }
    return mat_v2;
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

    // ===== 1. 无噪精确恢复 =====
    const TVectorD vec_y_clean = mat_a * vec_q_true + vec_bias;

    const auto ols_model = BuildOlsChargeModel(mat_a, 1, &vec_bias);
    const auto res_ols = SolveTotalOls(vec_y_clean, ols_model);
    if (!res_ols.is_valid)
        throw std::runtime_error("OLS clean recovery invalid");
    ExpectVectorNear(res_ols.vec_q, vec_q_true, 1.e-9, "OLS_clean");
    ExpectNear(res_ols.q_total, vec_q_true.Sum(), 1.e-9, "OLS_clean_total");
    ExpectNear(res_ols.objective_norm, 0., 1.e-9, "OLS_clean_obj");

    const auto gls_model = BuildGlsChargeModel(mat_a, mat_v_zero_t0, false, &vec_bias);
    const auto res_gls = SolveTotalGls(vec_y_clean, gls_model);
    if (!res_gls.is_valid)
        throw std::runtime_error("GLS clean recovery invalid");
    ExpectVectorNear(res_gls.vec_q, vec_q_true, 1.e-9, "GLS_clean");
    ExpectNear(res_gls.objective_norm, 0., 1.e-9, "GLS_clean_obj");

    const auto res_nnls = SolveTotalNnls(vec_y_clean, mat_a, 1, &vec_bias);
    if (!res_nnls.is_valid || res_nnls.n_iter < 1)
        throw std::runtime_error("NNLS clean recovery invalid or n_iter not populated");
    ExpectVectorNear(res_nnls.vec_q, vec_q_true, 1.e-8, "NNLS_clean");

    const auto glsnnls_model = BuildGlsNnlsChargeModel(mat_a, mat_v_zero_t0, &vec_bias);
    const auto res_glsnnls = SolveTotalGlsNnls(vec_y_clean, glsnnls_model);
    if (!res_glsnnls.is_valid || res_glsnnls.n_iter < 1)
        throw std::runtime_error("GLSNNLS clean recovery invalid or n_iter not populated");
    ExpectVectorNear(res_glsnnls.vec_q, vec_q_true, 1.e-8, "GLSNNLS_clean");

    // ===== 2. 含噪数值一致性与 objective_norm 语义核对 =====
    TRandom3 rng(20261223);
    TVectorD vec_y_noisy(vec_y_clean);
    for (int i_t = 0; i_t < 28; ++i_t)
        vec_y_noisy(i_t) += rng.Gaus(0., 3.0);
    const TVectorD vec_y_corr = vec_y_noisy - vec_bias;

    // 2a. GLS signed / clipped 与 StableWhiten 及白化残差范数对照
    const auto ref_gls = StableWhiten(mat_a, mat_v_zero_t0);
    const TVectorD vec_q_ref_gls = ref_gls.M * vec_y_corr;
    const auto res_gls_noisy = SolveTotalGls(vec_y_noisy, gls_model, false);
    const auto res_gls_clip = SolveTotalGls(vec_y_noisy, gls_model, true);
    ExpectVectorNear(res_gls_noisy.vec_q, vec_q_ref_gls, 1.e-11, "GLS_noisy_vs_StableWhiten");
    const double expected_white_norm = std::sqrt((ref_gls.N * vec_y_corr).Norm2Sqr());
    ExpectNear(res_gls_noisy.objective_norm, expected_white_norm, 1.e-10, "GLS_white_objective_norm");
    for (int i_layer = 0; i_layer < 5; ++i_layer)
        ExpectNear(res_gls_clip.vec_q(i_layer), std::max(0., vec_q_ref_gls(i_layer)), 1.e-11, "GLS_clip");

    // 2b. GLSNNLS 预分解模型对照 MatrixUtils::SolveGLSNNLS（满正定 V_full）
    const auto glsnnls_full = BuildGlsNnlsChargeModel(mat_a, mat_v_full, &vec_bias);
    const auto res_glsnnls_cached = SolveTotalGlsNnls(vec_y_noisy, glsnnls_full);
    const auto [vec_q_ref_gn, norm_ref_gn] = SolveGLSNNLS(vec_y_corr, mat_a, mat_v_full);
    ExpectVectorNear(res_glsnnls_cached.vec_q, vec_q_ref_gn, 1.e-10, "GLSNNLS_cached_vs_direct");
    ExpectNear(res_glsnnls_cached.objective_norm, norm_ref_gn, 1.e-10, "GLSNNLS_norm");
    if (res_glsnnls_cached.n_iter < 1)
        throw std::runtime_error("GLSNNLS noisy n_iter should be >= 1");

    // 2c. LCMV 由训练观测波形矩阵构建，验证无偏性 M*A = I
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

    // 2d. FGLS 非比例异方差重新加权验证（V2 与 V0 结构不同）
    const TMatrixD mat_v2_nonprop = MakeNonProportionalV2(true);
    FglsChargeModel fgls_model;
    AssignMatrix(fgls_model.mat_a, mat_a);
    AssignMatrix(fgls_model.mat_m_init, ols_model.mat_m);
    AssignMatrix(fgls_model.mat_v0, mat_v_zero_t0);
    AssignMatrix(fgls_model.mat_v2, mat_v2_nonprop);
    AssignVector(fgls_model.vec_bias, vec_bias);
    fgls_model.charge_tolerance = 1.e-8;
    fgls_model.max_iterations = 30;
    fgls_model.use_exact_constraints = false;

    double last_change = -1.;
    const auto res_fgls_clean = SolveTotalFgls(vec_y_clean, fgls_model, &last_change);
    if (!res_fgls_clean.is_valid || last_change > fgls_model.charge_tolerance)
        throw std::runtime_error("FGLS clean recovery failed: " + res_fgls_clean.status_message);
    ExpectVectorNear(res_fgls_clean.vec_q, vec_q_true, 1.e-9, "FGLS_clean");

    const auto res_fgls_noisy = SolveTotalFgls(vec_y_noisy, fgls_model, &last_change);
    if (!res_fgls_noisy.is_valid || last_change > fgls_model.charge_tolerance)
        throw std::runtime_error("FGLS non-proportional noisy solve failed: " + res_fgls_noisy.status_message);
    // 验证非比例 V2 确实改变了权重（解与初值 OLS 不同，且满足不动点 M(Q*) * y_corr == Q*）
    const TVectorD vec_q_init = ols_model.mat_m * vec_y_corr;
    if ((res_fgls_noisy.vec_q - vec_q_init).NormInf() < 1.e-2)
        throw std::runtime_error("FGLS non-proportional V2 did not reweight away from initial OLS");
    const TMatrixD mat_v_star = mat_v_zero_t0 + (res_fgls_noisy.q_total * res_fgls_noisy.q_total) * mat_v2_nonprop;
    const TVectorD vec_q_fixed_point = StableWhiten(mat_a, mat_v_star).M * vec_y_corr;
    ExpectVectorNear(res_fgls_noisy.vec_q, vec_q_fixed_point, 1.e-7, "FGLS_fixed_point");

    // 2e. 验证 TrackTotalSolver 与 ObservedYPhaseUtils 复用后的数值一致性
    const TVectorD q_track_ols = TrackTotalOls::solve_total_ols(mat_a, vec_y_corr);
    ExpectVectorNear(q_track_ols, vec_q_init, 1.e-12, "TrackTotal_solve_total_ols");
    const TVectorD q_obs_ols = Track1ObsYPhase::build_ols_matrix27(mat_a) * vec_y_corr;
    ExpectVectorNear(q_obs_ols, vec_q_init, 1.e-12, "ObservedYPhase_build_ols_matrix27");
    const TVectorD q_obs_nnls = Track1ObsYPhase::solve_nnls27(mat_a, vec_y_corr);
    const auto ref_nnls27 = SolveTotalNnls(vec_y_corr, mat_a, 1);
    ExpectVectorNear(q_obs_nnls, ref_nnls27.vec_q, 1.e-12, "ObservedYPhase_solve_nnls27");

    // ===== 3. 边界与异常输入测试 =====
    // 3a. 负方差
    TMatrixD mat_v_neg(mat_v_zero_t0);
    mat_v_neg(5, 5) = -1.0;
    ExpectThrows([&]() { BuildGlsChargeModel(mat_a, mat_v_neg); }, "GLS_negative_variance");
    ExpectThrows([&]() { BuildGlsNnlsChargeModel(mat_a, mat_v_neg); }, "GLSNNLS_negative_variance");

    // 3b. NaN / Inf
    TMatrixD mat_v_nan(mat_v_zero_t0);
    mat_v_nan(3, 3) = std::numeric_limits<double>::quiet_NaN();
    ExpectThrows([&]() { BuildGlsChargeModel(mat_a, mat_v_nan); }, "GLS_nan_cov");
    TVectorD vec_y_nan(vec_y_noisy);
    vec_y_nan(4) = std::numeric_limits<double>::quiet_NaN();
    ExpectThrows([&]() { SolveTotalOls(vec_y_nan, ols_model); }, "OLS_nan_waveform");

    // 3c. 非对称协方差
    TMatrixD mat_v_asym(mat_v_zero_t0);
    mat_v_asym(2, 5) += 0.5;
    ExpectThrows([&]() { BuildGlsChargeModel(mat_a, mat_v_asym); }, "GLS_asymmetric_cov");

    // 3d. 秩亏响应矩阵 A
    TMatrixD mat_a_rankdef(mat_a);
    TMatrixDColumn(mat_a_rankdef, 4) = TVectorD(TMatrixDColumn_const(mat_a_rankdef, 0));
    ExpectThrows([&]() { BuildOlsChargeModel(mat_a_rankdef, 1); }, "OLS_rank_deficient_A");
    ExpectThrows([&]() { BuildGlsChargeModel(mat_a_rankdef, mat_v_zero_t0); }, "GLS_rank_deficient_A");

    // 3e. 有效采样点不足（正方差行数 < 层数）
    TMatrixD mat_v_few(28, 28);
    for (int i = 1; i <= 3; ++i)
        mat_v_few(i, i) = 1.0;
    ExpectThrows([&]() { BuildGlsChargeModel(mat_a, mat_v_few, false); }, "GLS_too_few_active_samples");
    ExpectThrows([&]() { BuildGlsNnlsChargeModel(mat_a, mat_v_few); }, "GLSNNLS_too_few_active_samples");

    // 3f. FGLS 未收敛（max_iterations=1，极小容差）应返回 is_valid=false 且附带诊断信息
    FglsChargeModel fgls_nonconv(fgls_model);
    fgls_nonconv.max_iterations = 1;
    fgls_nonconv.charge_tolerance = 1.e-15;
    const auto res_nonconv = SolveTotalFgls(vec_y_noisy, fgls_nonconv, &last_change);
    if (res_nonconv.is_valid || res_nonconv.status_message.empty())
        throw std::runtime_error("FGLS non-convergence should set is_valid=false with status_message");

    std::cout << "TOTAL CHARGE SOLVERS TESTS PASSED (FGLS non-prop iters=" << res_fgls_noisy.n_iter
              << ", last_change=" << last_change
              << ", NNLS iters=" << res_nnls.n_iter
              << ", GLSNNLS iters=" << res_glsnnls_cached.n_iter << ")\n";
}
