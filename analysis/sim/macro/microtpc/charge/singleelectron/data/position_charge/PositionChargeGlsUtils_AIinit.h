#ifndef POSITION_CHARGE_GLS_UTILS_AIINIT_H
#define POSITION_CHARGE_GLS_UTILS_AIINIT_H

#include "../../../../../../pubilc/MatrixUtils.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace PositionChargeGls {

constexpr int kStrips = 3;
constexpr int kSamples = 28;
constexpr int kStripDims = kStrips * kSamples;
constexpr double kPitchMm = .4;

struct PreparedEvent {
    bool is_train = false;
    int event = 0;
    int ne = 0;
    int phase = 0;
    Long64_t source_entry = -1;
    bool unseen_source = false;
    double truth_y = 0.;
    int y_pos_status = 0;
    double gls_y_pos_mm = 0.;
    double gls_y_lin_pos_mm = 0.;
    TVectorD total_waveform = TVectorD(kSamples);    // X 三条求和总波形
    TVectorD concat_waveform = TVectorD(kStripDims); // X 三条拼接 84 维波形
    TVectorD y_total_waveform = TVectorD(kSamples);  // Y 三条取反后求和总波形
    TVectorD y_concat_waveform = TVectorD(kStripDims);
};

struct GlsModel {
    TVectorD vec_response;
    TVectorD vec_bias;
    TMatrixD mat_Vwave;
    TMatrixD mat_M;
    double model_variance = 0.;
    Long64_t count = 0;
};

inline std::vector<PreparedEvent> load_prepared_events(const char* prepared_file,
                                                      Long64_t max_validation_entries = 0) {
    if (max_validation_entries < 0)
        throw std::runtime_error("验证事例上限必须非负");
    TFile file_in(prepared_file, "READ");
    if (file_in.IsZombie())
        throw std::runtime_error(std::string("无法打开准备文件：") + prepared_file);
    const auto* named_status = file_in.Get<TNamed>("data/solve_status");
    auto* t_events = file_in.Get<TTree>("data/events");
    if (!named_status || TString(named_status->GetTitle()) != "success" || !t_events)
        throw std::runtime_error("准备文件缺少有效 solve_status 或 data/events");

    bool is_train = false;
    int event = 0;
    int ne = 0;
    int phase = 0;
    Long64_t source_entry = -1;
    bool unseen_source = false;
    double truth_y = 0.;
    int y_pos_status = 0;
    double gls_y_pos_mm = 0.;
    double gls_y_lin_pos_mm = 0.;
    double x_total_buf[kSamples]{};
    double x_concat_buf[kStripDims]{};
    double y_total_buf[kSamples]{};
    double y_concat_buf[kStripDims]{};

    t_events->SetBranchAddress("is_train", &is_train);
    t_events->SetBranchAddress("event", &event);
    t_events->SetBranchAddress("ne", &ne);
    t_events->SetBranchAddress("phase", &phase);
    t_events->SetBranchAddress("source_entry", &source_entry);
    t_events->SetBranchAddress("unseen_source", &unseen_source);
    t_events->SetBranchAddress("truth_y_mm", &truth_y);
    t_events->SetBranchAddress("y_pos_status", &y_pos_status);
    t_events->SetBranchAddress("gls_y_pos_mm", &gls_y_pos_mm);
    t_events->SetBranchAddress("gls_y_lin_pos_mm", &gls_y_lin_pos_mm);
    t_events->SetBranchAddress("x_total_waveform", x_total_buf);
    t_events->SetBranchAddress("x_strip_waveform", x_concat_buf);
    t_events->SetBranchAddress("y_total_waveform", y_total_buf);
    t_events->SetBranchAddress("y_strip_waveform", y_concat_buf);

    std::vector<PreparedEvent> vec_events;
    vec_events.reserve(t_events->GetEntries());
    Long64_t val_count = 0;
    for (Long64_t i_entry = 0; i_entry < t_events->GetEntries(); ++i_entry) {
        if (t_events->GetEntry(i_entry) <= 0)
            throw std::runtime_error("读取准备文件事例失败");
        if (!is_train && max_validation_entries > 0 && val_count >= max_validation_entries)
            continue;
        PreparedEvent item;
        item.is_train = is_train;
        item.event = event;
        item.ne = ne;
        item.phase = phase;
        item.source_entry = source_entry;
        item.unseen_source = unseen_source;
        item.truth_y = truth_y;
        item.y_pos_status = y_pos_status;
        item.gls_y_pos_mm = gls_y_pos_mm;
        item.gls_y_lin_pos_mm = gls_y_lin_pos_mm;
        for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
            item.total_waveform[i_sample] = x_total_buf[i_sample];
            item.y_total_waveform[i_sample] = y_total_buf[i_sample];
        }
        for (int i_dim = 0; i_dim < kStripDims; ++i_dim) {
            item.concat_waveform[i_dim] = x_concat_buf[i_dim];
            item.y_concat_waveform[i_dim] = y_concat_buf[i_dim];
        }
        if (!is_train)
            ++val_count;
        vec_events.push_back(std::move(item));
    }
    return vec_events;
}

// 【定义】单电荷同方差 GLS：A = sum(y)/sum(ne)，b = mean(y - ne*A)，Vwave 按 N-1 归一，
// 使用公共入口 SimAnalysis::WhitenWithExactConstraints 求固定权重 M。
inline GlsModel fit_single_charge_gls(const std::vector<const PreparedEvent*>& vec_subset,
                                      bool use_concat,
                                      bool use_y = false) {
    const int dim = use_concat ? kStripDims : kSamples;
    if (vec_subset.size() < 2)
        throw std::runtime_error("GLS 标定子集样本数少于 2");
    GlsModel model;
    model.count = static_cast<Long64_t>(vec_subset.size());
    model.vec_response.ResizeTo(dim);
    model.vec_response.Zero();
    double sum_ne = 0.;
    auto get_wave = [use_concat, use_y](const PreparedEvent* event_row) -> const TVectorD& {
        if (use_y)
            return use_concat ? event_row->y_concat_waveform : event_row->y_total_waveform;
        return use_concat ? event_row->concat_waveform : event_row->total_waveform;
    };
    for (const auto* event_row : vec_subset) {
        model.vec_response += get_wave(event_row);
        sum_ne += event_row->ne;
    }
    if (!(sum_ne > 0.))
        throw std::runtime_error("训练 ne 之和必须为正");
    model.vec_response *= 1. / sum_ne;

    model.vec_bias.ResizeTo(dim);
    model.vec_bias.Zero();
    std::vector<TVectorD> vec_residuals;
    vec_residuals.reserve(vec_subset.size());
    for (const auto* event_row : vec_subset) {
        TVectorD vec_residual = get_wave(event_row);
        vec_residual -= static_cast<double>(event_row->ne) * model.vec_response;
        model.vec_bias += vec_residual;
        vec_residuals.push_back(std::move(vec_residual));
    }
    model.vec_bias *= 1. / static_cast<double>(vec_subset.size());

    model.mat_Vwave.ResizeTo(dim, dim);
    model.mat_Vwave.Zero();
    for (const auto& vec_residual : vec_residuals) {
        TVectorD vec_centered = vec_residual - model.vec_bias;
        model.mat_Vwave.Rank1Update(vec_centered, 1.);
    }
    model.mat_Vwave *= 1. / static_cast<double>(vec_subset.size() - 1);

    TMatrixD mat_A(dim, 1);
    TMatrixDColumn(mat_A, 0) = model.vec_response;
    const auto solved = SimAnalysis::WhitenWithExactConstraints(mat_A, model.mat_Vwave);
    if (!std::isfinite(solved.C(0, 0)) || solved.C(0, 0) < 0.)
        throw std::runtime_error("GLS 白化得到无效模型电荷方差");
    model.mat_M.ResizeTo(solved.M);
    model.mat_M = solved.M;
    model.model_variance = solved.C(0, 0);
    return model;
}

// 【定义】单电荷 OLS：沿用五层重建口径，A 与训练残差均值 b 同 GLS，权重矩阵取 25–675 ns 等权
// （0 ns 采样权重为零），用 SimAnalysis::Whiten(A, I_25-675) 求 M；验证 Q = M * (y - b)。
inline GlsModel fit_single_charge_ols(const std::vector<const PreparedEvent*>& vec_subset,
                                      bool use_y = false) {
    GlsModel model = fit_single_charge_gls(vec_subset, false, use_y);
    TMatrixD mat_V_ols(kSamples, kSamples);
    for (int i_sample = 1; i_sample < kSamples; ++i_sample)
        mat_V_ols(i_sample, i_sample) = 1.;
    TMatrixD mat_A(kSamples, 1);
    TMatrixDColumn(mat_A, 0) = model.vec_response;
    const auto solved = SimAnalysis::Whiten(mat_A, mat_V_ols);
    model.mat_M.ResizeTo(solved.M);
    model.mat_M = solved.M;
    // OLS 的电荷方差按训练残差协方差传播：M * Vwave * M^T。
    const TMatrixD mat_V_charge = solved.M * model.mat_Vwave * TMatrixD(TMatrixD::kTransposed, solved.M);
    model.model_variance = mat_V_charge(0, 0);
    if (!std::isfinite(model.model_variance) || model.model_variance < 0.)
        throw std::runtime_error("OLS 电荷方差无效");
    return model;
}

// 【定义】单电荷同方差 LCMV：A = sum(y)/sum(ne)，V_obs 为训练观测波形减训练观测均值后的样本协方差（N-1），
// 使用公共入口 SimAnalysis::WhitenWithExactConstraints 求固定权重 M；验证时直接 Q = M * y（bias 为零）。
inline GlsModel fit_single_charge_lcmv(const std::vector<const PreparedEvent*>& vec_subset,
                                       bool use_concat,
                                       bool use_y = false) {
    const int dim = use_concat ? kStripDims : kSamples;
    if (vec_subset.size() < 2)
        throw std::runtime_error("LCMV 标定子集样本数少于 2");
    GlsModel model;
    model.count = static_cast<Long64_t>(vec_subset.size());
    model.vec_response.ResizeTo(dim);
    model.vec_response.Zero();
    TVectorD vec_obs_mean(dim);
    vec_obs_mean.Zero();
    double sum_ne = 0.;
    auto get_wave = [use_concat, use_y](const PreparedEvent* event_row) -> const TVectorD& {
        if (use_y)
            return use_concat ? event_row->y_concat_waveform : event_row->y_total_waveform;
        return use_concat ? event_row->concat_waveform : event_row->total_waveform;
    };
    for (const auto* event_row : vec_subset) {
        const TVectorD& vec_y = get_wave(event_row);
        model.vec_response += vec_y;
        vec_obs_mean += vec_y;
        sum_ne += event_row->ne;
    }
    if (!(sum_ne > 0.))
        throw std::runtime_error("训练 ne 之和必须为正");
    model.vec_response *= 1. / sum_ne;
    vec_obs_mean *= 1. / static_cast<double>(vec_subset.size());

    model.vec_bias.ResizeTo(dim);
    model.vec_bias.Zero();
    model.mat_Vwave.ResizeTo(dim, dim);
    model.mat_Vwave.Zero();
    for (const auto* event_row : vec_subset) {
        TVectorD vec_centered = get_wave(event_row) - vec_obs_mean;
        model.mat_Vwave.Rank1Update(vec_centered, 1.);
    }
    model.mat_Vwave *= 1. / static_cast<double>(vec_subset.size() - 1);

    TMatrixD mat_A(dim, 1);
    TMatrixDColumn(mat_A, 0) = model.vec_response;
    const auto solved = SimAnalysis::WhitenWithExactConstraints(mat_A, model.mat_Vwave);
    if (!std::isfinite(solved.C(0, 0)) || solved.C(0, 0) < 0.)
        throw std::runtime_error("LCMV 白化得到无效模型电荷方差");
    model.mat_M.ResizeTo(solved.M);
    model.mat_M = solved.M;
    model.model_variance = solved.C(0, 0);
    return model;
}

inline double apply_gls(const GlsModel& model, const TVectorD& waveform) {
    const TVectorD vec_centered = waveform - model.vec_bias;
    const TVectorD vec_q = model.mat_M * vec_centered;
    if (!std::isfinite(vec_q[0]))
        throw std::runtime_error("验证电荷重建结果非有限");
    return vec_q[0];
}

// 【定义】单电荷 NNLS：沿用 OLS 的 25–675 ns（27 点）等权口径，调用公共 Lawson-Hanson NNLS
// 求解 min_{q>=0} ||A_27 * q - (y_27 - b_27)||_2^2。use_bias=false 用于逐条 Y 电荷重建。
inline double apply_nnls(const GlsModel& model, const TVectorD& waveform, bool use_bias = true) {
    constexpr int n_active = kSamples - 1;
    TVectorD vec_rhs(n_active);
    TMatrixD mat_A(n_active, 1);
    for (int i_sample = 1; i_sample < kSamples; ++i_sample) {
        vec_rhs[i_sample - 1] = waveform[i_sample] - (use_bias ? model.vec_bias[i_sample] : 0.);
        mat_A(i_sample - 1, 0) = model.vec_response[i_sample];
    }
    const auto solved = SimAnalysis::SolveNNLSLawHanson(vec_rhs, mat_A);
    if (!std::isfinite(solved.first[0]))
        throw std::runtime_error("NNLS 电荷重建结果非有限");
    return solved.first[0];
}

// 【定义】缓存正方差采样上的 Cholesky 白化分解（U^T * U = V_pos），供逐事例 GLSNNLS 复用，
// 避免每事例重复分解；在无噪时自动跳过方差为零的 0 ns 采样点。
struct GlsNnlsModel {
    GlsModel base;
    std::vector<int> vec_active_indices;
    TMatrixD mat_upper_chol;
    TMatrixD mat_A_white;
};

inline GlsNnlsModel fit_single_charge_gls_nnls(const std::vector<const PreparedEvent*>& vec_subset,
                                               bool use_y = false) {
    GlsNnlsModel model{fit_single_charge_gls(vec_subset, false, use_y), {}, {}, {}};
    for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
        if (model.base.mat_Vwave(i_sample, i_sample) > 0.)
            model.vec_active_indices.push_back(i_sample);
    }
    const int n_active = static_cast<int>(model.vec_active_indices.size());
    if (n_active == 0)
        throw std::runtime_error("GLSNNLS 无正方差采样点");
    TMatrixDSym mat_V_sub(n_active);
    TMatrixD mat_A_sub(n_active, 1);
    for (int i_active = 0; i_active < n_active; ++i_active) {
        const int i_sample = model.vec_active_indices[i_active];
        mat_A_sub(i_active, 0) = model.base.vec_response[i_sample];
        for (int j_active = i_active; j_active < n_active; ++j_active) {
            const int j_sample = model.vec_active_indices[j_active];
            const double value = 0.5 * (model.base.mat_Vwave(i_sample, j_sample) +
                                        model.base.mat_Vwave(j_sample, i_sample));
            mat_V_sub(i_active, j_active) = value;
            mat_V_sub(j_active, i_active) = value;
        }
    }
    TDecompChol chol(mat_V_sub);
    if (!chol.Decompose())
        throw std::runtime_error("GLSNNLS 正方差子协方差 Cholesky 分解失败");
    model.mat_upper_chol.ResizeTo(n_active, n_active);
    model.mat_upper_chol = chol.GetU();
    // 解 U^T * A_white = A_sub（前向代换）
    model.mat_A_white.ResizeTo(n_active, 1);
    for (int i_active = 0; i_active < n_active; ++i_active) {
        double sum = mat_A_sub(i_active, 0);
        for (int i_prev = 0; i_prev < i_active; ++i_prev)
            sum -= model.mat_upper_chol(i_prev, i_active) * model.mat_A_white(i_prev, 0);
        model.mat_A_white(i_active, 0) = sum / model.mat_upper_chol(i_active, i_active);
    }
    return model;
}

inline double apply_gls_nnls(const GlsNnlsModel& model, const TVectorD& waveform, bool use_bias = true) {
    const int n_active = static_cast<int>(model.vec_active_indices.size());
    TVectorD vec_y_white(n_active);
    for (int i_active = 0; i_active < n_active; ++i_active) {
        const int i_sample = model.vec_active_indices[i_active];
        double sum = waveform[i_sample] - (use_bias ? model.base.vec_bias[i_sample] : 0.);
        for (int i_prev = 0; i_prev < i_active; ++i_prev)
            sum -= model.mat_upper_chol(i_prev, i_active) * vec_y_white[i_prev];
        vec_y_white[i_active] = sum / model.mat_upper_chol(i_active, i_active);
    }
    const auto solved = SimAnalysis::SolveNNLSLawHanson(vec_y_white, model.mat_A_white);
    if (!std::isfinite(solved.first[0]))
        throw std::runtime_error("GLSNNLS 电荷重建结果非有限");
    return solved.first[0];
}

inline std::vector<double> compute_quantile_edges(std::vector<double> vec_vals, int n_bins) {
    std::sort(vec_vals.begin(), vec_vals.end());
    std::vector<double> vec_edges;
    vec_edges.reserve(n_bins - 1);
    for (int i_bin = 1; i_bin < n_bins; ++i_bin) {
        const size_t i_value = (vec_vals.size() * static_cast<size_t>(i_bin)) / static_cast<size_t>(n_bins);
        vec_edges.push_back(vec_vals[i_value]);
    }
    return vec_edges;
}

inline int find_quantile_bin(double value, const std::vector<double>& vec_edges) {
    int i_bin = 0;
    while (i_bin < static_cast<int>(vec_edges.size()) && value >= vec_edges[i_bin])
        ++i_bin;
    return i_bin;
}

inline void compute_stats(const std::vector<double>& vec_residuals, double& bias, double& sd, double& rmse) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    if (vec_residuals.empty()) {
        bias = nan;
        sd = nan;
        rmse = nan;
        return;
    }
    const double n_samples = static_cast<double>(vec_residuals.size());
    double sum = 0.;
    double sum_sq = 0.;
    for (double residual : vec_residuals) {
        sum += residual;
        sum_sq += residual * residual;
    }
    bias = sum / n_samples;
    rmse = std::sqrt(sum_sq / n_samples);
    if (vec_residuals.size() < 2) {
        sd = nan;
        return;
    }
    double var_sum = 0.;
    for (double residual : vec_residuals) {
        const double diff = residual - bias;
        var_sum += diff * diff;
    }
    sd = std::sqrt(var_sum / (n_samples - 1.));
}

} // namespace PositionChargeGls

#endif
