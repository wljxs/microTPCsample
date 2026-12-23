#ifndef TRACK1_OBSERVED_Y_PHASE_UTILS_AIINIT_H
#define TRACK1_OBSERVED_Y_PHASE_UTILS_AIINIT_H

#include "../../../../../../pubilc/MatrixUtils.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace Track1ObsYPhase {

constexpr int kSamples = 28;
constexpr int kLayers = 5;
constexpr int kBins = 10;
constexpr int kDirs = 2; // 0=X, 1=Y

struct PreparedTrackEvent {
    int event = 0;
    double truth_y = 0.;
    int truth_bin = -1;
    double reco_y = 0.;
    int reco_bin = -1;
    int eta_bin = -1;
    int reco_status = 0; // 0=成功，1=无正 Y 电荷
    std::array<double, kLayers> truth_ne{};
    std::array<TVectorD, kDirs> observed = {TVectorD(kSamples), TVectorD(kSamples)};
};

struct PreparedDataset {
    std::array<TMatrixD, kDirs> mat_fixed_a;
    std::array<TMatrixD, kDirs> mat_vwave;
    std::array<std::array<TMatrixD, kBins>, kDirs> mat_phase_a;
    double phase_origin_mm = 0.8;
    double pitch_mm = 0.4;
    std::vector<PreparedTrackEvent> events;
};

inline int phase_bin_from_y(double y_mm, double origin_mm, double pitch_mm, int n_bins = kBins) {
    double rel = std::fmod(y_mm - origin_mm, pitch_mm);
    if (rel < 0.)
        rel += pitch_mm;
    int bin = static_cast<int>(std::floor(rel / (pitch_mm / static_cast<double>(n_bins))));
    if (bin < 0)
        bin = 0;
    if (bin >= n_bins)
        bin = n_bins - 1;
    return bin;
}

inline PreparedDataset load_prepared_dataset(const char* prepared_file, Long64_t max_events = 0) {
    if (max_events < 0)
        throw std::runtime_error("验证事例上限必须非负");
    TFile input(prepared_file, "READ");
    if (input.IsZombie())
        throw std::runtime_error(std::string("无法打开准备文件：") + prepared_file);
    const auto* status = input.Get<TNamed>("data/solve_status");
    auto* tree = input.Get<TTree>("data/events");
    if (!status || TString(status->GetTitle()) != "success" || !tree)
        throw std::runtime_error("准备文件缺少有效 solve_status 或 data/events");

    PreparedDataset ds;
    const char* dir_names[kDirs] = {"X", "Y"};
    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        const auto* a_ptr = input.Get<TMatrixD>(Form("data/A_fixed_%s", dir_names[i_dir]));
        const auto* v_ptr = input.Get<TMatrixD>(Form("data/Vwave_%s", dir_names[i_dir]));
        if (!a_ptr || !v_ptr)
            throw std::runtime_error("准备文件缺少固定 A 或 Vwave");
        ds.mat_fixed_a[i_dir].ResizeTo(*a_ptr);
        ds.mat_fixed_a[i_dir] = *a_ptr;
        ds.mat_vwave[i_dir].ResizeTo(*v_ptr);
        ds.mat_vwave[i_dir] = *v_ptr;
        for (int i_bin = 0; i_bin < kBins; ++i_bin) {
            const auto* p_ptr = input.Get<TMatrixD>(Form("data/A_%s_%d", dir_names[i_dir], i_bin));
            if (!p_ptr)
                throw std::runtime_error("准备文件缺少分档模板 A");
            ds.mat_phase_a[i_dir][i_bin].ResizeTo(*p_ptr);
            ds.mat_phase_a[i_dir][i_bin] = *p_ptr;
        }
    }
    ds.phase_origin_mm = input.Get<TParameter<double>>("data/phase_origin_mm")->GetVal();
    ds.pitch_mm = input.Get<TParameter<double>>("data/pitch_mm")->GetVal();

    int ev = 0;
    double truth_y = 0.;
    int truth_bin = -1;
    double reco_y = 0.;
    int reco_bin = -1;
    int eta_bin = -1;
    int reco_status = 0;
    double truth_ne[kLayers]{};
    double obs_x[kSamples]{};
    double obs_y[kSamples]{};
    tree->SetBranchAddress("event", &ev);
    tree->SetBranchAddress("truth_y_mm", &truth_y);
    tree->SetBranchAddress("truth_bin", &truth_bin);
    tree->SetBranchAddress("reco_y_mm", &reco_y);
    tree->SetBranchAddress("reco_bin", &reco_bin);
    tree->SetBranchAddress("eta_bin", &eta_bin);
    tree->SetBranchAddress("reco_status", &reco_status);
    tree->SetBranchAddress("truth_ne", truth_ne);
    tree->SetBranchAddress("observed_X", obs_x);
    tree->SetBranchAddress("observed_Y", obs_y);

    const Long64_t n_entries = (max_events > 0) ? std::min(max_events, tree->GetEntries()) : tree->GetEntries();
    ds.events.reserve(n_entries);
    for (Long64_t i = 0; i < n_entries; ++i) {
        if (tree->GetEntry(i) <= 0)
            throw std::runtime_error("读取准备事例失败");
        PreparedTrackEvent item;
        item.event = ev;
        item.truth_y = truth_y;
        item.truth_bin = truth_bin;
        item.reco_y = reco_y;
        item.reco_bin = reco_bin;
        item.eta_bin = eta_bin;
        item.reco_status = reco_status;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            item.truth_ne[i_layer] = truth_ne[i_layer];
        for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
            item.observed[0][i_sample] = obs_x[i_sample];
            item.observed[1][i_sample] = obs_y[i_sample];
        }
        ds.events.push_back(std::move(item));
    }
    return ds;
}

// 缓存 Cholesky 白化分解（U^T * U = Vwave），供 5 层 GLSNNLS 快速调用。
struct CachedWhitener {
    TMatrixD mat_upper_chol = TMatrixD(kSamples, kSamples);
    TMatrixD mat_a_white = TMatrixD(kSamples, kLayers);
};

inline CachedWhitener build_whitener(const TMatrixD& mat_a, const TMatrixD& mat_v_wave) {
    TMatrixDSym mat_v_sym(kSamples);
    for (int i_row = 0; i_row < kSamples; ++i_row) {
        for (int i_col = i_row; i_col < kSamples; ++i_col) {
            const double val = 0.5 * (mat_v_wave(i_row, i_col) + mat_v_wave(i_col, i_row));
            mat_v_sym(i_row, i_col) = val;
            mat_v_sym(i_col, i_row) = val;
        }
    }
    TDecompChol chol(mat_v_sym);
    if (!chol.Decompose())
        throw std::runtime_error("5 层 Vwave Cholesky 分解失败");
    CachedWhitener w;
    w.mat_upper_chol.ResizeTo(kSamples, kSamples);
    w.mat_upper_chol = chol.GetU();
    w.mat_a_white.ResizeTo(kSamples, kLayers);
    for (int i_col = 0; i_col < kLayers; ++i_col) {
        for (int i_row = 0; i_row < kSamples; ++i_row) {
            double sum = mat_a(i_row, i_col);
            for (int i_prev = 0; i_prev < i_row; ++i_prev)
                sum -= w.mat_upper_chol(i_prev, i_row) * w.mat_a_white(i_prev, i_col);
            w.mat_a_white(i_row, i_col) = sum / w.mat_upper_chol(i_row, i_row);
        }
    }
    return w;
}

inline TVectorD solve_gls_nnls_cached(const CachedWhitener& w, const TVectorD& y) {
    TVectorD vec_y_white(kSamples);
    for (int i_row = 0; i_row < kSamples; ++i_row) {
        double sum = y[i_row];
        for (int i_prev = 0; i_prev < i_row; ++i_prev)
            sum -= w.mat_upper_chol(i_prev, i_row) * vec_y_white[i_prev];
        vec_y_white[i_row] = sum / w.mat_upper_chol(i_row, i_row);
    }
    const auto solved = SimAnalysis::SolveNNLSLawHanson(vec_y_white, w.mat_a_white);
    if (!SimAnalysis::Finite(solved.first))
        throw std::runtime_error("5 层 GLSNNLS 返回非有限解");
    return solved.first;
}

inline TVectorD solve_nnls27(const TMatrixD& mat_a, const TVectorD& y) {
    constexpr int kActive = kSamples - 1;
    TMatrixD mat_a27(kActive, kLayers);
    TVectorD vec_y27(kActive);
    for (int i_sample = 1; i_sample < kSamples; ++i_sample) {
        vec_y27[i_sample - 1] = y[i_sample];
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            mat_a27(i_sample - 1, i_layer) = mat_a(i_sample, i_layer);
    }
    const auto solved = SimAnalysis::SolveNNLSLawHanson(vec_y27, mat_a27);
    if (!SimAnalysis::Finite(solved.first))
        throw std::runtime_error("5 层 NNLS 返回非有限解");
    return solved.first;
}

inline TMatrixD build_ols_matrix27(const TMatrixD& mat_a) {
    TMatrixD mat_vols(kSamples, kSamples);
    for (int i_sample = 1; i_sample < kSamples; ++i_sample)
        mat_vols(i_sample, i_sample) = 1.;
    return SimAnalysis::Whiten(mat_a, mat_vols).M;
}

inline void compute_stats(const std::vector<double>& residuals, double& bias, double& sd, double& rmse) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    if (residuals.empty()) {
        bias = nan;
        sd = nan;
        rmse = nan;
        return;
    }
    const double n = static_cast<double>(residuals.size());
    double sum = 0.;
    double sum_sq = 0.;
    for (double r : residuals) {
        sum += r;
        sum_sq += r * r;
    }
    bias = sum / n;
    rmse = std::sqrt(sum_sq / n);
    if (residuals.size() < 2) {
        sd = nan;
        return;
    }
    double var_sum = 0.;
    for (double r : residuals) {
        const double d = r - bias;
        var_sum += d * d;
    }
    sd = std::sqrt(var_sum / (n - 1.));
}

} // namespace Track1ObsYPhase

#endif
