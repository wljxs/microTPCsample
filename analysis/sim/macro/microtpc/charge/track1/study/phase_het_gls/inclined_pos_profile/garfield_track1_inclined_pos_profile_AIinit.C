#include "../../../../../../../pubilc/MatrixUtils.h"

#include <TDecompChol.h>
#include <TFile.h>
#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>
#include <TNamed.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
#include <TSystem.h>

namespace {

constexpr int kDirs = 2; // 0=X, 1=Y
constexpr int kSamples = 28;
constexpr int kActive = 27;       // 25..675 ns
constexpr int kHalfWin = 3;       // [-3, -2, -1, 0, +1, +2, +3] -> 7 strips (2.8 mm)
constexpr int kStripsWin = 2 * kHalfWin + 1; // 7
constexpr int kDim = kStripsWin * kActive;   // 189
constexpr int kLayers = 5;
constexpr double kPitchMm = 0.4;
constexpr double kAdcVar = 25.0;  // adcSigma = 5.0 ADC
constexpr double kTiny = 1e-12;

struct InclinedEvent {
    int event = 0;
    bool is_train = false;
    std::array<double, kDirs> truth_pos_mm{};
    std::array<double, kLayers> truth_ne{};
    std::array<std::map<int, std::array<double, kActive>>, kDirs> strip_waves;
    std::array<double, kDirs> raw_centroid_mm{};
    std::array<int, kDirs> valid{};
};

void extract_window(const std::map<int, std::array<double, kActive>>& sw, int center_strip_id, TVectorD& out) {
    if (out.GetNrows() != kDim)
        out.ResizeTo(kDim);
    out.Zero();
    for (int offset = -kHalfWin; offset <= kHalfWin; ++offset) {
        const auto it = sw.find(center_strip_id + offset);
        if (it == sw.end())
            continue;
        const int base = (offset + kHalfWin) * kActive;
        const auto& arr = it->second;
        for (int i_sample = 0; i_sample < kActive; ++i_sample)
            out(base + i_sample) = arr[i_sample];
    }
}

bool solve5x5(const TMatrixDSym& mat_g, const TVectorD& rhs, TVectorD& q_out) {
    TDecompChol chol(mat_g);
    if (!chol.Decompose())
        return false;
    q_out.ResizeTo(kLayers);
    q_out = rhs;
    return chol.Solve(q_out) && SimAnalysis::Finite(q_out);
}

struct Whitener {
    TMatrixD mat_w;
    int rank = 0;
    bool is_valid = false;

    Whitener() = default;
    Whitener(const Whitener& o) : mat_w(o.mat_w), rank(o.rank), is_valid(o.is_valid) {}
    Whitener& operator=(const Whitener& o) {
        if (this != &o) {
            rank = o.rank;
            is_valid = o.is_valid;
            mat_w.ResizeTo(o.mat_w);
            mat_w = o.mat_w;
        }
        return *this;
    }
};

Whitener build_whitener(const TMatrixD& mat_v, double rel_tol = 1e-10) {
    Whitener out;
    const int d = mat_v.GetNrows();
    TMatrixDSym sym = SimAnalysis::Symmetric(mat_v);
    TMatrixDSymEigen eig(sym);
    const TVectorD vals = eig.GetEigenValues();
    const TMatrixD vecs = eig.GetEigenVectors();
    double max_val = 0.;
    for (int i = 0; i < d; ++i)
        max_val = std::max(max_val, vals(i));
    if (!(max_val > 0.))
        return out;
    std::vector<int> kept;
    for (int i = 0; i < d; ++i)
        if (vals(i) > max_val * rel_tol)
            kept.push_back(i);
    out.rank = static_cast<int>(kept.size());
    out.mat_w.ResizeTo(out.rank, d);
    for (int i_row = 0; i_row < out.rank; ++i_row) {
        const int idx = kept[i_row];
        const double inv_sqrt = 1.0 / std::sqrt(vals(idx));
        for (int i_col = 0; i_col < d; ++i_col)
            out.mat_w(i_row, i_col) = vecs(i_col, idx) * inv_sqrt;
    }
    out.is_valid = (out.rank >= kLayers);
    return out;
}

struct Fast5ColProj {
    TMatrixD mat_a;
    TMatrixD mat_q;
    TMatrixDSym mat_g;

    void build(const TMatrixD& mat_a_in) {
        const int i_row = mat_a_in.GetNrows();
        mat_a.ResizeTo(i_row, kLayers);
        mat_a = mat_a_in;
        mat_q.ResizeTo(i_row, kLayers);
        for (int i_col = 0; i_col < kLayers; ++i_col) {
            TVectorD v(TMatrixDColumn_const(mat_a, i_col));
            for (int i_prev = 0; i_prev < i_col; ++i_prev) {
                TVectorD qk(TMatrixDColumn_const(mat_q, i_prev));
                v -= (qk * v) * qk;
            }
            const double nrm = std::sqrt(v * v);
            if (nrm > kTiny)
                v *= 1. / nrm;
            TMatrixDColumn(mat_q, i_col) = v;
        }
        mat_g.ResizeTo(kLayers, kLayers);
        TMatrixD mat_at(TMatrixD::kTransposed, mat_a);
        TMatrixD prod = mat_at * mat_a;
        mat_g = SimAnalysis::Symmetric(prod);
    }

    double min_chi2(const TVectorD& y, double y2) const {
        double proj2 = 0.;
        for (int i_col = 0; i_col < kLayers; ++i_col) {
            double dot = 0.;
            for (int i_row = 0; i_row < mat_q.GetNrows(); ++i_row)
                dot += mat_q(i_row, i_col) * y(i_row);
            proj2 += dot * dot;
        }
        return std::max(0., y2 - proj2);
    }

    TVectorD solve_q(const TVectorD& y) const {
        TVectorD rhs(kLayers);
        for (int i_col = 0; i_col < kLayers; ++i_col) {
            double dot = 0.;
            for (int i_row = 0; i_row < mat_a.GetNrows(); ++i_row)
                dot += mat_a(i_row, i_col) * y(i_row);
            rhs(i_col) = dot;
        }
        TVectorD q(kLayers);
        if (!solve5x5(mat_g, rhs, q))
            q.Zero();
        return q;
    }
};

struct Stats {
    Long64_t n = 0;
    double bias = 0., sd = 0., rmse = 0.;
};

Stats compute_stats(const std::vector<double>& v) {
    Stats i_strip;
    i_strip.n = static_cast<Long64_t>(v.size());
    if (i_strip.n == 0)
        return i_strip;
    double sum = 0., sum2 = 0.;
    for (double x : v) {
        sum += x;
        sum2 += x * x;
    }
    i_strip.bias = sum / i_strip.n;
    i_strip.rmse = std::sqrt(sum2 / i_strip.n);
    if (i_strip.n > 1) {
        double var = 0.;
        for (double x : v)
            var += (x - i_strip.bias) * (x - i_strip.bias);
        i_strip.sd = std::sqrt(var / (i_strip.n - 1));
    }
    return i_strip;
}

} // namespace

// 在双 20° 斜入射逐条准备文件（inclined_x20_y20/tau50ns/dt25ns/prepared.root，含 5 ADC 噪声）上，
// 利用固定入射角下的周期平移对称性，以 7 条对齐窗口（189 维）构建 20 档 189x5 五层模板与协方差；
// 验证时以积分重心最近条为中心在 [-1, 0, +1] 三个相邻条 × 20 亚条距档（共 60 点，覆盖 ±0.6 mm）上搜索，
// 对比 centroid_raw、profile_7strip_5layer_ols、profile_7strip_5layer_gls 与 profile_7strip_5layer_het_gls。
void garfield_track1_inclined_pos_profile_AIinit(
    const char* strip_prepared_file = "result/sim/microtpc/charge/track1/data/strip/inclined_x20_y20/tau50ns/dt25ns/prepared.root",
    const char* sim_event_file = "data/sim/tracks/without_delta/inclined_x20_y20/events.root",
    const char* output_file = "result/sim/microtpc/charge/track1/study/phase_het_gls/inclined_x20_y20/tau50ns/dt25ns/strip_pos_profile.root",
    int n_grid_bins = 20,
    Long64_t max_val_events = 0) {
    // ===== 1. 读取模拟真值 track_mid_x / track_mid_y =====
    TFile f_sim(sim_event_file, "READ");
    auto* sim_tree = f_sim.Get<TTree>("tree");
    if (f_sim.IsZombie() || !sim_tree)
        throw std::runtime_error("无法打开斜入射模拟树");
    int s_ev = 0;
    double mid_x = 0., mid_y = 0.;
    sim_tree->SetBranchStatus("*", 0);
    for (const char* i_bin : {"event", "track_mid_x", "track_mid_y"})
        sim_tree->SetBranchStatus(i_bin, 1);
    sim_tree->SetBranchAddress("event", &s_ev);
    sim_tree->SetBranchAddress("track_mid_x", &mid_x);
    sim_tree->SetBranchAddress("track_mid_y", &mid_y);
    std::map<int, std::array<double, kDirs>> truth_pos_by_event;
    for (Long64_t i = 0; i < sim_tree->GetEntries(); ++i) {
        if (sim_tree->GetEntry(i) <= 0)
            throw std::runtime_error("读取模拟真值失败");
        truth_pos_by_event[s_ev] = {mid_x, mid_y};
    }
    f_sim.Close();

    // ===== 2. 读取逐条准备文件 =====
    TFile f_strip(strip_prepared_file, "READ");
    auto* obs_tree = f_strip.Get<TTree>("observations");
    if (f_strip.IsZombie() || !obs_tree)
        throw std::runtime_error("无法打开斜入射逐条准备文件");
    int event = 0;
    bool is_cal = false;
    double truth_ne[kLayers]{};
    std::vector<int>* types = nullptr;
    std::vector<int>* strip_ids = nullptr;
    std::vector<double>* observed = nullptr;
    obs_tree->SetBranchAddress("event", &event);
    obs_tree->SetBranchAddress("calibration", &is_cal);
    obs_tree->SetBranchAddress("truth_ne", truth_ne);
    obs_tree->SetBranchAddress("types", &types);
    obs_tree->SetBranchAddress("strip_ids", &strip_ids);
    obs_tree->SetBranchAddress("observed", &observed);

    std::vector<InclinedEvent> train_ev, val_ev;
    train_ev.reserve(5000);
    val_ev.reserve(5000);

    for (Long64_t i = 0; i < obs_tree->GetEntries(); ++i) {
        if (obs_tree->GetEntry(i) <= 0)
            throw std::runtime_error("读取逐条观测树失败");
        if (!is_cal && max_val_events > 0 && static_cast<Long64_t>(val_ev.size()) >= max_val_events)
            continue;

        InclinedEvent ev;
        ev.event = event;
        ev.is_train = is_cal;
        ev.truth_pos_mm = truth_pos_by_event.at(event);
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            ev.truth_ne[i_layer] = truth_ne[i_layer];

        const int n_strips = static_cast<int>(types->size());
        std::array<double, kDirs> pos_sum{}, pos_mom{};
        for (int i_strip = 0; i_strip < n_strips; ++i_strip) {
            const int d = (*types)[i_strip];
            const int sid = (*strip_ids)[i_strip];
            std::array<double, kActive> arr{};
            double sum = 0.;
            for (int i_sample = 1; i_sample < kSamples; ++i_sample) {
                const double v = (*observed)[i_strip * kSamples + i_sample];
                arr[i_sample - 1] = v;
                sum += v;
            }
            ev.strip_waves[d][sid] = arr;
            if (sum > 0.) {
                pos_sum[d] += sum;
                pos_mom[d] += sum * ((sid + 0.5) * kPitchMm);
            }
        }
        for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
            if (pos_sum[i_dir] > kTiny) {
                ev.valid[i_dir] = 1;
                ev.raw_centroid_mm[i_dir] = pos_mom[i_dir] / pos_sum[i_dir];
            }
        }
        if (is_cal)
            train_ev.push_back(std::move(ev));
        else
            val_ev.push_back(std::move(ev));
    }
    f_strip.Close();

    // ===== 3. 训练集标定：按真值所在条 s_truth = floor(u_truth / 0.4) 对齐，建 20 档 189x5 模板与协方差 =====
    const double u_min = -0.5 * kPitchMm;
    const double u_max = 0.5 * kPitchMm;
    const double step = (u_max - u_min) / n_grid_bins;

    std::array<std::vector<TMatrixD>, kDirs> tpl_a;
    std::array<std::vector<Fast5ColProj>, kDirs> ols_proj, gls_proj;
    std::array<Whitener, kDirs> within_w;

    struct HetBinCache {
        TMatrixD mat_u_t = TMatrixD(kDim, kDim);
        TVectorD vec_eig = TVectorD(kDim);
        TMatrixD mat_u_a = TMatrixD(kDim, kLayers);
    };
    std::array<std::vector<HetBinCache>, kDirs> het_cache;

    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        std::vector<std::vector<std::pair<const InclinedEvent*, int>>> bin_train(n_grid_bins);
        for (const auto& ev : train_ev) {
            if (!ev.valid[i_dir])
                continue;
            const int s_truth = static_cast<int>(std::floor(ev.truth_pos_mm[i_dir] / kPitchMm));
            const double du = ev.truth_pos_mm[i_dir] - (s_truth + 0.5) * kPitchMm;
            const int i_bin = std::clamp(static_cast<int>(std::floor((du - u_min) / step)), 0, n_grid_bins - 1);
            bin_train[i_bin].push_back({&ev, s_truth});
        }

        tpl_a[i_dir].assign(n_grid_bins, TMatrixD(kDim, kLayers));
        ols_proj[i_dir].resize(n_grid_bins);
        std::vector<TVectorD> all_res;
        all_res.reserve(train_ev.size());
        TVectorD mean_all_res(kDim);
        mean_all_res.Zero();

        std::vector<TMatrixD> bin_v(n_grid_bins, TMatrixD(kDim, kDim));
        std::vector<double> bin_mean_q2(n_grid_bins, 1.0);
        TVectorD y_buf(kDim);

        for (int i_bin = 0; i_bin < n_grid_bins; ++i_bin) {
            const auto& subset = bin_train[i_bin];
            const int nb = static_cast<int>(subset.size());
            if (nb < 15)
                throw std::runtime_error(Form("斜入射方向 %d 档 %d 训练样本不足 (%d)", i_dir, i_bin, nb));
            TMatrixDSym mat_q_qt(kLayers);
            mat_q_qt.Zero();
            TMatrixD mat_y_qt(kDim, kLayers);
            mat_y_qt.Zero();
            double sum_q2 = 0.;
            for (const auto& item : subset) {
                const auto* ev = item.first;
                const int s_truth = item.second;
                extract_window(ev->strip_waves[i_dir], s_truth, y_buf);
                double q_tot = 0.;
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    q_tot += ev->truth_ne[i_layer];
                sum_q2 += q_tot * q_tot;
                for (int i_layer1 = 0; i_layer1 < kLayers; ++i_layer1) {
                    for (int i_layer2 = i_layer1; i_layer2 < kLayers; ++i_layer2)
                        mat_q_qt(i_layer1, i_layer2) += ev->truth_ne[i_layer1] * ev->truth_ne[i_layer2];
                    for (int i_row = 0; i_row < kDim; ++i_row)
                        mat_y_qt(i_row, i_layer1) += y_buf(i_row) * ev->truth_ne[i_layer1];
                }
            }
            for (int i_layer1 = 0; i_layer1 < kLayers; ++i_layer1)
                for (int i_layer2 = 0; i_layer2 < i_layer1; ++i_layer2)
                    mat_q_qt(i_layer1, i_layer2) = mat_q_qt(i_layer2, i_layer1);
            bin_mean_q2[i_bin] = sum_q2 / static_cast<double>(nb);

            TDecompChol chol_q(mat_q_qt);
            if (!chol_q.Decompose())
                throw std::runtime_error("Q*Q^T Cholesky 分解失败");
            TMatrixD mat_a(kDim, kLayers);
            for (int i_row = 0; i_row < kDim; ++i_row) {
                TVectorD rhs(kLayers);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    rhs(i_layer) = mat_y_qt(i_row, i_layer);
                chol_q.Solve(rhs);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    mat_a(i_row, i_layer) = rhs(i_layer);
            }
            tpl_a[i_dir][i_bin] = mat_a;
            ols_proj[i_dir][i_bin].build(mat_a);

            TVectorD mean_b(kDim);
            mean_b.Zero();
            std::vector<TVectorD> res_b;
            res_b.reserve(nb);
            for (const auto& item : subset) {
                const auto* ev = item.first;
                const int s_truth = item.second;
                extract_window(ev->strip_waves[i_dir], s_truth, y_buf);
                TVectorD q(kLayers);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    q(i_layer) = ev->truth_ne[i_layer];
                TVectorD vec_res = y_buf - mat_a * q;
                mean_b += vec_res;
                mean_all_res += vec_res;
                res_b.push_back(vec_res);
                all_res.push_back(std::move(vec_res));
            }
            mean_b *= 1. / static_cast<double>(nb);
            bin_v[i_bin].Zero();
            for (const auto& vec_res : res_b) {
                TVectorD c = vec_res - mean_b;
                bin_v[i_bin].Rank1Update(c, 1.);
            }
            bin_v[i_bin] *= 1. / static_cast<double>(nb - 1);
        }

        // 合并档内残差协方差 V_within (189x189, 5000 事例估计非常稳健)
        mean_all_res *= 1. / static_cast<double>(all_res.size());
        TMatrixD mat_v_within(kDim, kDim);
        mat_v_within.Zero();
        for (const auto& i_row : all_res) {
            TVectorD c = i_row - mean_all_res;
            mat_v_within.Rank1Update(c, 1.);
        }
        mat_v_within *= 1. / static_cast<double>(all_res.size() - 1);
        within_w[i_dir] = build_whitener(mat_v_within);
        if (!within_w[i_dir].is_valid)
            throw std::runtime_error("斜入射 V_within 白化失败");

        gls_proj[i_dir].resize(n_grid_bins);
        het_cache[i_dir].resize(n_grid_bins);
        for (int i_bin = 0; i_bin < n_grid_bins; ++i_bin) {
            gls_proj[i_dir][i_bin].build(within_w[i_dir].mat_w * tpl_a[i_dir][i_bin]);
            // 189x189 维度较高，单档约 250 样本，采用 50% 向 V_within 收缩保证特征值稳定
            TMatrixD mat_v_blend = 0.5 * bin_v[i_bin] + 0.5 * mat_v_within;
            for (int i = 0; i < kDim; ++i)
                mat_v_blend(i, i) -= kAdcVar;
            mat_v_blend *= 1. / std::max(bin_mean_q2[i_bin], 1.0);
            TMatrixDSym sym = SimAnalysis::Symmetric(mat_v_blend);
            TMatrixDSymEigen eig(sym);
            const TVectorD vals = eig.GetEigenValues();
            const TMatrixD vecs = eig.GetEigenVectors();
            het_cache[i_dir][i_bin].mat_u_t.Transpose(vecs);
            for (int i = 0; i < kDim; ++i)
                het_cache[i_dir][i_bin].vec_eig(i) = std::max(0., vals(i));
            het_cache[i_dir][i_bin].mat_u_a = het_cache[i_dir][i_bin].mat_u_t * tpl_a[i_dir][i_bin];
        }
    }

    // ===== 4. 独立验证：在 [-1, 0, +1] 三个相邻条 × 20 亚条距档（共 60 点）上周期搜索 =====
    const int n_total_pts = 3 * n_grid_bins;
    auto parabolic_periodic_pos = [&](const std::vector<double>& score, int best_idx, int ref_strip_id) -> double {
        double idx_cont = best_idx + 0.5;
        if (best_idx > 0 && best_idx < n_total_pts - 1) {
            const double cm = score[best_idx - 1], c0 = score[best_idx], cp = score[best_idx + 1];
            const double denom = cm - 2. * c0 + cp;
            if (denom > kTiny) {
                const double delta = std::clamp(0.5 * (cm - cp) / denom, -0.5, 0.5);
                idx_cont = best_idx + 0.5 + delta;
            }
        }
        // idx=0 对应 (refStripId - 1) 的左边界 = (refStripId - 1) * kPitchMm
        return (ref_strip_id - 1.0) * kPitchMm + idx_cont * step;
    };

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie())
        throw std::runtime_error(std::string("无法创建输出文件：") + output_file);
    auto* data_dir = output.mkdir("data");
    data_dir->cd();
    TNamed("solve_status", "failed").Write();

    int out_ev = 0, out_dir = 0;
    double out_truth_pos = 0., out_pos_raw = 0., out_pos_ols = 0., out_pos_gls = 0., out_pos_het = 0.;
    double out_q_truth = 0., out_q_ols = 0., out_q_gls = 0., out_q_het = 0.;
    TTree out_tree("events", "track1 双 20 度斜入射 7 条 189x5 Profile GLS 位置与总电荷对比");
    out_tree.Branch("event", &out_ev);
    out_tree.Branch("direction", &out_dir);
    out_tree.Branch("truth_pos_mm", &out_truth_pos);
    out_tree.Branch("pos_centroid_raw_mm", &out_pos_raw);
    out_tree.Branch("pos_profile_ols_mm", &out_pos_ols);
    out_tree.Branch("pos_profile_gls_mm", &out_pos_gls);
    out_tree.Branch("pos_profile_het_gls_mm", &out_pos_het);
    out_tree.Branch("truth_q_tot", &out_q_truth);
    out_tree.Branch("q_profile_ols", &out_q_ols);
    out_tree.Branch("q_profile_gls", &out_q_gls);
    out_tree.Branch("q_profile_het_gls", &out_q_het);

    constexpr int kMethods = 4;
    std::array<std::array<std::vector<double>, kMethods>, kDirs> pos_res_um;
    std::array<std::array<std::vector<double>, 3>, kDirs> q_res;

    for (const auto& ev : val_ev) {
        double q_tot_truth = 0.;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            q_tot_truth += ev.truth_ne[i_layer];
        for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
            if (!ev.valid[i_dir])
                continue;
            const double p_raw = ev.raw_centroid_mm[i_dir];
            const int ref_strip = static_cast<int>(std::floor(p_raw / kPitchMm));

            // 预提取 3 个相邻条中心对应的 189 维窗口与白化向量
            std::array<TVectorD, 3> y_win;
            std::array<double, 3> y_win2{};
            std::array<TVectorD, 3> wy_win;
            std::array<double, 3> wy_win2{};
            for (int i_window = 0; i_window < 3; ++i_window) {
                extract_window(ev.strip_waves[i_dir], ref_strip + (i_window - 1), y_win[i_window]);
                y_win2[i_window] = y_win[i_window] * y_win[i_window];
                wy_win[i_window].ResizeTo(within_w[i_dir].rank);
                wy_win[i_window] = within_w[i_dir].mat_w * y_win[i_window];
                wy_win2[i_window] = wy_win[i_window] * wy_win[i_window];
            }

            // 1. profile_7strip_5layer_ols (60 点)
            std::vector<double> c_ols(n_total_pts, 0.);
            int best_ols = 0;
            for (int i_window = 0; i_window < 3; ++i_window) {
                for (int i_bin = 0; i_bin < n_grid_bins; ++i_bin) {
                    const int idx = i_window * n_grid_bins + i_bin;
                    c_ols[idx] = ols_proj[i_dir][i_bin].min_chi2(y_win[i_window], y_win2[i_window]);
                    if (c_ols[idx] < c_ols[best_ols])
                        best_ols = idx;
                }
            }
            const double p_ols = parabolic_periodic_pos(c_ols, best_ols, ref_strip);
            const TVectorD q_vec_ols = ols_proj[i_dir][best_ols % n_grid_bins].solve_q(y_win[best_ols / n_grid_bins]);
            double q_ols = 0.;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                q_ols += q_vec_ols(i_layer);

            // 2. profile_7strip_5layer_gls (60 点)
            std::vector<double> c_gls(n_total_pts, 0.);
            int best_gls = 0;
            for (int i_window = 0; i_window < 3; ++i_window) {
                for (int i_bin = 0; i_bin < n_grid_bins; ++i_bin) {
                    const int idx = i_window * n_grid_bins + i_bin;
                    c_gls[idx] = gls_proj[i_dir][i_bin].min_chi2(wy_win[i_window], wy_win2[i_window]);
                    if (c_gls[idx] < c_gls[best_gls])
                        best_gls = idx;
                }
            }
            const double p_gls = parabolic_periodic_pos(c_gls, best_gls, ref_strip);
            const TVectorD q_vec_gls = gls_proj[i_dir][best_gls % n_grid_bins].solve_q(wy_win[best_gls / n_grid_bins]);
            double q_gls = 0.;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                q_gls += q_vec_gls(i_layer);

            // 3. profile_7strip_5layer_het_gls（仅在 bestGls ± 3 档局部窗口精化，兼顾速度与精确异方差似然）
            const double q2 = std::max(0., q_gls) * std::max(0., q_gls);
            const int lo_idx = std::max(0, best_gls - 4);
            const int hi_idx = std::min(n_total_pts - 1, best_gls + 4);
            std::vector<double> nll_het(n_total_pts, 1e30);
            int best_het = best_gls;
            TVectorD best_q_het = q_vec_gls;
            for (int idx = lo_idx; idx <= hi_idx; ++idx) {
                const int i_window = idx / n_grid_bins;
                const int i_bin = idx % n_grid_bins;
                const auto& hc = het_cache[i_dir][i_bin];
                const TVectorD z = hc.mat_u_t * y_win[i_window];
                TMatrixDSym mat_g(kLayers);
                mat_g.Zero();
                TVectorD rhs(kLayers);
                rhs.Zero();
                double log_det = 0.;
                for (int i_row = 0; i_row < kDim; ++i_row) {
                    const double var = kAdcVar + q2 * hc.vec_eig(i_row);
                    const double inv_v = 1.0 / var;
                    log_det += std::log(var);
                    for (int i_layer1 = 0; i_layer1 < kLayers; ++i_layer1) {
                        const double a1 = hc.mat_u_a(i_row, i_layer1);
                        rhs(i_layer1) += inv_v * a1 * z(i_row);
                        for (int i_layer2 = i_layer1; i_layer2 < kLayers; ++i_layer2)
                            mat_g(i_layer1, i_layer2) += inv_v * a1 * hc.mat_u_a(i_row, i_layer2);
                    }
                }
                for (int i_layer1 = 0; i_layer1 < kLayers; ++i_layer1)
                    for (int i_layer2 = 0; i_layer2 < i_layer1; ++i_layer2)
                        mat_g(i_layer1, i_layer2) = mat_g(i_layer2, i_layer1);
                TVectorD qb(kLayers);
                if (!solve5x5(mat_g, rhs, qb))
                    qb.Zero();
                double chi2 = 0.;
                for (int i_row = 0; i_row < kDim; ++i_row) {
                    const double var = kAdcVar + q2 * hc.vec_eig(i_row);
                    double pred = 0.;
                    for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                        pred += hc.mat_u_a(i_row, i_layer) * qb(i_layer);
                    const double diff = z(i_row) - pred;
                    chi2 += diff * diff / var;
                }
                nll_het[idx] = log_det + chi2;
                if (idx == lo_idx || nll_het[idx] < nll_het[best_het]) {
                    best_het = idx;
                    best_q_het = qb;
                }
            }
            const double p_het = parabolic_periodic_pos(nll_het, best_het, ref_strip);
            double q_het = 0.;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                q_het += best_q_het(i_layer);

            out_ev = ev.event;
            out_dir = i_dir;
            out_truth_pos = ev.truth_pos_mm[i_dir];
            out_pos_raw = p_raw;
            out_pos_ols = p_ols;
            out_pos_gls = p_gls;
            out_pos_het = p_het;
            out_q_truth = q_tot_truth;
            out_q_ols = q_ols;
            out_q_gls = q_gls;
            out_q_het = q_het;
            out_tree.Fill();

            pos_res_um[i_dir][0].push_back((p_raw - out_truth_pos) * 1000.0);
            pos_res_um[i_dir][1].push_back((p_ols - out_truth_pos) * 1000.0);
            pos_res_um[i_dir][2].push_back((p_gls - out_truth_pos) * 1000.0);
            pos_res_um[i_dir][3].push_back((p_het - out_truth_pos) * 1000.0);
            q_res[i_dir][0].push_back(q_ols - q_tot_truth);
            q_res[i_dir][1].push_back(q_gls - q_tot_truth);
            q_res[i_dir][2].push_back(q_het - q_tot_truth);
        }
    }

    const char* d_names[kDirs] = {"X (track_mid_x)", "Y (track_mid_y)"};
    const char* m_names[kMethods] = {
        "centroid_raw", "profile_7strip_5layer_ols",
        "profile_7strip_5layer_gls", "profile_7strip_5layer_het_gls"
    };
    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        std::cout << "\n===== track1 双 20° 斜入射 " << d_names[i_dir] << "（验证数 = " << pos_res_um[i_dir][0].size() << "）=====\n";
        std::cout << std::left << std::setw(32) << "Method"
                  << std::right << std::setw(10) << "PosBias" << std::setw(10) << "PosSD"
                  << std::setw(10) << "PosRMSE" << std::setw(12) << "QTotRMSE" << "\n";
        for (int i_method = 0; i_method < kMethods; ++i_method) {
            const auto ps = compute_stats(pos_res_um[i_dir][i_method]);
            std::cout << std::left << std::setw(32) << m_names[i_method]
                      << std::right << std::fixed << std::setprecision(2)
                      << std::setw(10) << ps.bias << std::setw(10) << ps.sd << std::setw(10) << ps.rmse;
            if (i_method >= 1) {
                const auto qs = compute_stats(q_res[i_dir][i_method - 1]);
                std::cout << std::setw(12) << qs.rmse;
            } else {
                std::cout << std::setw(12) << "-";
            }
            std::cout << "\n";
        }
    }

    data_dir->cd();
    out_tree.Write();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
    output.Close();
}
