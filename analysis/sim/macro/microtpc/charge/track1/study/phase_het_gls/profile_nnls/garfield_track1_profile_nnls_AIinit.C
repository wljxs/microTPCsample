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

namespace {

constexpr int kDirs = 2; // 0=X, 1=Y
constexpr int kSamples = 28;
constexpr int kActive = 27;
constexpr int kLayers = 5;
constexpr double kPitchMm = 0.4;
constexpr double kZMidMm = 2.5;
constexpr double kTiny = 1e-12;
constexpr double kTierLower[kLayers] = {0.1, 1.0451819, 2.0903639, 3.1355458, 4.1807278};
constexpr double kTierUpper[kLayers] = {1.0451819, 2.0903639, 3.1355458, 4.1807278, 5.0};

struct StripEvent {
    int event = 0;
    std::array<double, kDirs> truth_pos_mm{};
    std::array<double, kLayers> truth_ne{};
    std::array<std::map<int, std::array<double, kActive>>, kDirs> strip_waves;
    std::array<double, kDirs> raw_centroid_mm{};
    std::array<int, kDirs> valid{};
};

void extract_window(const std::map<int, std::array<double, kActive>>& sw, int center_id, int half_win, TVectorD& out) {
    const int n_s = 2 * half_win + 1;
    if (out.GetNrows() != n_s * kActive)
        out.ResizeTo(n_s * kActive);
    out.Zero();
    for (int off = -half_win; off <= half_win; ++off) {
        const auto it = sw.find(center_id + off);
        if (it == sw.end())
            continue;
        const int base = (off + half_win) * kActive;
        for (int i_sample = 0; i_sample < kActive; ++i_sample)
            out(base + i_sample) = it->second[i_sample];
    }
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
    double max_v = 0.;
    for (int i = 0; i < d; ++i)
        max_v = std::max(max_v, vals(i));
    if (!(max_v > 0.))
        return out;
    std::vector<int> kept;
    for (int i = 0; i < d; ++i)
        if (vals(i) > max_v * rel_tol)
            kept.push_back(i);
    out.rank = static_cast<int>(kept.size());
    out.mat_w.ResizeTo(out.rank, d);
    for (int i_row = 0; i_row < out.rank; ++i_row) {
        const int idx = kept[i_row];
        const double inv_s = 1.0 / std::sqrt(vals(idx));
        for (int i_col = 0; i_col < d; ++i_col)
            out.mat_w(i_row, i_col) = vecs(i_col, idx) * inv_s;
    }
    out.is_valid = (out.rank >= kLayers);
    return out;
}

// 精确 QR 约化：将任意 D x 5 的最小二乘/NNLS 严格等价约化为 5 x 5 问题 ||z - R q||^2 + (||y||^2 - ||z||^2)
struct Exact5ColQr {
    TMatrixD mat_q; // rank x 5
    TMatrixD mat_r; // 5 x 5 上三角

    void build(const TMatrixD& mat_a) {
        const int rows = mat_a.GetNrows();
        mat_q.ResizeTo(rows, kLayers);
        mat_r.ResizeTo(kLayers, kLayers);
        mat_r.Zero();
        for (int i_col = 0; i_col < kLayers; ++i_col) {
            TVectorD v(TMatrixDColumn_const(mat_a, i_col));
            for (int i_prev = 0; i_prev < i_col; ++i_prev) {
                TVectorD qk(TMatrixDColumn_const(mat_q, i_prev));
                const double rkj = qk * v;
                mat_r(i_prev, i_col) = rkj;
                v -= rkj * qk;
            }
            const double nrm = std::sqrt(v * v);
            mat_r(i_col, i_col) = nrm;
            if (nrm > kTiny)
                v *= 1. / nrm;
            TMatrixDColumn(mat_q, i_col) = v;
        }
    }

    // 返回无约束最小卡方及无约束解 qUnc
    double solve_unc(const TVectorD& y, double y2, TVectorD& z_out, TVectorD& q_unc) const {
        z_out.ResizeTo(kLayers);
        double z2 = 0.;
        for (int i_col = 0; i_col < kLayers; ++i_col) {
            double dot = 0.;
            for (int i_row = 0; i_row < mat_q.GetNrows(); ++i_row)
                dot += mat_q(i_row, i_col) * y(i_row);
            z_out(i_col) = dot;
            z2 += dot * dot;
        }
        q_unc.ResizeTo(kLayers);
        for (int i_col = kLayers - 1; i_col >= 0; --i_col) {
            double s = z_out(i_col);
            for (int i_layer = i_col + 1; i_layer < kLayers; ++i_layer)
                s -= mat_r(i_col, i_layer) * q_unc(i_layer);
            q_unc(i_col) = (std::abs(mat_r(i_col, i_col)) > kTiny) ? (s / mat_r(i_col, i_col)) : 0.;
        }
        return std::max(0., y2 - z2);
    }

    // 精确 NNLS：若无约束解全非负则零开销直接返回；否则调用 5x5 Lawson-Hanson
    double solve_nnls(const TVectorD& y, double y2, TVectorD& q_nnls) const {
        TVectorD z(kLayers), q_unc(kLayers);
        const double chi2_unc = solve_unc(y, y2, z, q_unc);
        bool are_all_positive = true;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            if (q_unc(i_layer) < 0.)
                are_all_positive = false;
        if (are_all_positive) {
            q_nnls.ResizeTo(kLayers);
            q_nnls = q_unc;
            return chi2_unc;
        }
        const auto solved = SimAnalysis::SolveNNLSLawHanson(z, mat_r);
        q_nnls.ResizeTo(kLayers);
        q_nnls = solved.first;
        const TVectorD r5 = z - mat_r * q_nnls;
        return chi2_unc + (r5 * r5);
    }
};

struct Stats {
    double bias = 0., sd = 0., rmse = 0.;
};

Stats compute_stats(const std::vector<double>& v) {
    Stats s;
    if (v.empty())
        return s;
    double sum = 0., sum2 = 0.;
    for (double x : v) {
        sum += x;
        sum2 += x * x;
    }
    s.bias = sum / v.size();
    s.rmse = std::sqrt(sum2 / v.size());
    if (v.size() > 1) {
        double var = 0.;
        for (double x : v)
            var += (x - s.bias) * (x - s.bias);
        s.sd = std::sqrt(var / (v.size() - 1));
    }
    return s;
}

std::vector<StripEvent> load_events(const char* strip_file, const char* sim_file, bool use_train, Long64_t max_events) {
    TFile f_sim(sim_file, "READ");
    auto* sim_tree = f_sim.Get<TTree>("tree");
    int s_ev = 0;
    double mx = 0., my = 0.;
    sim_tree->SetBranchStatus("*", 0);
    for (const char* i_bin : {"event", "track_mid_x", "track_mid_y"})
        sim_tree->SetBranchStatus(i_bin, 1);
    sim_tree->SetBranchAddress("event", &s_ev);
    sim_tree->SetBranchAddress("track_mid_x", &mx);
    sim_tree->SetBranchAddress("track_mid_y", &my);
    std::map<int, std::array<double, kDirs>> truth_pos;
    for (Long64_t i = 0; i < sim_tree->GetEntries(); ++i) {
        sim_tree->GetEntry(i);
        truth_pos[s_ev] = {mx, my};
    }
    f_sim.Close();

    TFile f_strip(strip_file, "READ");
    auto* obs_tree = f_strip.Get<TTree>("observations");
    int event = 0;
    bool is_cal = false;
    double truth_ne[kLayers]{};
    std::vector<int>* types = nullptr;
    std::vector<int>* sids = nullptr;
    std::vector<double>* obs = nullptr;
    obs_tree->SetBranchAddress("event", &event);
    obs_tree->SetBranchAddress("calibration", &is_cal);
    obs_tree->SetBranchAddress("truth_ne", truth_ne);
    obs_tree->SetBranchAddress("types", &types);
    obs_tree->SetBranchAddress("strip_ids", &sids);
    obs_tree->SetBranchAddress("observed", &obs);

    std::vector<StripEvent> out;
    out.reserve(max_events > 0 ? max_events : 5000);
    for (Long64_t i = 0; i < obs_tree->GetEntries(); ++i) {
        obs_tree->GetEntry(i);
        if (is_cal != use_train)
            continue;
        if (max_events > 0 && static_cast<Long64_t>(out.size()) >= max_events)
            break;
        StripEvent ev;
        ev.event = event;
        ev.truth_pos_mm = truth_pos.at(event);
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            ev.truth_ne[i_layer] = truth_ne[i_layer];
        std::array<double, kDirs> ps{}, pm{};
        for (std::size_t s = 0; s < types->size(); ++s) {
            const int d = (*types)[s];
            const int sid = (*sids)[s];
            std::array<double, kActive> arr{};
            double sum = 0.;
            for (int i_sample = 1; i_sample < kSamples; ++i_sample) {
                const double v = (*obs)[s * kSamples + i_sample];
                arr[i_sample - 1] = v;
                sum += v;
            }
            ev.strip_waves[d][sid] = arr;
            if (sum > 0.) {
                ps[d] += sum;
                pm[d] += sum * ((sid + 0.5) * kPitchMm);
            }
        }
        for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
            if (ps[i_dir] > kTiny) {
                ev.valid[i_dir] = 1;
                ev.raw_centroid_mm[i_dir] = pm[i_dir] / ps[i_dir];
            }
        }
        out.push_back(std::move(ev));
    }
    f_strip.Close();
    return out;
}

// 辅助：训练 20 档多条 5 层模板与 V_within
void train_multi_strip_templates(const std::vector<StripEvent>& train_ev, int half_win, int n_bins,
                              std::array<std::vector<TMatrixD>, kDirs>& tpl_out,
                              std::array<Whitener, kDirs>& whitener_out) {
    const int dim = (2 * half_win + 1) * kActive;
    const double u_min = -0.5 * kPitchMm;
    const double step = kPitchMm / n_bins;
    TVectorD y_buf(dim);

    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        std::vector<std::vector<std::pair<const StripEvent*, int>>> bin_tr(n_bins);
        for (const auto& ev : train_ev) {
            if (!ev.valid[i_dir])
                continue;
            const int s_truth = static_cast<int>(std::floor(ev.truth_pos_mm[i_dir] / kPitchMm));
            const double du = ev.truth_pos_mm[i_dir] - (s_truth + 0.5) * kPitchMm;
            const int i_bin = std::clamp(static_cast<int>(std::floor((du - u_min) / step)), 0, n_bins - 1);
            bin_tr[i_bin].push_back({&ev, s_truth});
        }
        tpl_out[i_dir].assign(n_bins, TMatrixD(dim, kLayers));
        std::vector<TVectorD> all_res;
        all_res.reserve(train_ev.size());
        TVectorD mean_res(dim);
        mean_res.Zero();

        for (int i_bin = 0; i_bin < n_bins; ++i_bin) {
            const auto& sub = bin_tr[i_bin];
            TMatrixDSym mat_q_qt(kLayers);
            mat_q_qt.Zero();
            TMatrixD mat_y_qt(dim, kLayers);
            mat_y_qt.Zero();
            for (const auto& item : sub) {
                const auto* ev = item.first;
                const int s_truth = item.second;
                extract_window(ev->strip_waves[i_dir], s_truth, half_win, y_buf);
                for (int i_layer1 = 0; i_layer1 < kLayers; ++i_layer1) {
                    for (int i_layer2 = i_layer1; i_layer2 < kLayers; ++i_layer2)
                        mat_q_qt(i_layer1, i_layer2) += ev->truth_ne[i_layer1] * ev->truth_ne[i_layer2];
                    for (int i_row = 0; i_row < dim; ++i_row)
                        mat_y_qt(i_row, i_layer1) += y_buf(i_row) * ev->truth_ne[i_layer1];
                }
            }
            for (int i_layer1 = 0; i_layer1 < kLayers; ++i_layer1)
                for (int i_layer2 = 0; i_layer2 < i_layer1; ++i_layer2)
                    mat_q_qt(i_layer1, i_layer2) = mat_q_qt(i_layer2, i_layer1);
            TDecompChol chol_q(mat_q_qt);
            chol_q.Decompose();
            TMatrixD mat_a(dim, kLayers);
            for (int i_row = 0; i_row < dim; ++i_row) {
                TVectorD rhs(kLayers);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    rhs(i_layer) = mat_y_qt(i_row, i_layer);
                chol_q.Solve(rhs);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    mat_a(i_row, i_layer) = rhs(i_layer);
            }
            tpl_out[i_dir][i_bin] = mat_a;
            for (const auto& item : sub) {
                const auto* ev = item.first;
                const int s_truth = item.second;
                extract_window(ev->strip_waves[i_dir], s_truth, half_win, y_buf);
                TVectorD q(kLayers);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    q(i_layer) = ev->truth_ne[i_layer];
                TVectorD vec_res = y_buf - mat_a * q;
                mean_res += vec_res;
                all_res.push_back(std::move(vec_res));
            }
        }
        mean_res *= 1. / static_cast<double>(all_res.size());
        TMatrixD mat_v(dim, dim);
        mat_v.Zero();
        for (const auto& vec_res : all_res) {
            TVectorD c = vec_res - mean_res;
            mat_v.Rank1Update(c, 1.);
        }
        mat_v *= 1. / static_cast<double>(all_res.size() - 1);
        whitener_out[i_dir] = build_whitener(mat_v);
    }
}

} // namespace

// 精确 5x5 QR 约化 Profile NNLS / GLSNNLS 对比测试：
// mode == 0：直入射（0°）已知角 3 条 81x5，对比 OLS / NNLS / GLS / GLSNNLS 的位置、总电荷及 L0-L4 单层 RMSE；
// mode == 1：双 20° 斜入射已知角 7 条 189x5，对比 OLS / NNLS / GLS / GLSNNLS 的位置、总电荷及 L0-L4 单层 RMSE；
// mode == 2：未知入射角二维（仅用 0° 训练，测双 20°），对比 profile_2d_ols vs profile_2d_nnls 的位置、角度、总电荷及 L0-L4 RMSE。
void garfield_track1_profile_nnls_AIinit(int run_mode = 1, Long64_t max_val_events = 0) {
    const char* norm_strip = "result/sim/microtpc/charge/track1/data/strip/normal/tau50ns/dt25ns/prepared.root";
    const char* norm_sim = "data/sim/tracks/without_delta/normal/events.root";
    const char* inc_strip = "result/sim/microtpc/charge/track1/data/strip/inclined_x20_y20/tau50ns/dt25ns/prepared.root";
    const char* inc_sim = "data/sim/tracks/without_delta/inclined_x20_y20/events.root";

    if (run_mode == 0 || run_mode == 1) {
        const bool is_inc = (run_mode == 1);
        const int half_win = is_inc ? 3 : 1;
        const int n_bins = 20;
        const int n_shifts = is_inc ? 3 : 1; // 直入射 1 档对齐最大条，斜入射 3 相邻条周期搜索
        const double step = kPitchMm / n_bins;

        const auto train_ev = load_events(is_inc ? inc_strip : norm_strip, is_inc ? inc_sim : norm_sim, true, 0);
        const auto val_ev = load_events(is_inc ? inc_strip : norm_strip, is_inc ? inc_sim : norm_sim, false, max_val_events);

        std::array<std::vector<TMatrixD>, kDirs> tpl;
        std::array<Whitener, kDirs> whit;
        train_multi_strip_templates(train_ev, half_win, n_bins, tpl, whit);

        std::array<std::vector<Exact5ColQr>, kDirs> qr_ols, qr_gls;
        for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
            qr_ols[i_dir].resize(n_bins);
            qr_gls[i_dir].resize(n_bins);
            for (int i_bin = 0; i_bin < n_bins; ++i_bin) {
                qr_ols[i_dir][i_bin].build(tpl[i_dir][i_bin]);
                qr_gls[i_dir][i_bin].build(whit[i_dir].mat_w * tpl[i_dir][i_bin]);
            }
        }

        // 4 种方法：0=OLS, 1=NNLS, 2=GLS, 3=GLSNNLS
        const char* m_names[4] = {"profile_ols", "profile_nnls", "profile_gls", "profile_glsnnls"};
        std::array<std::array<std::vector<double>, 4>, kDirs> pos_res, q_tot_res;
        std::array<std::array<std::array<std::vector<double>, kLayers>, 4>, kDirs> q_lay_res;

        const int n_pts = n_shifts * n_bins;
        auto parabolic = [&](const std::vector<double>& sc, int best, int ref_strip) -> double {
            double c = best + 0.5;
            if (best > 0 && best < n_pts - 1) {
                const double cm = sc[best - 1], c0 = sc[best], cp = sc[best + 1];
                const double den = cm - 2. * c0 + cp;
                if (den > kTiny)
                    c = best + 0.5 + std::clamp(0.5 * (cm - cp) / den, -0.5, 0.5);
            }
            const int start_strip = is_inc ? (ref_strip - 1) : ref_strip;
            return start_strip * kPitchMm + c * step;
        };

        for (const auto& ev : val_ev) {
            double q_true_tot = 0.;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                q_true_tot += ev.truth_ne[i_layer];
            for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
                if (!ev.valid[i_dir])
                    continue;
                int ref_strip = static_cast<int>(std::floor(ev.raw_centroid_mm[i_dir] / kPitchMm));
                if (!is_inc) {
                    // 直入射用最大积分条
                    double best_i = -1e30;
                    for (const auto& item : ev.strip_waves[i_dir]) {
                        const int sid = item.first;
                        const auto& arr = item.second;
                        double s = 0.;
                        for (double v : arr)
                            s += v;
                        if (s > best_i) {
                            best_i = s;
                            ref_strip = sid;
                        }
                    }
                }
                std::vector<TVectorD> y_w(n_shifts), wy_w(n_shifts);
                std::vector<double> y2(n_shifts), wy2(n_shifts);
                for (int i_window = 0; i_window < n_shifts; ++i_window) {
                    const int s_id = is_inc ? (ref_strip + i_window - 1) : ref_strip;
                    extract_window(ev.strip_waves[i_dir], s_id, half_win, y_w[i_window]);
                    y2[i_window] = y_w[i_window] * y_w[i_window];
                    wy_w[i_window].ResizeTo(whit[i_dir].rank);
                    wy_w[i_window] = whit[i_dir].mat_w * y_w[i_window];
                    wy2[i_window] = wy_w[i_window] * wy_w[i_window];
                }

                std::array<std::vector<double>, 4> sc;
                for (int i_method = 0; i_method < 4; ++i_method)
                    sc[i_method].assign(n_pts, 0.);
                std::array<int, 4> best{};
                std::array<TVectorD, 4> best_q;
                for (int i_method = 0; i_method < 4; ++i_method)
                    best_q[i_method].ResizeTo(kLayers);

                TVectorD z_tmp(kLayers), q_tmp(kLayers);
                for (int i_window = 0; i_window < n_shifts; ++i_window) {
                    for (int i_bin = 0; i_bin < n_bins; ++i_bin) {
                        const int idx = i_window * n_bins + i_bin;
                        sc[0][idx] = qr_ols[i_dir][i_bin].solve_unc(y_w[i_window], y2[i_window], z_tmp, q_tmp);
                        if (idx == 0 || sc[0][idx] < sc[0][best[0]]) { best[0] = idx; best_q[0] = q_tmp; }

                        sc[1][idx] = qr_ols[i_dir][i_bin].solve_nnls(y_w[i_window], y2[i_window], q_tmp);
                        if (idx == 0 || sc[1][idx] < sc[1][best[1]]) { best[1] = idx; best_q[1] = q_tmp; }

                        sc[2][idx] = qr_gls[i_dir][i_bin].solve_unc(wy_w[i_window], wy2[i_window], z_tmp, q_tmp);
                        if (idx == 0 || sc[2][idx] < sc[2][best[2]]) { best[2] = idx; best_q[2] = q_tmp; }

                        sc[3][idx] = qr_gls[i_dir][i_bin].solve_nnls(wy_w[i_window], wy2[i_window], q_tmp);
                        if (idx == 0 || sc[3][idx] < sc[3][best[3]]) { best[3] = idx; best_q[3] = q_tmp; }
                    }
                }
                for (int i_method = 0; i_method < 4; ++i_method) {
                    const double p = parabolic(sc[i_method], best[i_method], ref_strip);
                    pos_res[i_dir][i_method].push_back((p - ev.truth_pos_mm[i_dir]) * 1000.0);
                    double qt = 0.;
                    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                        qt += best_q[i_method](i_layer);
                        q_lay_res[i_dir][i_method][i_layer].push_back(best_q[i_method](i_layer) - ev.truth_ne[i_layer]);
                    }
                    q_tot_res[i_dir][i_method].push_back(qt - q_true_tot);
                }
            }
        }

        const char* d_names[2] = {"X", "Y"};
        std::cout << "\n===== " << (is_inc ? "双 20° 斜入射 (7 条 189x5)" : "直入射 (3 条 81x5)")
                  << " Profile OLS/NNLS/GLS/GLSNNLS 对比（n=" << val_ev.size() << "）=====\n";
        for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
            std::cout << "--- " << d_names[i_dir] << " 方向 ---\n"
                      << std::left << std::setw(18) << "Method"
                      << std::right << std::setw(9) << "PosRMSE" << std::setw(9) << "QTot"
                      << std::setw(9) << "L0" << std::setw(9) << "L1" << std::setw(9) << "L2"
                      << std::setw(9) << "L3" << std::setw(9) << "L4" << "\n";
            for (int i_method = 0; i_method < 4; ++i_method) {
                std::cout << std::left << std::setw(18) << m_names[i_method]
                          << std::right << std::fixed << std::setprecision(2)
                          << std::setw(9) << compute_stats(pos_res[i_dir][i_method]).rmse
                          << std::setw(9) << compute_stats(q_tot_res[i_dir][i_method]).rmse;
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    std::cout << std::setw(9) << compute_stats(q_lay_res[i_dir][i_method][i_layer]).rmse;
                std::cout << "\n";
            }
        }
    } else if (run_mode == 2) {
        // 未知入射角二维（仅用 0° 训练，测双 20°）：对比 profile_2d_ols vs profile_2d_nnls
        const auto train_ev = load_events(norm_strip, norm_sim, true, 0);
        const auto val_ev = load_events(inc_strip, inc_sim, false, max_val_events);
        constexpr int kTrBins = 20;
        std::array<std::vector<TMatrixD>, kDirs> tpl3;
        std::array<Whitener, kDirs> dummy_w;
        train_multi_strip_templates(train_ev, 1, kTrBins, tpl3, dummy_w);

        constexpr int kNAng = 25;
        constexpr double kAngMin = -30.0, kAngStep = 2.5;
        constexpr int kNSub = 16;
        const double sub_step = kPitchMm / kNSub;
        const double tr_step = kPitchMm / kTrBins;
        const double u_min = -0.5 * kPitchMm;
        constexpr double kGlNode[3] = {0.1127016654, 0.5, 0.8872983346};
        constexpr double kGlWeight[3] = {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};
        constexpr int kDim7 = 7 * kActive;

        auto add_layer3 = [&](int d, int i_layer, double u_rel, double w, TMatrixD& mat_a7) {
            const int s_sh = static_cast<int>(std::floor((u_rel + 0.5 * kPitchMm) / kPitchMm));
            const double du = u_rel - s_sh * kPitchMm;
            const double pos = (du - u_min) / tr_step - 0.5;
            int b0 = std::clamp(static_cast<int>(std::floor(pos)), 0, kTrBins - 2);
            double f = std::clamp(pos - b0, 0., 1.);
            for (int s_off = -1; s_off <= 1; ++s_off) {
                const int slot = 3 + s_sh + s_off;
                if (slot < 0 || slot >= 7)
                    continue;
                for (int i_sample = 0; i_sample < kActive; ++i_sample)
                    mat_a7(slot * kActive + i_sample, i_layer) += w * ((1. - f) * tpl3[d][b0]((s_off + 1) * kActive + i_sample, i_layer) +
                                                      f * tpl3[d][b0 + 1]((s_off + 1) * kActive + i_sample, i_layer));
            }
        };

        std::array<std::vector<Exact5ColQr>, kDirs> qr2D;
        for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
            qr2D[i_dir].resize(kNAng * kNSub);
            for (int i_angle = 0; i_angle < kNAng; ++i_angle) {
                const double tan_a = std::tan((kAngMin + i_angle * kAngStep) * M_PI / 180.0);
                for (int i_sub = 0; i_sub < kNSub; ++i_sub) {
                    const double u_mid = u_min + (i_sub + 0.5) * sub_step;
                    TMatrixD mat_a7(kDim7, kLayers);
                    mat_a7.Zero();
                    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                        const double dz = kTierUpper[i_layer] - kTierLower[i_layer];
                        for (int i_bin = 0; i_bin < 3; ++i_bin)
                            add_layer3(i_dir, i_layer, u_mid - (kTierLower[i_layer] + kGlNode[i_bin] * dz - kZMidMm) * tan_a, kGlWeight[i_bin], mat_a7);
                    }
                    qr2D[i_dir][i_angle * kNSub + i_sub].build(mat_a7);
                }
            }
        }

        const int n_pos = 3 * kNSub;
        std::array<std::array<std::vector<double>, 2>, kDirs> pos_res, ang_res, q_tot_res;
        std::array<std::array<std::array<std::vector<double>, kLayers>, 2>, kDirs> q_lay_res;

        for (const auto& ev : val_ev) {
            double q_true_tot = 0.;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                q_true_tot += ev.truth_ne[i_layer];
            for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
                if (!ev.valid[i_dir])
                    continue;
                const int ref_strip = static_cast<int>(std::floor(ev.raw_centroid_mm[i_dir] / kPitchMm));
                std::array<TVectorD, 3> y_w;
                std::array<double, 3> y2{};
                for (int i_window = 0; i_window < 3; ++i_window) {
                    extract_window(ev.strip_waves[i_dir], ref_strip + i_window - 1, 3, y_w[i_window]);
                    y2[i_window] = y_w[i_window] * y_w[i_window];
                }
                std::vector<double> g_ols(kNAng * n_pos), g_nnls(kNAng * n_pos);
                int b_ao = 0, b_po = 0, b_an = 0, b_pn = 0;
                double min_o = 1e30, min_n = 1e30;
                TVectorD q_best_o(kLayers), q_best_n(kLayers), z_t(kLayers), q_t(kLayers);
                for (int i_angle = 0; i_angle < kNAng; ++i_angle) {
                    for (int i_window = 0; i_window < 3; ++i_window) {
                        for (int i_sub = 0; i_sub < kNSub; ++i_sub) {
                            const int ip = i_window * kNSub + i_sub;
                            const auto& qr = qr2D[i_dir][i_angle * kNSub + i_sub];
                            const double c_o = qr.solve_unc(y_w[i_window], y2[i_window], z_t, q_t);
                            g_ols[i_angle * n_pos + ip] = c_o;
                            if (c_o < min_o) { min_o = c_o; b_ao = i_angle; b_po = ip; q_best_o = q_t; }

                            const double c_n = qr.solve_nnls(y_w[i_window], y2[i_window], q_t);
                            g_nnls[i_angle * n_pos + ip] = c_n;
                            if (c_n < min_n) { min_n = c_n; b_an = i_angle; b_pn = ip; q_best_n = q_t; }
                        }
                    }
                }
                auto Interp2D = [&](const std::vector<double>& i_bin, int b_a, int b_p, double& p_mm, double& a_deg) {
                    double p_c = b_p + 0.5, a_c = b_a;
                    if (b_p > 0 && b_p < n_pos - 1) {
                        const double den = i_bin[b_a * n_pos + b_p - 1] - 2. * i_bin[b_a * n_pos + b_p] + i_bin[b_a * n_pos + b_p + 1];
                        if (den > kTiny)
                            p_c = b_p + 0.5 + std::clamp(0.5 * (i_bin[b_a * n_pos + b_p - 1] - i_bin[b_a * n_pos + b_p + 1]) / den, -0.5, 0.5);
                    }
                    if (b_a > 0 && b_a < kNAng - 1) {
                        const double den = i_bin[(b_a - 1) * n_pos + b_p] - 2. * i_bin[b_a * n_pos + b_p] + i_bin[(b_a + 1) * n_pos + b_p];
                        if (den > kTiny)
                            a_c = b_a + std::clamp(0.5 * (i_bin[(b_a - 1) * n_pos + b_p] - i_bin[(b_a + 1) * n_pos + b_p]) / den, -0.5, 0.5);
                    }
                    p_mm = (ref_strip - 1.0) * kPitchMm + p_c * sub_step;
                    a_deg = kAngMin + a_c * kAngStep;
                };
                double p_o = 0., a_o = 0., p_n = 0., a_n = 0.;
                Interp2D(g_ols, b_ao, b_po, p_o, a_o);
                Interp2D(g_nnls, b_an, b_pn, p_n, a_n);
                pos_res[i_dir][0].push_back((p_o - ev.truth_pos_mm[i_dir]) * 1000.0);
                pos_res[i_dir][1].push_back((p_n - ev.truth_pos_mm[i_dir]) * 1000.0);
                ang_res[i_dir][0].push_back(a_o - 20.0);
                ang_res[i_dir][1].push_back(a_n - 20.0);
                double qt_o = 0., qt_n = 0.;
                for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                    qt_o += q_best_o(i_layer);
                    qt_n += q_best_n(i_layer);
                    q_lay_res[i_dir][0][i_layer].push_back(q_best_o(i_layer) - ev.truth_ne[i_layer]);
                    q_lay_res[i_dir][1][i_layer].push_back(q_best_n(i_layer) - ev.truth_ne[i_layer]);
                }
                q_tot_res[i_dir][0].push_back(qt_o - q_true_tot);
                q_tot_res[i_dir][1].push_back(qt_n - q_true_tot);
            }
        }
        const char* d_names[2] = {"X", "Y"};
        const char* m_names[2] = {"profile_2d_ols", "profile_2d_nnls"};
        std::cout << "\n===== 未知角度二维（仅 0° 训练，测双 20°）OLS vs NNLS（n=" << val_ev.size() << "）=====\n";
        for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
            std::cout << "--- " << d_names[i_dir] << " 方向 ---\n"
                      << std::left << std::setw(18) << "Method"
                      << std::right << std::setw(9) << "PosRMSE" << std::setw(9) << "AngRMSE" << std::setw(9) << "QTot"
                      << std::setw(9) << "L0" << std::setw(9) << "L1" << std::setw(9) << "L2"
                      << std::setw(9) << "L3" << std::setw(9) << "L4" << "\n";
            for (int i_method = 0; i_method < 2; ++i_method) {
                std::cout << std::left << std::setw(18) << m_names[i_method]
                          << std::right << std::fixed << std::setprecision(2)
                          << std::setw(9) << compute_stats(pos_res[i_dir][i_method]).rmse
                          << std::setw(9) << compute_stats(ang_res[i_dir][i_method]).rmse
                          << std::setw(9) << compute_stats(q_tot_res[i_dir][i_method]).rmse;
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    std::cout << std::setw(9) << compute_stats(q_lay_res[i_dir][i_method][i_layer]).rmse;
                std::cout << "\n";
            }
        }
    }
}
