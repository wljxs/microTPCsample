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
constexpr int kActive = 27;                  // 25..675 ns
constexpr int kHalfWin = 3;                  // 7 strips: [-3..+3]
constexpr int kStripsWin = 2 * kHalfWin + 1; // 7
constexpr int kDim7 = kStripsWin * kActive;  // 189
constexpr int kDim3 = 3 * kActive;           // 81
constexpr int kLayers = 5;
constexpr double kPitchMm = 0.4;
constexpr double kZMidMm = 2.5;
constexpr double kTiny = 1e-12;

// 5 层精确 z 边界（与 simulation_metadata 一致，单位 mm）
constexpr double kTierLower[kLayers] = {0.1, 1.0451819, 2.0903639, 3.1355458, 4.1807278};
constexpr double kTierUpper[kLayers] = {1.0451819, 2.0903639, 3.1355458, 4.1807278, 5.0};

struct StripTrackEvent {
    int event = 0;
    bool is_train = false;
    std::array<double, kDirs> truth_pos_mm{};
    std::array<double, kLayers> truth_ne{};
    std::array<std::map<int, std::array<double, kActive>>, kDirs> strip_waves;
    std::array<double, kDirs> raw_centroid_mm{};
    std::array<int, kDirs> valid{};
};

void extract_window(const std::map<int, std::array<double, kActive>>& sw, int center_strip_id, int half_win, TVectorD& out) {
    const int n_s = 2 * half_win + 1;
    if (out.GetNrows() != n_s * kActive)
        out.ResizeTo(n_s * kActive);
    out.Zero();
    for (int offset = -half_win; offset <= half_win; ++offset) {
        const auto it = sw.find(center_strip_id + offset);
        if (it == sw.end())
            continue;
        const int base = (offset + half_win) * kActive;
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
    Stats s;
    s.n = static_cast<Long64_t>(v.size());
    if (s.n == 0)
        return s;
    double sum = 0., sum2 = 0.;
    for (double x : v) {
        sum += x;
        sum2 += x * x;
    }
    s.bias = sum / s.n;
    s.rmse = std::sqrt(sum2 / s.n);
    if (s.n > 1) {
        double var = 0.;
        for (double x : v)
            var += (x - s.bias) * (x - s.bias);
        s.sd = std::sqrt(var / (s.n - 1));
    }
    return s;
}

std::vector<StripTrackEvent> load_events(const char* strip_prepared_file, const char* sim_event_file,
                                        bool use_train, Long64_t max_events) {
    TFile f_sim(sim_event_file, "READ");
    auto* sim_tree = f_sim.Get<TTree>("tree");
    if (f_sim.IsZombie() || !sim_tree)
        throw std::runtime_error(std::string("无法打开模拟树：") + sim_event_file);
    int s_ev = 0;
    double mid_x = 0., mid_y = 0.;
    sim_tree->SetBranchStatus("*", 0);
    for (const char* i_bin : {"event", "track_mid_x", "track_mid_y"})
        sim_tree->SetBranchStatus(i_bin, 1);
    sim_tree->SetBranchAddress("event", &s_ev);
    sim_tree->SetBranchAddress("track_mid_x", &mid_x);
    sim_tree->SetBranchAddress("track_mid_y", &mid_y);
    std::map<int, std::array<double, kDirs>> truth_pos;
    for (Long64_t i = 0; i < sim_tree->GetEntries(); ++i) {
        if (sim_tree->GetEntry(i) <= 0)
            throw std::runtime_error("读取模拟树失败");
        truth_pos[s_ev] = {mid_x, mid_y};
    }
    f_sim.Close();

    TFile f_strip(strip_prepared_file, "READ");
    auto* obs_tree = f_strip.Get<TTree>("observations");
    if (f_strip.IsZombie() || !obs_tree)
        throw std::runtime_error(std::string("无法打开逐条准备文件：") + strip_prepared_file);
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

    std::vector<StripTrackEvent> out;
    out.reserve(max_events > 0 ? max_events : 5000);
    for (Long64_t i = 0; i < obs_tree->GetEntries(); ++i) {
        if (obs_tree->GetEntry(i) <= 0)
            throw std::runtime_error("读取逐条观测树失败");
        if (is_cal != use_train)
            continue;
        if (max_events > 0 && static_cast<Long64_t>(out.size()) >= max_events)
            break;
        StripTrackEvent ev;
        ev.event = event;
        ev.is_train = is_cal;
        ev.truth_pos_mm = truth_pos.at(event);
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            ev.truth_ne[i_layer] = truth_ne[i_layer];
        std::array<double, kDirs> pos_sum{}, pos_mom{};
        for (std::size_t s = 0; s < types->size(); ++s) {
            const int i_dir = (*types)[s];
            const int sid = (*strip_ids)[s];
            std::array<double, kActive> arr{};
            double sum = 0.;
            for (int i_sample = 1; i_sample < kSamples; ++i_sample) {
                const double v = (*observed)[s * kSamples + i_sample];
                arr[i_sample - 1] = v;
                sum += v;
            }
            ev.strip_waves[i_dir][sid] = arr;
            if (sum > 0.) {
                pos_sum[i_dir] += sum;
                pos_mom[i_dir] += sum * ((sid + 0.5) * kPitchMm);
            }
        }
        for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
            if (pos_sum[i_dir] > kTiny) {
                ev.valid[i_dir] = 1;
                ev.raw_centroid_mm[i_dir] = pos_mom[i_dir] / pos_sum[i_dir];
            }
        }
        out.push_back(std::move(ev));
    }
    f_strip.Close();
    return out;
}

} // namespace

// 未知入射角二维 Profile GLS：
// 1. 仅用直入射（0°）训练事例学习单层 3 条 81x5 模板 a_l(du) 及单条 27x27 时间协方差（全程不看任何斜入射训练数据！）；
// 2. 对任意候选 (u_mid, alpha)，按五层实际 z 区间 3 点 Gauss-Legendre 积分合成 7 条 189x5 响应矩阵（自动混合 X_center/X_between）；
// 3. 在验证事例上同时二维搜索 (u_mid, alpha in [-30°, +30°])，一步同时输出 microTPC 位置 u_mid、入射角 alpha 与五层总电荷。
void garfield_track1_unknown_angle_2d_profile_AIinit(
    const char* normal_train_strip_file = "result/sim/microtpc/charge/track1/data/strip/normal/tau50ns/dt25ns/prepared.root",
    const char* normal_train_sim_file = "data/sim/tracks/without_delta/normal/events.root",
    const char* test_strip_file = "result/sim/microtpc/charge/track1/data/strip/inclined_x20_y20/tau50ns/dt25ns/prepared.root",
    const char* test_sim_file = "data/sim/tracks/without_delta/inclined_x20_y20/events.root",
    double true_angle_deg = 20.0,
    const char* output_file = "result/sim/microtpc/charge/track1/study/phase_het_gls/unknown_angle_2d/inclined_x20_y20.root",
    Long64_t max_val_events = 0) {
    // ===== 1. 仅读取 0° 直入射训练事例，标定 20 档单层 3 条 81x5 模板与单条 27x27 时间协方差 =====
    const auto train_ev = load_events(normal_train_strip_file, normal_train_sim_file, true, 0);
    const auto val_ev = load_events(test_strip_file, test_sim_file, false, max_val_events);

    constexpr int kTrainBins = 20;
    const double u_min = -0.5 * kPitchMm;
    const double u_max = 0.5 * kPitchMm;
    const double tr_step = (u_max - u_min) / kTrainBins;

    std::array<std::vector<TMatrixD>, kDirs> tpl3; // 20 x (81 x 5)
    std::array<TMatrixD, kDirs> mat_w27;               // 27 x 27 单条白化矩阵

    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        std::vector<std::vector<std::pair<const StripTrackEvent*, int>>> bin_tr(kTrainBins);
        for (const auto& ev : train_ev) {
            if (!ev.valid[i_dir])
                continue;
            const int s_truth = static_cast<int>(std::floor(ev.truth_pos_mm[i_dir] / kPitchMm));
            const double du = ev.truth_pos_mm[i_dir] - (s_truth + 0.5) * kPitchMm;
            const int i_bin = std::clamp(static_cast<int>(std::floor((du - u_min) / tr_step)), 0, kTrainBins - 1);
            bin_tr[i_bin].push_back({&ev, s_truth});
        }

        tpl3[i_dir].assign(kTrainBins, TMatrixD(kDim3, kLayers));
        TMatrixD mat_v27(kActive, kActive);
        mat_v27.Zero();
        Long64_t n_strip_res = 0;
        TVectorD y_buf(kDim3);

        for (int i_bin = 0; i_bin < kTrainBins; ++i_bin) {
            const auto& sub = bin_tr[i_bin];
            TMatrixDSym mat_q_qt(kLayers);
            mat_q_qt.Zero();
            TMatrixD mat_y_qt(kDim3, kLayers);
            mat_y_qt.Zero();
            for (const auto& item : sub) {
                const auto* ev = item.first;
                const int s_truth = item.second;
                extract_window(ev->strip_waves[i_dir], s_truth, 1, y_buf);
                for (int i_layer1 = 0; i_layer1 < kLayers; ++i_layer1) {
                    for (int i_layer2 = i_layer1; i_layer2 < kLayers; ++i_layer2)
                        mat_q_qt(i_layer1, i_layer2) += ev->truth_ne[i_layer1] * ev->truth_ne[i_layer2];
                    for (int i_row = 0; i_row < kDim3; ++i_row)
                        mat_y_qt(i_row, i_layer1) += y_buf(i_row) * ev->truth_ne[i_layer1];
                }
            }
            for (int i_layer1 = 0; i_layer1 < kLayers; ++i_layer1)
                for (int i_layer2 = 0; i_layer2 < i_layer1; ++i_layer2)
                    mat_q_qt(i_layer1, i_layer2) = mat_q_qt(i_layer2, i_layer1);
            TDecompChol chol_q(mat_q_qt);
            if (!chol_q.Decompose())
                throw std::runtime_error("0° 模板回归失败");
            TMatrixD mat_a(kDim3, kLayers);
            for (int i_row = 0; i_row < kDim3; ++i_row) {
                TVectorD rhs(kLayers);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    rhs(i_layer) = mat_y_qt(i_row, i_layer);
                chol_q.Solve(rhs);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    mat_a(i_row, i_layer) = rhs(i_layer);
            }
            tpl3[i_dir][i_bin] = mat_a;

            // 累加 3 条各自的 27x27 残差协方差（构造平移不变、与角度无关的单条白化算子）
            for (const auto& item : sub) {
                const auto* ev = item.first;
                const int s_truth = item.second;
                extract_window(ev->strip_waves[i_dir], s_truth, 1, y_buf);
                TVectorD q(kLayers);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    q(i_layer) = ev->truth_ne[i_layer];
                TVectorD vec_res = y_buf - mat_a * q;
                for (int i_window = 0; i_window < 3; ++i_window) {
                    TVectorD rs(kActive);
                    for (int i_sample = 0; i_sample < kActive; ++i_sample)
                        rs(i_sample) = vec_res(i_window * kActive + i_sample);
                    mat_v27.Rank1Update(rs, 1.);
                    ++n_strip_res;
                }
            }
        }
        mat_v27 *= 1. / static_cast<double>(n_strip_res - 1);
        // 0° 残差含显著 Y 相位幅度起伏，向 ADC 白噪声 (25*I) 做 50% 收缩，避免跨角度过度压低主脉冲权重
        for (int i = 0; i < kActive; ++i)
            for (int i_col = 0; i_col < kActive; ++i_col)
                mat_v27(i, i_col) = 0.5 * mat_v27(i, i_col) + (i == i_col ? 0.5 * 25.0 : 0.0);
        TMatrixDSym sym = SimAnalysis::Symmetric(mat_v27);
        TMatrixDSymEigen eig(sym);
        const TVectorD vals = eig.GetEigenValues();
        const TMatrixD vecs = eig.GetEigenVectors();
        mat_w27[i_dir].ResizeTo(kActive, kActive);
        mat_w27[i_dir].Zero();
        double max_v = 0.;
        for (int i = 0; i < kActive; ++i)
            max_v = std::max(max_v, vals(i));
        for (int i_row = 0; i_row < kActive; ++i_row) {
            const double inv_sqrt = (vals(i_row) > 1e-10 * max_v) ? (1.0 / std::sqrt(vals(i_row))) : 0.;
            for (int i_col = 0; i_col < kActive; ++i_col)
                mat_w27[i_dir](i_row, i_col) = vecs(i_col, i_row) * inv_sqrt;
        }
    }

    // 辅助函数：把 7 条向量按块对角 W27 白化
    auto whiten7 = [&](int i_dir, const TVectorD& y7, TVectorD& wy7) {
        wy7.ResizeTo(kDim7);
        TVectorD ys(kActive), wys(kActive);
        for (int i_window = 0; i_window < kStripsWin; ++i_window) {
            for (int i_sample = 0; i_sample < kActive; ++i_sample)
                ys(i_sample) = y7(i_window * kActive + i_sample);
            wys = mat_w27[i_dir] * ys;
            for (int i_sample = 0; i_sample < kActive; ++i_sample)
                wy7(i_window * kActive + i_sample) = wys(i_sample);
        }
    };

    // 辅助函数：在 0° 模板表上按连续偏移 du ∈ [-0.2, 0.2] 线性插值取第 l 层 3 条响应，叠加到 7 条窗口
    auto add_layer3_strip = [&](int i_dir, int i_layer, double u_rel_mm, double weight, TMatrixD& mat_a7) {
        // uRelMm 是相对参考条中心 (s_ref + 0.5)*0.4 的坐标，s_ref 对应窗口槽位 kHalfWin
        const int strip_shift = static_cast<int>(std::floor((u_rel_mm + 0.5 * kPitchMm) / kPitchMm));
        const double du = u_rel_mm - strip_shift * kPitchMm; // in [-0.2, +0.2]
        const double pos = (du - u_min) / tr_step - 0.5;
        int b0 = static_cast<int>(std::floor(pos));
        double frac = pos - b0;
        if (b0 < 0) {
            b0 = 0;
            frac = 0.;
        }
        if (b0 >= kTrainBins - 1) {
            b0 = kTrainBins - 2;
            frac = 1.;
        }
        const int b1 = b0 + 1;
        for (int s_off = -1; s_off <= 1; ++s_off) {
            const int slot = kHalfWin + strip_shift + s_off;
            if (slot < 0 || slot >= kStripsWin)
                continue;
            const int dst_base = slot * kActive;
            const int src_base = (s_off + 1) * kActive;
            for (int i_sample = 0; i_sample < kActive; ++i_sample) {
                const double val = (1. - frac) * tpl3[i_dir][b0](src_base + i_sample, i_layer) + frac * tpl3[i_dir][b1](src_base + i_sample, i_layer);
                mat_a7(dst_base + i_sample, i_layer) += weight * val;
            }
        }
    };

    // ===== 2. 预计算二维角度无关模板库（25 个角度 [-30°, +30°] × 16 个亚条距档） =====
    constexpr int kNAng = 25;
    constexpr double kAngMin = -30.0;
    constexpr double kAngStep = 2.5; // deg
    constexpr int kNSub = 16;
    const double sub_step = kPitchMm / kNSub;

    // 3 点 Gauss-Legendre 节点与权重（在 [0, 1] 上）
    constexpr double kGlNode[3] = {0.1127016654, 0.5, 0.8872983346};
    constexpr double kGlWeight[3] = {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};

    std::array<std::vector<Fast5ColProj>, kDirs> ols2D, gls2D;
    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        ols2D[i_dir].resize(kNAng * kNSub);
        gls2D[i_dir].resize(kNAng * kNSub);
        for (int i_angle = 0; i_angle < kNAng; ++i_angle) {
            const double ang_deg = kAngMin + i_angle * kAngStep;
            const double tan_a = std::tan(ang_deg * M_PI / 180.0);
            for (int i_sub = 0; i_sub < kNSub; ++i_sub) {
                const double u_mid_rel = u_min + (i_sub + 0.5) * sub_step;
                TMatrixD mat_a7(kDim7, kLayers);
                mat_a7.Zero();
                for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                    const double dz = kTierUpper[i_layer] - kTierLower[i_layer];
                    for (int i_bin = 0; i_bin < 3; ++i_bin) {
                        const double z = kTierLower[i_layer] + kGlNode[i_bin] * dz;
                        const double u_rel = u_mid_rel - (z - kZMidMm) * tan_a;
                        add_layer3_strip(i_dir, i_layer, u_rel, kGlWeight[i_bin], mat_a7);
                    }
                }
                const int idx = i_angle * kNSub + i_sub;
                ols2D[i_dir][idx].build(mat_a7);

                TMatrixD w_a7(kDim7, kLayers);
                TVectorD col(kDim7), wcol(kDim7);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                    col = TVectorD(TMatrixDColumn_const(mat_a7, i_layer));
                    whiten7(i_dir, col, wcol);
                    TMatrixDColumn(w_a7, i_layer) = wcol;
                }
                gls2D[i_dir][idx].build(w_a7);
            }
        }
    }

    // ===== 3. 独立验证：未知角度二维搜索 (u_mid ∈ ±0.6 mm, alpha ∈ [-30°, +30°]) =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie())
        throw std::runtime_error(std::string("无法创建输出文件：") + output_file);
    auto* data_dir = output.mkdir("data");
    data_dir->cd();
    TNamed("solve_status", "failed").Write();

    int out_ev = 0, out_dir = 0;
    double out_truth_pos = 0., out_pos_ols = 0., out_pos_gls = 0.;
    double out_ang_ols = 0., out_ang_gls = 0.;
    double out_q_truth = 0., out_q_ols = 0., out_q_gls = 0.;
    TTree out_tree("events", "未知角度二维 Profile OLS/GLS 位置、角度与总电荷重建");
    out_tree.Branch("event", &out_ev);
    out_tree.Branch("direction", &out_dir);
    out_tree.Branch("truth_pos_mm", &out_truth_pos);
    out_tree.Branch("pos_2d_ols_mm", &out_pos_ols);
    out_tree.Branch("pos_2d_gls_mm", &out_pos_gls);
    out_tree.Branch("ang_2d_ols_deg", &out_ang_ols);
    out_tree.Branch("ang_2d_gls_deg", &out_ang_gls);
    out_tree.Branch("truth_q_tot", &out_q_truth);
    out_tree.Branch("q_2d_ols", &out_q_ols);
    out_tree.Branch("q_2d_gls", &out_q_gls);

    const int n_pos_pts = 3 * kNSub; // 48
    std::array<std::vector<double>, kDirs> pos_res_ols, pos_res_gls, ang_res_ols, ang_res_gls, q_res_ols, q_res_gls;

    auto search_2d = [&](const std::vector<Fast5ColProj>& lib,
                        const std::array<TVectorD, 3>& wins,
                        const std::array<double, 3>& win2s,
                        int ref_strip,
                        double& pos_mm, double& ang_deg, double& q_tot) {
        std::vector<double> grid(kNAng * n_pos_pts, 0.);
        int best_a = 0, best_p = 0;
        double best_c = std::numeric_limits<double>::infinity();
        for (int i_angle = 0; i_angle < kNAng; ++i_angle) {
            for (int i_window = 0; i_window < 3; ++i_window) {
                for (int i_sub = 0; i_sub < kNSub; ++i_sub) {
                    const int ip = i_window * kNSub + i_sub;
                    const double c = lib[i_angle * kNSub + i_sub].min_chi2(wins[i_window], win2s[i_window]);
                    grid[i_angle * n_pos_pts + ip] = c;
                    if (c < best_c) {
                        best_c = c;
                        best_a = i_angle;
                        best_p = ip;
                    }
                }
            }
        }
        // 二维独立抛物线亚格插值
        double p_cont = best_p + 0.5;
        if (best_p > 0 && best_p < n_pos_pts - 1) {
            const double cm = grid[best_a * n_pos_pts + best_p - 1];
            const double c0 = grid[best_a * n_pos_pts + best_p];
            const double cp = grid[best_a * n_pos_pts + best_p + 1];
            const double den = cm - 2. * c0 + cp;
            if (den > kTiny)
                p_cont = best_p + 0.5 + std::clamp(0.5 * (cm - cp) / den, -0.5, 0.5);
        }
        double a_cont = static_cast<double>(best_a);
        if (best_a > 0 && best_a < kNAng - 1) {
            const double cm = grid[(best_a - 1) * n_pos_pts + best_p];
            const double c0 = grid[best_a * n_pos_pts + best_p];
            const double cp = grid[(best_a + 1) * n_pos_pts + best_p];
            const double den = cm - 2. * c0 + cp;
            if (den > kTiny)
                a_cont = best_a + std::clamp(0.5 * (cm - cp) / den, -0.5, 0.5);
        }
        pos_mm = (ref_strip - 1.0) * kPitchMm + p_cont * sub_step;
        ang_deg = kAngMin + a_cont * kAngStep;

        const TVectorD q_vec = lib[best_a * kNSub + (best_p % kNSub)].solve_q(wins[best_p / kNSub]);
        q_tot = 0.;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            q_tot += q_vec(i_layer);
    };

    for (const auto& ev : val_ev) {
        double q_true = 0.;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            q_true += ev.truth_ne[i_layer];
        for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
            if (!ev.valid[i_dir])
                continue;
            const int ref_strip = static_cast<int>(std::floor(ev.raw_centroid_mm[i_dir] / kPitchMm));
            std::array<TVectorD, 3> y_win, wy_win;
            std::array<double, 3> y_win2{}, wy_win2{};
            for (int i_window = 0; i_window < 3; ++i_window) {
                extract_window(ev.strip_waves[i_dir], ref_strip + (i_window - 1), kHalfWin, y_win[i_window]);
                y_win2[i_window] = y_win[i_window] * y_win[i_window];
                whiten7(i_dir, y_win[i_window], wy_win[i_window]);
                wy_win2[i_window] = wy_win[i_window] * wy_win[i_window];
            }
            double p_ols = 0., a_ols = 0., q_ols = 0.;
            double p_gls = 0., a_gls = 0., q_gls = 0.;
            search_2d(ols2D[i_dir], y_win, y_win2, ref_strip, p_ols, a_ols, q_ols);
            search_2d(gls2D[i_dir], wy_win, wy_win2, ref_strip, p_gls, a_gls, q_gls);

            out_ev = ev.event;
            out_dir = i_dir;
            out_truth_pos = ev.truth_pos_mm[i_dir];
            out_pos_ols = p_ols;
            out_pos_gls = p_gls;
            out_ang_ols = a_ols;
            out_ang_gls = a_gls;
            out_q_truth = q_true;
            out_q_ols = q_ols;
            out_q_gls = q_gls;
            out_tree.Fill();

            pos_res_ols[i_dir].push_back((p_ols - out_truth_pos) * 1000.0);
            pos_res_gls[i_dir].push_back((p_gls - out_truth_pos) * 1000.0);
            ang_res_ols[i_dir].push_back(a_ols - true_angle_deg);
            ang_res_gls[i_dir].push_back(a_gls - true_angle_deg);
            q_res_ols[i_dir].push_back(q_ols - q_true);
            q_res_gls[i_dir].push_back(q_gls - q_true);
        }
    }

    const char* d_names[kDirs] = {"X", "Y"};
    std::cout << "\n===== 未知角度二维 Profile OLS / GLS（仅用 0° 训练，真值角度 = " << true_angle_deg << "°）=====\n";
    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        const auto po = compute_stats(pos_res_ols[i_dir]), pg = compute_stats(pos_res_gls[i_dir]);
        const auto ao = compute_stats(ang_res_ols[i_dir]), ag = compute_stats(ang_res_gls[i_dir]);
        const auto qo = compute_stats(q_res_ols[i_dir]), qg = compute_stats(q_res_gls[i_dir]);
        std::cout << d_names[i_dir] << " (n=" << po.n << "):\n"
                  << "  profile_2d_ols: PosRMSE=" << std::fixed << std::setprecision(2) << po.rmse
                  << "um (bias=" << po.bias << ") | AngRMSE=" << ao.rmse << "deg (bias=" << ao.bias
                  << ") | QTotRMSE=" << qo.rmse << "e\n"
                  << "  profile_2d_gls: PosRMSE=" << pg.rmse << "um (bias=" << pg.bias
                  << ") | AngRMSE=" << ag.rmse << "deg (bias=" << ag.bias
                  << ") | QTotRMSE=" << qg.rmse << "e\n";
    }

    data_dir->cd();
    out_tree.Write();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
    output.Close();
}
