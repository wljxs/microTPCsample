#include "PhaseHetGlsUtils_AIinit.h"

#include <iostream>
#include <map>
#include <TSystem.h>

// 共用准备入口：复用 track1 直入射已有总波形 prepared.root、逐条 Y 电荷 gls_signed.root、
// 10 档逐层模板与模拟树（仅取 track_mid_y 用于定位诊断）。
// 关键改进：仅用 5,000 训练事例按无真值观测 eta_bin 分 10 档标定各相位档专属残差协方差 V_phase(g)、
// 残差均值 b_phase(g) 与单位总电荷平方物理协方差 V2_phase(g) = PSD((V_phase(g) - 25*I)/<Q_tot^2>_g)。
void garfield_track1_phase_het_prepare_AIinit(
    const char* total_prepared_file = "result/sim/microtpc/charge/track1/data/total/normal/tau50ns/dt25ns/prepared.root",
    const char* strip_charge_file = "result/sim/microtpc/charge/track1/data/strip/normal/tau50ns/dt25ns/gls_signed.root",
    const char* template_file = "result/sim/microtpc/charge/track1/study/position_covariance/data/normal/tau50ns/dt25ns/independent_layer_phase_templates.root",
    const char* sim_event_file = "data/sim/tracks/without_delta/normal/events.root",
    const char* output_file = "result/sim/microtpc/charge/track1/study/phase_het_gls/normal/tau50ns/dt25ns/prepared.root") {
    using namespace Track1PhaseHet;

    // ===== 1. 读取上游文件 =====
    TFile f_tpl(template_file, "READ");
    TFile f_tot(total_prepared_file, "READ");
    TFile f_strip(strip_charge_file, "READ");
    TFile f_sim(sim_event_file, "READ");
    if (f_tpl.IsZombie() || f_tot.IsZombie() || f_strip.IsZombie() || f_sim.IsZombie())
        throw std::runtime_error("无法打开上游总波形、逐条电荷、模板或模拟输入文件");

    const double origin_mm = f_tpl.Get<TParameter<double>>("phase_origin_mm")->GetVal();
    const double pitch_mm = f_tpl.Get<TParameter<double>>("pitch_mm")->GetVal();

    const char* dir_names[kDirs] = {"X", "Y"};
    std::array<TMatrixD, kDirs> mat_fixed_a, mat_global_v;
    std::array<std::array<TMatrixD, kBins>, kDirs> mat_phase_a;
    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        mat_fixed_a[i_dir].ResizeTo(*f_tot.Get<TMatrixD>(Form("A_%s", dir_names[i_dir])));
        mat_fixed_a[i_dir] = *f_tot.Get<TMatrixD>(Form("A_%s", dir_names[i_dir]));
        mat_global_v[i_dir].ResizeTo(*f_tot.Get<TMatrixD>(Form("Vwave_%s", dir_names[i_dir])));
        mat_global_v[i_dir] = *f_tot.Get<TMatrixD>(Form("Vwave_%s", dir_names[i_dir]));
        for (int i_bin = 0; i_bin < kBins; ++i_bin) {
            mat_phase_a[i_dir][i_bin].ResizeTo(*f_tpl.Get<TMatrixD>(Form("A_%s_%d", dir_names[i_dir], i_bin)));
            mat_phase_a[i_dir][i_bin] = *f_tpl.Get<TMatrixD>(Form("A_%s_%d", dir_names[i_dir], i_bin));
        }
    }

    // ===== 2. 读取模拟真值 track_mid_y（仅用于诊断） =====
    auto* sim_tree = f_sim.Get<TTree>("tree");
    int sim_event = 0;
    double sim_mid_y = 0.;
    sim_tree->SetBranchStatus("*", 0);
    sim_tree->SetBranchStatus("event", 1);
    sim_tree->SetBranchStatus("track_mid_y", 1);
    sim_tree->SetBranchAddress("event", &sim_event);
    sim_tree->SetBranchAddress("track_mid_y", &sim_mid_y);
    std::map<int, double> truth_y_by_event;
    for (Long64_t i = 0; i < sim_tree->GetEntries(); ++i) {
        if (sim_tree->GetEntry(i) <= 0)
            throw std::runtime_error("读取模拟树失败");
        truth_y_by_event[sim_event] = sim_mid_y;
    }

    // ===== 3. 从逐条 Y 电荷计算训练/验证事例的观测 Y 重心与无真值 eta 十分位数分档 =====
    auto* strip_tree = f_strip.Get<TTree>("strip_charges");
    int s_event = 0, s_dir = 0, s_strip_id = 0;
    bool is_strip_calibration = false, is_strip_success = false;
    double s_charge[kLayers]{};
    strip_tree->SetBranchAddress("event", &s_event);
    strip_tree->SetBranchAddress("direction", &s_dir);
    strip_tree->SetBranchAddress("strip_id", &s_strip_id);
    strip_tree->SetBranchAddress("calibration", &is_strip_calibration);
    strip_tree->SetBranchAddress("success", &is_strip_success);
    strip_tree->SetBranchAddress("charge_ne", s_charge);

    struct YAccum {
        double sum_pos = 0.;
        double moment = 0.;
        bool has_any_failed = false;
    };
    std::map<int, YAccum> train_y, val_y;
    for (Long64_t i = 0; i < strip_tree->GetEntries(); ++i) {
        if (strip_tree->GetEntry(i) <= 0)
            throw std::runtime_error("读取逐条电荷树失败");
        if (s_dir != 1)
            continue;
        auto& acc = is_strip_calibration ? train_y[s_event] : val_y[s_event];
        if (!is_strip_success) {
            acc.has_any_failed = true;
            continue;
        }
        double tot = 0.;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            tot += s_charge[i_layer];
        if (tot > 0.) {
            acc.sum_pos += tot;
            acc.moment += tot * ((s_strip_id + 0.5) * pitch_mm);
        }
    }

    auto raw_phase = [&](double y_mm) -> double {
        double rel = std::fmod(y_mm - origin_mm, pitch_mm);
        if (rel < 0.)
            rel += pitch_mm;
        return rel;
    };
    std::vector<double> train_raw_phases;
    train_raw_phases.reserve(train_y.size());
    for (const auto& item : train_y) {
        const auto& acc = item.second;
        if (!acc.has_any_failed && acc.sum_pos > 0.)
            train_raw_phases.push_back(raw_phase(acc.moment / acc.sum_pos));
    }
    std::sort(train_raw_phases.begin(), train_raw_phases.end());
    std::array<double, kBins - 1> eta_edges{};
    for (int i_bin = 1; i_bin < kBins; ++i_bin)
        eta_edges[i_bin - 1] = train_raw_phases[(train_raw_phases.size() * i_bin) / kBins];
    auto find_eta_bin = [&](double phi) -> int {
        int i_bin = 0;
        while (i_bin < kBins - 1 && phi >= eta_edges[i_bin])
            ++i_bin;
        return i_bin;
    };
    auto phase_bin_from_truth = [&](double y_mm) -> int {
        int i_bin = static_cast<int>(std::floor(raw_phase(y_mm) / (pitch_mm / kBins)));
        return std::clamp(i_bin, 0, kBins - 1);
    };

    // ===== 4. 遍历总波形观测树：训练集标定分相位协方差 V_phase(g) / V2_phase(g)，验证集保存 =====
    auto* obs_tree = f_tot.Get<TTree>("observations");
    int obs_event = 0;
    bool is_obs_calibration = false;
    double obs_truth_ne[kLayers]{};
    std::vector<double>* obs_x = nullptr;
    std::vector<double>* obs_y = nullptr;
    obs_tree->SetBranchAddress("event", &obs_event);
    obs_tree->SetBranchAddress("calibration", &is_obs_calibration);
    obs_tree->SetBranchAddress("truth_ne", obs_truth_ne);
    obs_tree->SetBranchAddress("observed_X", &obs_x);
    obs_tree->SetBranchAddress("observed_Y", &obs_y);

    std::array<std::array<std::vector<TVectorD>, kBins>, kDirs> train_res;
    std::array<std::array<double, kBins>, kDirs> train_sum_qtot2{};
    std::vector<TrackEvent> val_events;

    for (Long64_t i = 0; i < obs_tree->GetEntries(); ++i) {
        if (obs_tree->GetEntry(i) <= 0)
            throw std::runtime_error("读取总波形观测树失败");
        if (is_obs_calibration) {
            const auto it = train_y.find(obs_event);
            if (it == train_y.end() || it->second.has_any_failed || !(it->second.sum_pos > 0.))
                continue;
            const int i_bin = find_eta_bin(raw_phase(it->second.moment / it->second.sum_pos));
            TVectorD q_true(kLayers);
            double q_tot = 0.;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                q_true(i_layer) = obs_truth_ne[i_layer];
                q_tot += obs_truth_ne[i_layer];
            }
            for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
                const auto& vec = (i_dir == 0) ? *obs_x : *obs_y;
                TVectorD y(kSamples);
                for (int i_sample = 0; i_sample < kSamples; ++i_sample)
                    y(i_sample) = vec[i_sample];
                TVectorD vec_res = y - mat_phase_a[i_dir][i_bin] * q_true;
                train_res[i_dir][i_bin].push_back(std::move(vec_res));
                train_sum_qtot2[i_dir][i_bin] += q_tot * q_tot;
            }
        } else {
            TrackEvent ev;
            ev.event = obs_event;
            ev.truth_y = truth_y_by_event.at(obs_event);
            ev.truth_bin = phase_bin_from_truth(ev.truth_y);
            const auto it = val_y.find(obs_event);
            if (it != val_y.end() && !it->second.has_any_failed && it->second.sum_pos > 0.) {
                ev.reco_y = it->second.moment / it->second.sum_pos;
                ev.eta_bin = find_eta_bin(raw_phase(ev.reco_y));
                ev.reco_status = 0;
            } else {
                ev.reco_status = 1;
            }
            for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                ev.truth_ne[i_layer] = obs_truth_ne[i_layer];
            for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
                ev.observed[0](i_sample) = (*obs_x)[i_sample];
                ev.observed[1](i_sample) = (*obs_y)[i_sample];
            }
            val_events.push_back(std::move(ev));
        }
    }

    // ===== 5. 计算并写出各相位档协方差与验证树 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie())
        throw std::runtime_error(std::string("无法创建输出文件：") + output_file);
    auto* data = output.mkdir("data");
    data->cd();
    TNamed solve_status("solve_status", "failed");
    solve_status.Write();
    TNamed("total_prepared_file", total_prepared_file).Write();
    TNamed("strip_charge_file", strip_charge_file).Write();
    TNamed("template_file", template_file).Write();
    TParameter<double>("phase_origin_mm", origin_mm).Write();
    TParameter<double>("pitch_mm", pitch_mm).Write();

    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        mat_fixed_a[i_dir].Write(Form("A_fixed_%s", dir_names[i_dir]));
        mat_global_v[i_dir].Write(Form("Vwave_global_%s", dir_names[i_dir]));
        for (int i_bin = 0; i_bin < kBins; ++i_bin) {
            mat_phase_a[i_dir][i_bin].Write(Form("A_%s_%d", dir_names[i_dir], i_bin));
            const auto& rs0 = train_res[i_dir][i_bin];
            std::vector<TVectorD> rs = rs0;
            double sum_q2 = train_sum_qtot2[i_dir][i_bin];
            // 若因单条零邻条打平（phi 集中在条中心）导致某档训练样本不足 50，合并相邻对称档样本以保证 28x28 协方差满秩稳健
            if (rs.size() < 50) {
                const int g_next = (i_bin + 1) % kBins;
                const int g_prev = (i_bin + kBins - 1) % kBins;
                for (const auto& i_row : train_res[i_dir][g_next])
                    rs.push_back(i_row);
                sum_q2 += train_sum_qtot2[i_dir][g_next];
                if (rs.size() < 50) {
                    for (const auto& i_row : train_res[i_dir][g_prev])
                        rs.push_back(i_row);
                    sum_q2 += train_sum_qtot2[i_dir][g_prev];
                }
            }
            const int n = static_cast<int>(rs.size());
            if (n < 30)
                throw std::runtime_error(Form("相位档 %d 训练事例数不足 30 (n=%d)", i_bin, n));
            TVectorD mean_r(kSamples);
            mean_r.Zero();
            for (const auto& i_row : rs)
                mean_r += i_row;
            mean_r *= 1. / static_cast<double>(n);

            TMatrixD mat_vp(kSamples, kSamples);
            mat_vp.Zero();
            for (const auto& i_row : rs) {
                TVectorD c = i_row - mean_r;
                mat_vp.Rank1Update(c, 1.);
            }
            mat_vp *= 1. / static_cast<double>(n - 1);

            // V2_phase(g) = PSD( (V_phase(g) - kAdcVar * I) / <Q_tot^2>_g )
            const double mean_qtot2 = sum_q2 / static_cast<double>(n);
            TMatrixD mat_v2_raw(mat_vp);
            for (int i = 0; i < kSamples; ++i)
                mat_v2_raw(i, i) -= kAdcVar;
            mat_v2_raw *= 1. / std::max(mean_qtot2, 1.0);
            TMatrixDSym sym = SimAnalysis::Symmetric(mat_v2_raw);
            TMatrixDSymEigen eig(sym);
            const TVectorD vals = eig.GetEigenValues();
            const TMatrixD vecs = eig.GetEigenVectors();
            TMatrixD mat_v2_psd(kSamples, kSamples);
            mat_v2_psd.Zero();
            for (int i_row = 0; i_row < kSamples; ++i_row) {
                if (vals(i_row) > 0.) {
                    TVectorD v(TMatrixDColumn_const(vecs, i_row));
                    mat_v2_psd.Rank1Update(v, vals(i_row));
                }
            }

            mean_r.Write(Form("b_phase_%s_%d", dir_names[i_dir], i_bin));
            mat_vp.Write(Form("V_phase_%s_%d", dir_names[i_dir], i_bin));
            mat_v2_psd.Write(Form("V2_phase_%s_%d", dir_names[i_dir], i_bin));
        }
    }

    int out_ev = 0, out_t_bin = -1, out_e_bin = -1, out_st = 0;
    double out_ty = 0., out_ry = 0., out_t_ne[kLayers]{}, out_ox[kSamples]{}, out_oy[kSamples]{};
    TTree out_tree("events", "track1 直入射验证事例与观测 eta 相位档");
    out_tree.Branch("event", &out_ev);
    out_tree.Branch("truth_y_mm", &out_ty);
    out_tree.Branch("truth_bin", &out_t_bin);
    out_tree.Branch("reco_y_mm", &out_ry);
    out_tree.Branch("eta_bin", &out_e_bin);
    out_tree.Branch("reco_status", &out_st);
    out_tree.Branch("truth_ne", out_t_ne, "truth_ne[5]/D");
    out_tree.Branch("observed_X", out_ox, "observed_X[28]/D");
    out_tree.Branch("observed_Y", out_oy, "observed_Y[28]/D");

    for (const auto& ev : val_events) {
        out_ev = ev.event;
        out_ty = ev.truth_y;
        out_t_bin = ev.truth_bin;
        out_ry = ev.reco_y;
        out_e_bin = ev.eta_bin;
        out_st = ev.reco_status;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            out_t_ne[i_layer] = ev.truth_ne[i_layer];
        for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
            out_ox[i_sample] = ev.observed[0](i_sample);
            out_oy[i_sample] = ev.observed[1](i_sample);
        }
        out_tree.Fill();
    }
    data->cd();
    out_tree.Write();
    solve_status.SetTitle("success");
    solve_status.Write("", TObject::kOverwrite);
    output.Close();

    std::cout << "[phase_het_prepare] val=" << val_events.size()
              << " train_bin0_X=" << train_res[0][0].size() << " train_bin5_X=" << train_res[0][5].size() << "\n";
}
