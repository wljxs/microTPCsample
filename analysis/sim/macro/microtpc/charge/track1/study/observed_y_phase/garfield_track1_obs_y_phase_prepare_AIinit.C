#include "ObservedYPhaseUtils_AIinit.h"

#include <iostream>
#include <map>
#include <TSystem.h>

// 共用准备入口：复用 track1 已保存的总波形 prepared.root、逐条 Y 电荷结果（如 gls_signed.root）、
// 10 档逐层相位模板与模拟树（仅取 track_mid_y 用于 Oracle 对照），
// 对每个验证事例用逐条 Y 总电荷负值截零算观测 Y 重心及相位档号，输出供各独立方法复用的 prepared.root。
void garfield_track1_obs_y_phase_prepare_AIinit(const char* total_prepared_file,
                                                const char* strip_charge_file,
                                                const char* template_file,
                                                const char* sim_event_file,
                                                const char* output_file) {
    using namespace Track1ObsYPhase;
    const double nan = std::numeric_limits<double>::quiet_NaN();

    // ===== 1. 读取 10 档逐层模板与总波形准备矩阵 =====
    TFile f_tpl(template_file, "READ");
    TFile f_tot(total_prepared_file, "READ");
    TFile f_strip(strip_charge_file, "READ");
    TFile f_sim(sim_event_file, "READ");
    if (f_tpl.IsZombie() || f_tot.IsZombie() || f_strip.IsZombie() || f_sim.IsZombie())
        throw std::runtime_error("无法打开总波形准备、逐条电荷、模板或模拟输入文件");

    const double origin_mm = f_tpl.Get<TParameter<double>>("phase_origin_mm")->GetVal();
    const double pitch_mm = f_tpl.Get<TParameter<double>>("pitch_mm")->GetVal();

    // ===== 2. 读取模拟真值 track_mid_y（仅用于 Oracle 上界和定位诊断） =====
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

    // ===== 3. 从逐条电荷结果计算每事例观测 Y 重心（负值截零） =====
    auto* strip_tree = f_strip.Get<TTree>("strip_charges");
    int s_event = 0;
    int s_dir = 0;
    int s_strip_id = 0;
    bool is_strip_calibration = false;
    bool is_strip_success = false;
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
    std::map<int, YAccum> train_y_accum;
    std::map<int, YAccum> val_y_accum;
    for (Long64_t i = 0; i < strip_tree->GetEntries(); ++i) {
        if (strip_tree->GetEntry(i) <= 0)
            throw std::runtime_error("读取逐条电荷树失败");
        if (s_dir != 1) // 只取 Y 方向条
            continue;
        auto& acc = is_strip_calibration ? train_y_accum[s_event] : val_y_accum[s_event];
        if (!is_strip_success) {
            acc.has_any_failed = true;
            continue;
        }
        double strip_total = 0.;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            strip_total += s_charge[i_layer];
        if (strip_total > 0.) {
            const double y_center = (s_strip_id + 0.5) * pitch_mm;
            acc.sum_pos += strip_total;
            acc.moment += strip_total * y_center;
        }
    }

    // 用训练事例的观测 Y 重心相位建立经验累积分布（无真值 eta 拉直 S 曲线）。
    auto raw_phase = [&](double y_mm) -> double {
        double rel = std::fmod(y_mm - origin_mm, pitch_mm);
        if (rel < 0.)
            rel += pitch_mm;
        return rel;
    };
    std::vector<double> train_raw_phases;
    train_raw_phases.reserve(train_y_accum.size());
    for (const auto& item : train_y_accum) {
        const auto& acc = item.second;
        if (!acc.has_any_failed && acc.sum_pos > 0.)
            train_raw_phases.push_back(raw_phase(acc.moment / acc.sum_pos));
    }
    if (train_raw_phases.size() < kBins * 10)
        throw std::runtime_error("有效训练 Y 相位事例不足");
    std::sort(train_raw_phases.begin(), train_raw_phases.end());
    std::array<double, kBins - 1> eta_edges{};
    for (int i_bin = 1; i_bin < kBins; ++i_bin) {
        const size_t idx = (train_raw_phases.size() * static_cast<size_t>(i_bin)) / static_cast<size_t>(kBins);
        eta_edges[i_bin - 1] = train_raw_phases[idx];
    }
    auto find_eta_bin = [&](double phi) -> int {
        int i_bin = 0;
        while (i_bin < kBins - 1 && phi >= eta_edges[i_bin])
            ++i_bin;
        return i_bin;
    };
    auto eta_corrected_y = [&](double y_mm) -> double {
        const double phi = raw_phase(y_mm);
        size_t count = 0;
        while (count < train_raw_phases.size() && train_raw_phases[count] <= phi)
            ++count;
        const double cdf = static_cast<double>(count) / static_cast<double>(train_raw_phases.size());
        const double period_base = std::floor((y_mm - origin_mm) / pitch_mm) * pitch_mm + origin_mm;
        return period_base + cdf * pitch_mm;
    };

    // ===== 4. 组装验证事例并写出 prepared.root =====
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

    const char* dir_names[kDirs] = {"X", "Y"};
    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        f_tot.Get<TMatrixD>(Form("A_%s", dir_names[i_dir]))->Write(Form("A_fixed_%s", dir_names[i_dir]));
        f_tot.Get<TMatrixD>(Form("Vwave_%s", dir_names[i_dir]))->Write(Form("Vwave_%s", dir_names[i_dir]));
        for (int i_bin = 0; i_bin < kBins; ++i_bin)
            f_tpl.Get<TMatrixD>(Form("A_%s_%d", dir_names[i_dir], i_bin))->Write(Form("A_%s_%d", dir_names[i_dir], i_bin));
    }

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

    int out_event = 0;
    double out_truth_y = 0.;
    int out_truth_bin = -1;
    double out_reco_y = 0.;
    int out_reco_bin = -1;
    double out_eta_y = 0.;
    int out_eta_bin = -1;
    int out_reco_status = 0;
    double out_truth_ne[kLayers]{};
    double out_obs_x[kSamples]{};
    double out_obs_y[kSamples]{};

    TTree out_tree("events", "直入射验证事例：含噪总波形、真值、原始观测 Y 重心及 eta 拉直相位档");
    out_tree.Branch("event", &out_event);
    out_tree.Branch("truth_y_mm", &out_truth_y);
    out_tree.Branch("truth_bin", &out_truth_bin);
    out_tree.Branch("reco_y_mm", &out_reco_y);
    out_tree.Branch("reco_bin", &out_reco_bin);
    out_tree.Branch("eta_y_mm", &out_eta_y);
    out_tree.Branch("eta_bin", &out_eta_bin);
    out_tree.Branch("reco_status", &out_reco_status);
    out_tree.Branch("truth_ne", out_truth_ne, "truth_ne[5]/D");
    out_tree.Branch("observed_X", out_obs_x, "observed_X[28]/D");
    out_tree.Branch("observed_Y", out_obs_y, "observed_Y[28]/D");

    std::vector<double> y_res_um;
    std::vector<double> eta_y_res_um;
    Long64_t val_count = 0;
    Long64_t fail_count = 0;
    Long64_t is_exact_bin_match = 0;
    Long64_t near_bin_match = 0;
    Long64_t is_eta_exact_match = 0;
    Long64_t is_eta_near_match = 0;
    for (Long64_t i = 0; i < obs_tree->GetEntries(); ++i) {
        if (obs_tree->GetEntry(i) <= 0)
            throw std::runtime_error("读取总波形观测树失败");
        if (is_obs_calibration)
            continue;
        const auto it_y = truth_y_by_event.find(obs_event);
        if (it_y == truth_y_by_event.end())
            throw std::runtime_error("模拟树缺少验证事例 event=" + std::to_string(obs_event));
        out_event = obs_event;
        out_truth_y = it_y->second;
        out_truth_bin = phase_bin_from_y(out_truth_y, origin_mm, pitch_mm);
        const auto it_acc = val_y_accum.find(obs_event);
        if (it_acc != val_y_accum.end() && !it_acc->second.has_any_failed && it_acc->second.sum_pos > 0.) {
            out_reco_y = it_acc->second.moment / it_acc->second.sum_pos;
            out_reco_bin = phase_bin_from_y(out_reco_y, origin_mm, pitch_mm);
            out_eta_y = eta_corrected_y(out_reco_y);
            out_eta_bin = find_eta_bin(raw_phase(out_reco_y));
            out_reco_status = 0;
            y_res_um.push_back((out_reco_y - out_truth_y) * 1000.);
            eta_y_res_um.push_back((out_eta_y - out_truth_y) * 1000.);
            int diff = std::abs(out_reco_bin - out_truth_bin);
            diff = std::min(diff, kBins - diff);
            if (diff == 0)
                ++is_exact_bin_match;
            if (diff <= 1)
                ++near_bin_match;
            int ediff = std::abs(out_eta_bin - out_truth_bin);
            ediff = std::min(ediff, kBins - ediff);
            if (ediff == 0)
                ++is_eta_exact_match;
            if (ediff <= 1)
                ++is_eta_near_match;
        } else {
            out_reco_y = nan;
            out_reco_bin = -1;
            out_eta_y = nan;
            out_eta_bin = -1;
            out_reco_status = 1;
            ++fail_count;
        }
        if (!obs_x || !obs_y || static_cast<int>(obs_x->size()) != kSamples ||
            static_cast<int>(obs_y->size()) != kSamples)
            throw std::runtime_error("总波形长度无效");
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            out_truth_ne[i_layer] = obs_truth_ne[i_layer];
        for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
            out_obs_x[i_sample] = obs_x->at(i_sample);
            out_obs_y[i_sample] = obs_y->at(i_sample);
        }
        out_tree.Fill();
        ++val_count;
    }

    double yb = 0., ys = 0., yr = 0.;
    double eb = 0., es = 0., er = 0.;
    compute_stats(y_res_um, yb, ys, yr);
    compute_stats(eta_y_res_um, eb, es, er);
    data->cd();
    TParameter<Long64_t>("validation_count", val_count).Write();
    TParameter<Long64_t>("reco_y_fail_count", fail_count).Write();
    TParameter<double>("reco_y_rmse_um", yr).Write();
    TParameter<double>("eta_y_rmse_um", er).Write();
    out_tree.Write();
    solve_status.SetTitle("success");
    solve_status.Write("", TObject::kOverwrite);
    output.Close();

    std::cout << "Prepared track1 normal: val=" << val_count << " fail=" << fail_count << "\n"
              << "  [Raw CoG] Y-pos RMSE=" << yr << " um | exactBin=" << (100. * is_exact_bin_match / val_count)
              << "% | within+-1Bin=" << (100. * near_bin_match / val_count) << "%\n"
              << "  [Eta Cal] Y-pos RMSE=" << er << " um | exactBin=" << (100. * is_eta_exact_match / val_count)
              << "% | within+-1Bin=" << (100. * is_eta_near_match / val_count) << "%\n";
}
