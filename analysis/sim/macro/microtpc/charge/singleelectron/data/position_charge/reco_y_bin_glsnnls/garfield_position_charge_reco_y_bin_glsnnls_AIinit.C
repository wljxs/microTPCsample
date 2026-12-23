#include "../PositionChargeGlsUtils_AIinit.h"

#include <TSystem.h>

#include <iostream>

// 独立方法：全程 GLSNNLS——先用 Y 全局 GLSNNLS 求每条物理 Y 条非负电荷（不扣偏置）并算重心，
// 按观测 Y 等频分箱，各箱用白化 Lawson-Hanson 非负最小二乘求解 X 总波形电荷。
void garfield_position_charge_reco_y_bin_glsnnls_AIinit(const char* prepared_file,
                                                        const char* output_file,
                                                        int n_bins = 5,
                                                        Long64_t max_validation_entries = 0) {
    using namespace PositionChargeGls;
    if (n_bins < 2)
        throw std::runtime_error("分箱数必须至少为 2");

    const auto vec_events = load_prepared_events(prepared_file, max_validation_entries);
    std::vector<const PreparedEvent*> vec_all_train_ptrs;
    for (const auto& event_row : vec_events) {
        if (event_row.is_train)
            vec_all_train_ptrs.push_back(&event_row);
    }
    const GlsNnlsModel model_global_y = fit_single_charge_gls_nnls(vec_all_train_ptrs, true);
    const GlsNnlsModel model_fallback_x = fit_single_charge_gls_nnls(vec_all_train_ptrs, false);

    auto compute_gls_nnls_y_pos = [&](const PreparedEvent& event_row, double& pos_mm) -> bool {
        double sum_pos = 0.;
        double moment = 0.;
        for (int i_strip = 0; i_strip < kStrips; ++i_strip) {
            TVectorD vec_strip_wave(kSamples);
            for (int i_sample = 0; i_sample < kSamples; ++i_sample)
                vec_strip_wave[i_sample] = event_row.y_concat_waveform[i_strip * kSamples + i_sample];
            const double q_strip = apply_gls_nnls(model_global_y, vec_strip_wave, false);
            if (q_strip > 0.) {
                sum_pos += q_strip;
                moment += q_strip * (i_strip + 0.5) * kPitchMm;
            }
        }
        if (!(sum_pos > 0.))
            return false;
        pos_mm = moment / sum_pos;
        return true;
    };

    std::vector<double> vec_train_y_pos;
    std::vector<std::pair<const PreparedEvent*, double>> vec_valid_train;
    for (const auto* event_row : vec_all_train_ptrs) {
        double pos_mm = 0.;
        if (compute_gls_nnls_y_pos(*event_row, pos_mm)) {
            vec_train_y_pos.push_back(pos_mm);
            vec_valid_train.push_back({event_row, pos_mm});
        }
    }
    const auto vec_edges = compute_quantile_edges(vec_train_y_pos, n_bins);
    std::vector<std::vector<const PreparedEvent*>> arr_bin_train(n_bins);
    for (const auto& item : vec_valid_train)
        arr_bin_train[find_quantile_bin(item.second, vec_edges)].push_back(item.first);

    std::vector<GlsNnlsModel> arr_bin_models;
    arr_bin_models.reserve(n_bins);
    for (int i_bin = 0; i_bin < n_bins; ++i_bin)
        arr_bin_models.push_back(fit_single_charge_gls_nnls(arr_bin_train[i_bin], false));

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie())
        throw std::runtime_error(std::string("无法创建输出文件：") + output_file);
    auto* p_data = file_out.mkdir("data");
    p_data->cd();
    TNamed named_status("solve_status", "failed");
    named_status.Write();
    TNamed("method_name", Form("reco_y_bin_%d_glsnnls", n_bins)).Write();
    TNamed("prepared_file", prepared_file).Write();
    TParameter<int>("n_bins", n_bins).Write();
    TParameter<Long64_t>("max_validation_entries", max_validation_entries).Write();

    int out_event = 0;
    int out_ne = 0;
    int out_phase = 0;
    bool out_unseen = false;
    int out_bin = -1;
    double out_charge = 0.;
    double out_residual = 0.;
    TTree t_events("events", "观测 Y 位置分箱 X 总波形 GLSNNLS 验证结果，单位电子");
    t_events.Branch("event", &out_event);
    t_events.Branch("ne", &out_ne);
    t_events.Branch("phase", &out_phase);
    t_events.Branch("unseen_source", &out_unseen);
    t_events.Branch("bin_index", &out_bin);
    t_events.Branch("charge", &out_charge);
    t_events.Branch("charge_residual", &out_residual);

    std::vector<double> vec_all_res;
    std::vector<double> vec_unseen_pos_res_um;
    Long64_t n_pos_fallback = 0;
    for (const auto& event_row : vec_events) {
        if (event_row.is_train)
            continue;
        out_event = event_row.event;
        out_ne = event_row.ne;
        out_phase = event_row.phase;
        out_unseen = event_row.unseen_source;
        double pos_mm = 0.;
        if (compute_gls_nnls_y_pos(event_row, pos_mm)) {
            out_bin = find_quantile_bin(pos_mm, vec_edges);
            out_charge = apply_gls_nnls(arr_bin_models[out_bin], event_row.total_waveform, true);
            if (event_row.unseen_source)
                vec_unseen_pos_res_um.push_back((pos_mm - event_row.truth_y) * 1000.);
        } else {
            out_bin = -1;
            out_charge = apply_gls_nnls(model_fallback_x, event_row.total_waveform, true);
            ++n_pos_fallback;
        }
        out_residual = out_charge - event_row.ne;
        t_events.Fill();
        vec_all_res.push_back(out_residual);
    }

    double bias = 0., sd = 0., rmse = 0.;
    double bias_pos = 0., sd_pos = 0., rmse_pos = 0.;
    compute_stats(vec_all_res, bias, sd, rmse);
    compute_stats(vec_unseen_pos_res_um, bias_pos, sd_pos, rmse_pos);
    p_data->cd();
    TParameter<Long64_t>("validation_y_pos_fallback_count", n_pos_fallback).Write();
    t_events.Write();
    named_status.SetTitle("success");
    named_status.Write("", TObject::kOverwrite);
    file_out.Close();
    std::cout << "[reco_y_bin_" << n_bins << "_glsnnls] val=" << vec_all_res.size()
              << " RMSE=" << rmse << " e | unseen Y-pos RMSE=" << rmse_pos
              << " um | fallback=" << n_pos_fallback << "\n";
}
