#include "../PositionChargeGlsUtils_AIinit.h"

#include <TSystem.h>

#include <iostream>

// 独立方法：按逐条 Y GLS 负值截零重心 gls_y_pos_mm 等频分箱，各箱标定 X 总波形同方差 GLS。
void garfield_position_charge_reco_y_bin_gls_AIinit(const char* prepared_file,
                                                    const char* output_file,
                                                    int n_bins = 5,
                                                    Long64_t max_validation_entries = 0) {
    using namespace PositionChargeGls;
    if (n_bins < 2)
        throw std::runtime_error("分箱数必须至少为 2");

    const auto vec_events = load_prepared_events(prepared_file, max_validation_entries);
    std::vector<const PreparedEvent*> vec_all_train_ptrs;
    std::vector<double> vec_train_y_pos;
    for (const auto& event_row : vec_events) {
        if (!event_row.is_train)
            continue;
        vec_all_train_ptrs.push_back(&event_row);
        if (event_row.y_pos_status == 0)
            vec_train_y_pos.push_back(event_row.gls_y_pos_mm);
    }
    const auto vec_edges = compute_quantile_edges(vec_train_y_pos, n_bins);
    const GlsModel model_fallback = fit_single_charge_gls(vec_all_train_ptrs, false);

    std::vector<std::vector<const PreparedEvent*>> arr_bin_train(n_bins);
    for (const auto* event_row : vec_all_train_ptrs) {
        if (event_row->y_pos_status == 0)
            arr_bin_train[find_quantile_bin(event_row->gls_y_pos_mm, vec_edges)].push_back(event_row);
    }
    std::vector<GlsModel> arr_bin_models;
    arr_bin_models.reserve(n_bins);
    for (int i_bin = 0; i_bin < n_bins; ++i_bin)
        arr_bin_models.push_back(fit_single_charge_gls(arr_bin_train[i_bin], false));

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie())
        throw std::runtime_error(std::string("无法创建输出文件：") + output_file);
    auto* p_data = file_out.mkdir("data");
    p_data->cd();
    TNamed named_status("solve_status", "failed");
    named_status.Write();
    TNamed("method_name", Form("reco_y_bin_%d_gls", n_bins)).Write();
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
    TTree t_events("events", "观测 Y 位置分箱 X 总波形同方差 GLS 验证结果，单位电子");
    t_events.Branch("event", &out_event);
    t_events.Branch("ne", &out_ne);
    t_events.Branch("phase", &out_phase);
    t_events.Branch("unseen_source", &out_unseen);
    t_events.Branch("bin_index", &out_bin);
    t_events.Branch("charge", &out_charge);
    t_events.Branch("charge_residual", &out_residual);

    std::vector<double> vec_all_res;
    for (const auto& event_row : vec_events) {
        if (event_row.is_train)
            continue;
        out_event = event_row.event;
        out_ne = event_row.ne;
        out_phase = event_row.phase;
        out_unseen = event_row.unseen_source;
        if (event_row.y_pos_status == 0) {
            out_bin = find_quantile_bin(event_row.gls_y_pos_mm, vec_edges);
            out_charge = apply_gls(arr_bin_models[out_bin], event_row.total_waveform);
        } else {
            out_bin = -1;
            out_charge = apply_gls(model_fallback, event_row.total_waveform);
        }
        out_residual = out_charge - event_row.ne;
        t_events.Fill();
        vec_all_res.push_back(out_residual);
    }

    double bias = 0., sd = 0., rmse = 0.;
    compute_stats(vec_all_res, bias, sd, rmse);
    p_data->cd();
    t_events.Write();
    named_status.SetTitle("success");
    named_status.Write("", TObject::kOverwrite);
    file_out.Close();
    std::cout << "[reco_y_bin_" << n_bins << "_gls] val=" << vec_all_res.size() << " RMSE=" << rmse << " e\n";
}
