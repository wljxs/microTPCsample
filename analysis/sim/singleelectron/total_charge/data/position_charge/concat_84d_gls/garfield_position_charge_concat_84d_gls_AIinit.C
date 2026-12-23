#include "../PositionChargeGlsUtils_AIinit.h"

#include <TSystem.h>

#include <iostream>

// 独立方法：三条物理 X 波形拼接（84 维）同方差联合 GLS。
void garfield_position_charge_concat_84d_gls_AIinit(const char* prepared_file,
                                                    const char* output_file,
                                                    Long64_t max_validation_entries = 0) {
    using namespace PositionChargeGls;
    const auto vec_events = load_prepared_events(prepared_file, max_validation_entries);
    std::vector<const PreparedEvent*> vec_train_ptrs;
    for (const auto& event_row : vec_events) {
        if (event_row.is_train)
            vec_train_ptrs.push_back(&event_row);
    }
    const GlsModel model = fit_single_charge_gls(vec_train_ptrs, true);

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie())
        throw std::runtime_error(std::string("无法创建输出文件：") + output_file);
    auto* p_data = file_out.mkdir("data");
    p_data->cd();
    TNamed named_status("solve_status", "failed");
    named_status.Write();
    TNamed("method_name", "concat_84d_gls").Write();
    TNamed("prepared_file", prepared_file).Write();
    TParameter<Long64_t>("max_validation_entries", max_validation_entries).Write();

    int out_event = 0;
    int out_ne = 0;
    int out_phase = 0;
    bool out_unseen = false;
    int out_bin = 0;
    double out_charge = 0.;
    double out_residual = 0.;
    TTree t_events("events", "三条拼接 84 维同方差联合 GLS 验证结果，单位电子");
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
        out_bin = 0;
        out_charge = apply_gls(model, event_row.concat_waveform);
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
    std::cout << "[concat_84d_gls] val=" << vec_all_res.size() << " RMSE=" << rmse << " e\n";
}
