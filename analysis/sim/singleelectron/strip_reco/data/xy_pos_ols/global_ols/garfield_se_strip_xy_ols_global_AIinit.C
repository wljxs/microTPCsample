#include "../SeStripSolver_AIinit.h"

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <iostream>

// 输入：preparedFile 的 data/validation 含 event、layer、ne、x0、y0、xe1、ye1、x_wave、y_wave；
// responseFile 的 data/global_ols_X/Y 各含固定中心物理条 s=2 的 A(28×5) 与 M(5×28)。
// 本宏对五根物理条均用对应方向全局 M 解五层电荷，再以 q_s[layer]（signed/clipped）做质心；
// 同时汇总 Emit=q[layer]-ne、Crosstalk=四个非发射层 q 合并、Total=Σ_l q[l]-ne（单位 e），
// 以及参与重建读出条的相对波形残差 RMS（仅 j=1..27，||w_s-A q_s||/||w_s||）。
void garfield_se_strip_xy_ols_global_AIinit(const char* prepared_file, const char* response_file,
                                             const char* output_file) {
    using namespace SeStrip;
    TFile file_prepared(prepared_file, "READ");
    TFile file_response(response_file, "READ");
    const auto* p_prepare_status = file_prepared.Get<TNamed>("data/prepare_status");
    const auto* p_response_status = file_response.Get<TNamed>("data/response_status");
    auto* t_validation = file_prepared.Get<TTree>("data/validation");
    if (file_prepared.IsZombie() || file_response.IsZombie() || !p_prepare_status || !p_response_status ||
        !t_validation || TString(p_prepare_status->GetTitle()) != "success" ||
        TString(p_response_status->GetTitle()) != "success") {
        std::cerr << "无法读取准备事例或全局中心条响应。\n";
        return;
    }
    SeGlobalModel arr_models[2];
    try {
        arr_models[0] = load_se_global_model(file_response, "X");
        arr_models[1] = load_se_global_model(file_response, "Y");
    } catch (const std::exception& error) {
        std::cerr << "无法读取全局中心条 A/M 矩阵：" << error.what() << '\n';
        return;
    }
    SeValidationEvent event_data;
    bind_se_validation_event(*t_validation, event_data);
    const Long64_t validation_count = t_validation->GetEntries();
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建 global_ols 输出：" << output_file << '\n';
        return;
    }
    auto* dir_data = file_out.mkdir("data");
    begin_se_method_data(
        dir_data, "global_ols", prepared_file, response_file,
        "五根物理条 s=0..4 均用全局中心条 s=2 的 M_global 解五层电荷 q_s；"
        "位置质心在真发射层用 q_s[layer]（signed）或 max(q_s,0)（clipped），"
        "signed 在 |Σq|<=1e-12、clipped 在 Σmax(q,0)<=1e-12 时无效并排除统计；"
        "Emit=q[layer]-ne；Crosstalk 为四个非发射层 q 合并；Total=Σ_l q[l]-ne；"
        "相对波形残差 RMS 为验证集全部参与重建且 ||w||>0 的物理条 "
        "sqrt(mean((||w_s-A q_s||/||w_s||)²))，范数仅取 j=1..27。");
    SeEventResult result;
    TTree t_events("events", "逐验证事例 global_ols 五层单读出条位置与电荷");
    bind_se_event_result_branches(t_events, event_data, result, false, true);
    SeValidationStats stats;
    // ===== 1. 逐验证事例解五根物理条的五层电荷并求质心、电荷与波形残差 =====
    for (Long64_t i_entry = 0; i_entry < validation_count; ++i_entry) {
        t_validation->GetEntry(i_entry);
        const double (*arr_waves[2])[kSamples] = {event_data.arr_x_wave, event_data.arr_y_wave};
        SeStripReco arr_reco[2];
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            SeCentroidAccumulator accumulator;
            for (int i_strip = 0; i_strip < kStrips; ++i_strip) {
                if (!is_nonzero_wave(arr_waves[i_dir][i_strip]))
                    continue;
                const SeStripFit fit = solve_se_strip(arr_models[i_dir].mat_M, arr_models[i_dir].mat_A,
                                                    arr_waves[i_dir][i_strip]);
                collect_se_strip(stats, i_dir, accumulator, fit, event_data.layer,
                               (i_strip + 0.5) * kPitchMm);
            }
            arr_reco[i_dir] = accumulator.finish(false);
        }
        record_se_event(stats, event_data, arr_reco, true);
        update_se_event_result(result, arr_reco, true);
        t_events.Fill();
    }
    t_events.Write();
    dir_data->cd();
    // ===== 2. 写位置、五层电荷与波形残差统计 =====
    write_se_position_summary(dir_data, "global_ols", stats);
    write_se_charge_summary(dir_data, "global_ols", stats);
    write_se_fit_summary(dir_data, "global_ols", stats);
    write_se_method_tail(file_out, dir_data, "global_ols", output_file, validation_count, 1, 0, 0);
}
