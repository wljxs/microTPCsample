#include "../SeStripSolver_AIinit.h"

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>

// 输入：preparedFile 的 data/validation；responseFile 的 data/bspline_3p_X/Y（du_edges、v_edges、
// cell_sparse、cell_<iu>_<iv>/{A,M}）与 data/global_ols_X/Y 回退矩阵。
// 本宏对每事例在每个方向按真实初始位置 x0/y0 查正交格与 Δu 格，仅使用 |Δu|<0.60 的参考条
// s=1..3 的格 M 解五层电荷；空/稀疏格回退 global M/A。位置用真发射层 q_s 做 signed/clipped 质心；
// 同时汇总 Emit/Crosstalk/Total 电荷误差与参与条相对波形残差 RMS（仅 j=1..27）。
void garfield_se_strip_xy_ols_bspline_3p_AIinit(const char* prepared_file, const char* response_file,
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
        std::cerr << "无法读取准备事例或 bspline_3p 响应：" << response_file << '\n';
        return;
    }
    SeGlobalModel arr_models[2];
    SeStripGrid arr_grids[2];
    try {
        arr_models[0] = load_se_global_model(file_response, "X");
        arr_models[1] = load_se_global_model(file_response, "Y");
        arr_grids[0] = load_se_strip_grid(file_response, "bspline_3p_X");
        arr_grids[1] = load_se_strip_grid(file_response, "bspline_3p_Y");
    } catch (const std::exception& error) {
        std::cerr << "无法读取 bspline_3p 响应表：" << error.what() << '\n';
        return;
    }
    SeValidationEvent event_data;
    bind_se_validation_event(*t_validation, event_data);
    const Long64_t validation_count = t_validation->GetEntries();
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建 bspline_3p_ols 输出：" << output_file << '\n';
        return;
    }
    auto* dir_data = file_out.mkdir("data");
    begin_se_method_data(
        dir_data, "bspline_3p_ols", prepared_file, response_file,
        "按真实初始 x0/y0 折叠定位 2D bspline_3p 格（X: Δu=x0-x_s, v=y0；Y: Δu=y0-y_s, v=x0）；"
        "仅参考条 s=1..3 且 |Δu|<0.60 参与，取格 M 解五层电荷；cell_sparse>0.5 回退 global A/M。"
        "位置质心在真发射层用 signed q_s[layer] 或 clipped max(q_s,0)，分母阈值 1e-12；"
        "Emit=q[layer]-ne；Crosstalk 为四非发射层合并；Total=Σ_l q[l]-ne；"
        "相对波形残差 RMS 对参与且 ||w||>0 的条按 ||w_s-A q_s||/||w_s||（j=1..27）平方平均开根。");
    SeEventResult result;
    TTree t_events("events", "逐验证事例 bspline_3p_ols 五层单读出条位置与电荷");
    bind_se_event_result_branches(t_events, event_data, result, true, true);
    SeValidationStats stats;
    // ===== 1. 逐验证事例按 |Δu| 选条查格解五层电荷并求质心、电荷与波形残差 =====
    for (Long64_t i_entry = 0; i_entry < validation_count; ++i_entry) {
        t_validation->GetEntry(i_entry);
        const double (*arr_waves[2])[kSamples] = {event_data.arr_x_wave, event_data.arr_y_wave};
        SeStripReco arr_reco[2];
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            const SeStripGrid& grid = arr_grids[i_dir];
            const double du_min = grid.vec_du_edges(0);
            const double du_max = grid.vec_du_edges(grid.nu);
            const double du_half = 0.5 * (du_max - du_min);
            const double v_min = grid.vec_v_edges(0);
            const double v_max = grid.vec_v_edges(grid.nv);
            const double u0 = i_dir == 0 ? event_data.x0 : event_data.y0;
            const double v0 = i_dir == 0 ? event_data.y0 : event_data.x0;
            const int iv = std::clamp(
                static_cast<int>(std::floor((v0 - v_min) / (v_max - v_min) * grid.nv)),
                0, grid.nv - 1);
            SeCentroidAccumulator accumulator;
            bool is_fallback = false;
            for (int i_ref = 0; i_ref < 3; ++i_ref) {
                const int i_strip = 1 + i_ref;
                const double center = (i_strip + 0.5) * kPitchMm;
                const double delta_u = u0 - center;
                if (!(std::abs(delta_u) < du_half))
                    continue;
                const int iu = std::clamp(
                    static_cast<int>(std::floor((delta_u - du_min) / (du_max - du_min) * grid.nu)),
                    0, grid.nu - 1);
                const bool is_sparse = grid.vec_cell_sparse[iu][iv] > 0.5;
                if (is_sparse)
                    is_fallback = true;
                const TMatrixD& mat_a = is_sparse ? arr_models[i_dir].mat_A : grid.vec_cell_mat_A[iu][iv];
                const TMatrixD& mat_m = is_sparse ? arr_models[i_dir].mat_M : grid.vec_cell_mat_M[iu][iv];
                const SeStripFit fit = solve_se_strip(mat_m, mat_a, arr_waves[i_dir][i_strip]);
                collect_se_strip(stats, i_dir, accumulator, fit, event_data.layer, center);
            }
            arr_reco[i_dir] = accumulator.finish(is_fallback);
        }
        record_se_event(stats, event_data, arr_reco, true);
        update_se_event_result(result, arr_reco, true);
        t_events.Fill();
    }
    t_events.Write();
    dir_data->cd();
    // ===== 2. 写位置、五层电荷与波形残差统计 =====
    write_se_position_summary(dir_data, "bspline_3p_ols", stats);
    write_se_charge_summary(dir_data, "bspline_3p_ols", stats);
    write_se_fit_summary(dir_data, "bspline_3p_ols", stats);
    write_se_method_tail(file_out, dir_data, "bspline_3p_ols", output_file, validation_count, 1,
                      stats.fallback_event_count[0], stats.fallback_event_count[1]);
}
