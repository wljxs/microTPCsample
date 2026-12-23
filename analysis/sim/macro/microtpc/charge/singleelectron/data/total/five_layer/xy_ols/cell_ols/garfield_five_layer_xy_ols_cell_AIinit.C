#include "../SeTotalCommon_AIinit.h"

#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TSystem.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <exception>
#include <iostream>

// 输入约定：prepared_file 的 data/validation 含奇数验证事例的 event、layer(0..4)、ne(>0)、
// x0、y0、total_signal(TVectorD 28 点)；response_file 为只读单电子 response.root，含
// data/global_ols/{A,M} 与 data/cell_grid 的 nx、ny、x_edges、y_edges、cell_sparse、
// cell_<ix>_<iy>/M。本宏按 x0,y0 分格取分区 M 做纯 OLS，稀疏格回退 global M；输出
// data/events、summary 向量、data/layer_emit_*、fallback_count 与 solve_status。
void garfield_five_layer_xy_ols_cell_AIinit(const char* prepared_file, const char* response_file,
                                            const char* output_file, Long64_t max_entries = 0) {
    using namespace SeTotal;
    const char* method_name = "cell_ols";
    TFile prepared_input(prepared_file, "READ");
    TFile response_input(response_file, "READ");
    const auto* prepare_status = prepared_input.Get<TNamed>("data/prepare_status");
    const auto* response_status = response_input.Get<TNamed>("data/response_status");
    auto* validation_tree = prepared_input.Get<TTree>("data/validation");
    if (prepared_input.IsZombie() || response_input.IsZombie() || !prepare_status || !response_status ||
        !validation_tree || TString(prepare_status->GetTitle()) != "success" ||
        TString(response_status->GetTitle()) != "success") {
        std::cerr << "无法读取五层 xy OLS 响应或验证事例。\n";
        return;
    }
    SeTotalGlobalModel global_model;
    SeTotalCellGrid grid;
    try {
        global_model = load_global_model(response_input);
        grid = load_cell_grid(response_input);
    } catch (const std::exception& error) {
        std::cerr << "无法读取全局或 cell_grid 响应：" << error.what() << '\n';
        return;
    }
    const Long64_t count = max_entries > 0
        ? std::min(max_entries, validation_tree->GetEntries())
        : validation_tree->GetEntries();
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建五层 xy OLS 重建结果：" << output_file << '\n';
        return;
    }
    auto* data_directory = output.mkdir("data");
    begin_method_data(
        data_directory, method_name, prepared_file, response_file, count,
        "单电子五层分区纯 OLS：按 x0,y0 在 cell_grid 周期内折算落格，"
        "ix=clamp(int((x0-xLow)/xSpan*nx),0,nx-1)，"
        "iy=clamp(int((y0-yLow)/ySpan*ny),0,ny-1)，cell=iy*nx+ix，取分区 M；"
        "cell_sparse 格整格回退 global M。Emit=q[layer]-ne；Crosstalk 为 4 个非发射层 q；"
        "Total=sum_l q[l]-ne，单位 e。");
    SeTotalValidationInput input;
    bind_validation(*validation_tree, input);
    SeTotalEventResult output_fields;
    TTree t_events("events", "五层纯 OLS + A 矩阵逐事例重建");
    bind_event_branches(t_events, input, output_fields);
    SeTotalStats stats(count);
    // ===== 1. 逐验证事例落格取分区 M 并求纯 OLS 电荷 =====
    for (Long64_t i_evt = 0; i_evt < count; ++i_evt) {
        validation_tree->GetEntry(i_evt);
        const SeTotalCellHit hit = locate_cell(grid, input.x0, input.y0);
        output_fields.cell_index = hit.cell_index;
        output_fields.fallback = hit.fallback ? 1 : 0;
        const TMatrixD& mat_m = hit.fallback ? global_model.M : grid.cell_m[hit.ix][hit.iy];
        // 【定义】q 为 5 维重建电荷 TVectorD（单位 e）：分区 q=M_part*observed，稀疏回退 M_global。
        const TVectorD q = evaluate_ols(mat_m, *input.total_signal_ptr);
        output_fields.update(q, input.layer, input.ne);
        stats.add_event(i_evt, q, input.layer, input.ne, hit.fallback);
        t_events.Fill();
    }
    // ===== 2. 汇总 Emit、Crosstalk、Total 与逐层 Emit 统计并保存 =====
    const SeTotalSummaryValues summary_values = write_summary(data_directory, stats, count);
    finish_output(output, data_directory, t_events, stats, method_name, output_file, count, summary_values);
}
