#include "../SeTotalCommon_AIinit.h"

#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <exception>
#include <filesystem>
#include <iostream>

// 输入约定：preparedFile 的 data/validation 含奇数验证事例的 event、layer(0..4)、ne(>0)、
// x0、y0、total_signal(TVectorD 28 点)；responseFile 为只读单电子 response.root，含
// data/global_ols/{A,M} 与 data/cell_grid 的 nx、ny、x_edges、y_edges、cell_sparse、
// cell_<ix>_<iy>/M。本宏按 x0,y0 分格取分区 M 做纯 OLS，稀疏格回退 global M；输出
// data/events、summary 向量、data/layer_emit_*、fallback_count 与 solve_status。
void garfield_five_layer_xy_ols_cell_AIinit(const char* preparedFile, const char* responseFile,
                                            const char* outputFile, Long64_t maxEntries = 0) {
    using namespace SeTotal;
    const char* methodName = "cell_ols";
    TFile prepared(preparedFile, "READ");
    TFile response(responseFile, "READ");
    const auto* prepareStatus = prepared.Get<TNamed>("data/prepare_status");
    const auto* responseStatus = response.Get<TNamed>("data/response_status");
    auto* validation = prepared.Get<TTree>("data/validation");
    if (prepared.IsZombie() || response.IsZombie() || !prepareStatus || !responseStatus ||
        !validation || TString(prepareStatus->GetTitle()) != "success" ||
        TString(responseStatus->GetTitle()) != "success") {
        std::cerr << "无法读取五层 xy OLS 响应或验证事例。\n";
        return;
    }
    SeTotalGlobalModel global;
    SeTotalCellGrid grid;
    try {
        global = LoadSeTotalGlobal(response);
        grid = LoadSeTotalGrid(response);
    } catch (const std::exception& error) {
        std::cerr << "无法读取全局或 cell_grid 响应：" << error.what() << '\n';
        return;
    }
    const Long64_t count = maxEntries > 0
        ? std::min(maxEntries, validation->GetEntries())
        : validation->GetEntries();
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建五层 xy OLS 重建结果：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    BeginSeTotalMethodData(
        data, methodName, preparedFile, responseFile, count,
        "单电子五层分区纯 OLS：按 x0,y0 在 cell_grid 周期内折算落格，"
        "ix=clamp(int((x0-xLow)/xSpan*nx),0,nx-1)，"
        "iy=clamp(int((y0-yLow)/ySpan*ny),0,ny-1)，cell=iy*nx+ix，取分区 M；"
        "cell_sparse 格整格回退 global M。Emit=q[layer]-ne；Crosstalk 为 4 个非发射层 q；"
        "Total=sum_l q[l]-ne，单位 e。");
    SeTotalValidationInput input;
    BindSeTotalValidation(*validation, input);
    SeTotalEventResult outputFields;
    TTree events("events", "五层纯 OLS + A 矩阵逐事例重建");
    BindSeTotalEventBranches(events, input, outputFields);
    SeTotalStats stats(count);
    // ===== 1. 逐验证事例落格取分区 M 并求纯 OLS 电荷 =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        validation->GetEntry(entry);
        const SeTotalCellHit hit = LocateSeTotalCell(grid, input.x0, input.y0);
        outputFields.cellIndex = hit.cellIndex;
        outputFields.fallback = hit.fallback ? 1 : 0;
        const TMatrixD& matrixM = hit.fallback ? global.M : grid.cellM[hit.ix][hit.iy];
        // 【定义】q 为 5 维重建电荷 TVectorD（单位 e）：分区 q=M_part*observed，稀疏回退 M_global。
        const TVectorD q = EvaluateSeTotalOls(matrixM, *input.observed);
        outputFields.Update(q, input.layer, input.ne);
        stats.AddEvent(entry, q, input.layer, input.ne, hit.fallback);
        events.Fill();
    }
    // ===== 2. 汇总 Emit、Crosstalk、Total 与逐层 Emit 统计并保存 =====
    const SeTotalSummaryValues summary = WriteSeTotalSummary(data, stats, count);
    FinishSeTotalOutput(output, data, events, stats, methodName, outputFile, count, summary);
}
