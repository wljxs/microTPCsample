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
// data/global_ols/{A,M}。本宏仅用全局 M 做纯 OLS，输出 data/events、summary 向量、
// data/layer_emit_*、fallback_count 与 solve_status。
// maxEntries>0 时只处理前 maxEntries 个验证事例，0 表示全量。
// q=M_global*observed 为 5 维重建电荷（单位 e）；Emit=q[layer]-ne，Crosstalk 为非发射层 q，
// Total=sum_l q[l]-ne；汇总 Bias=均值、SD=样本标准差、RMSE=sqrt(sum x^2/N)。
void garfield_five_layer_xy_ols_global_AIinit(const char* preparedFile, const char* responseFile,
                                              const char* outputFile, Long64_t maxEntries = 0) {
    using namespace SeTotal;
    const char* methodName = "global_ols";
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
    try {
        global = LoadSeTotalGlobal(response);
    } catch (const std::exception& error) {
        std::cerr << "无法读取全局总波形 A/M：" << error.what() << '\n';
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
        "单电子五层纯 OLS + A 矩阵全局基线：q=M_global*observed；"
        "Emit=q[layer]-ne；Crosstalk 为 4 个非发射层 q；Total=sum_l q[l]-ne，单位 e。"
        "Bias=均值，SD 为样本标准差，RMSE=sqrt(sum x^2/N)。");
    SeTotalValidationInput input;
    BindSeTotalValidation(*validation, input);
    SeTotalEventResult outputFields;
    TTree events("events", "五层纯 OLS + A 矩阵逐事例重建");
    BindSeTotalEventBranches(events, input, outputFields);
    SeTotalStats stats(count);
    // ===== 1. 逐验证事例用固定全局 M 求纯 OLS 电荷 =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        validation->GetEntry(entry);
        // 【定义】q 为 5 维重建电荷 TVectorD（单位 e）：全局 q=M_global*observed。
        const TVectorD q = EvaluateSeTotalOls(global.M, *input.observed);
        outputFields.cellIndex = -1;
        outputFields.fallback = 0;
        outputFields.Update(q, input.layer, input.ne);
        stats.AddEvent(entry, q, input.layer, input.ne, false);
        events.Fill();
    }
    // ===== 2. 汇总 Emit、Crosstalk、Total 与逐层 Emit 统计并保存 =====
    const SeTotalSummaryValues summary = WriteSeTotalSummary(data, stats, count);
    FinishSeTotalOutput(output, data, events, stats, methodName, outputFile, count, summary);
}
