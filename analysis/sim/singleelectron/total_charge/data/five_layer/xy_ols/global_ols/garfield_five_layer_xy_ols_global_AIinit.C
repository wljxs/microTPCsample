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
// data/global_ols/{A,M}。本宏仅用全局 M 做纯 OLS，输出 data/events、summary 向量、
// data/layer_emit_*、fallback_count 与 solve_status。
// max_entries>0 时只处理前 max_entries 个验证事例，0 表示全量。
// q=M_global*observed 为 5 维重建电荷（单位 e）；Emit=q[layer]-ne，Crosstalk 为非发射层 q，
// Total=sum_l q[l]-ne；汇总 Bias=均值、SD=样本标准差、RMSE=sqrt(sum x^2/N)。
void garfield_five_layer_xy_ols_global_AIinit(const char* prepared_file, const char* response_file,
                                              const char* output_file, Long64_t max_entries = 0) {
    using namespace SeTotal;
    const char* method_name = "global_ols";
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
    try {
        global_model = load_global_model(response_input);
    } catch (const std::exception& error) {
        std::cerr << "无法读取全局总波形 A/M：" << error.what() << '\n';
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
        "单电子五层纯 OLS + A 矩阵全局基线：q=M_global*observed；"
        "Emit=q[layer]-ne；Crosstalk 为 4 个非发射层 q；Total=sum_l q[l]-ne，单位 e。"
        "Bias=均值，SD 为样本标准差，RMSE=sqrt(sum x^2/N)。");
    SeTotalValidationInput input;
    bind_validation(*validation_tree, input);
    SeTotalEventResult output_fields;
    TTree t_events("events", "五层纯 OLS + A 矩阵逐事例重建");
    bind_event_branches(t_events, input, output_fields);
    SeTotalStats stats(count);
    // ===== 1. 逐验证事例用固定全局 M 求纯 OLS 电荷 =====
    for (Long64_t i_evt = 0; i_evt < count; ++i_evt) {
        validation_tree->GetEntry(i_evt);
        // 【定义】q 为 5 维重建电荷 TVectorD（单位 e）：全局 q=M_global*observed。
        const TVectorD q = evaluate_ols(global_model.M, *input.total_signal_ptr);
        output_fields.cell_index = -1;
        output_fields.fallback = 0;
        output_fields.update(q, input.layer, input.ne);
        stats.add_event(i_evt, q, input.layer, input.ne, false);
        t_events.Fill();
    }
    // ===== 2. 汇总 Emit、Crosstalk、Total 与逐层 Emit 统计并保存 =====
    const SeTotalSummaryValues summary_values = write_summary(data_directory, stats, count);
    finish_output(output, data_directory, t_events, stats, method_name, output_file, count, summary_values);
}
