#include "../../TrackTotalSolver_AIinit.h"

#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TTree.h>
#include <TVectorD.h>

#include <iostream>
#include <TSystem.h>

// 输入约定：preparedFile 的 data/observations 含 event、tier_avalanche_ne[5]、kx、bx、ky、by、
// track_mid_x、track_mid_y、observed（28 点 X 总波形）；responseFile 为只读单电子 templates_uniform
// 4×5 response.root，含 data/global_ols/M。本宏用固定全局 M 求五层纯 OLS 电荷。
// 输出 data/method_name、data/prepared_file、data/response_file、data/charges、data/summary（6 行）、
// data/solve_status。
void garfield_track_xy_ols_global_AIinit(const char* prepared_file, const char* response_file,
                                         const char* output_file) {
    using namespace TrackTotalOls;
    const int method_id = 0;
    const char* method_name = "global_ols";
    // ===== 1. 读取准备事例与只读全局 OLS 矩阵 =====
    TFile prepared(prepared_file, "READ");
    TFile response(response_file, "READ");
    const auto* prepare_status = prepared.Get<TNamed>("data/prepare_status");
    auto* observations = prepared.Get<TTree>("data/observations");
    if (prepared.IsZombie() || response.IsZombie() || !prepare_status || !observations ||
        TString(prepare_status->GetTitle()) != "success") {
        std::cerr << "无法读取径迹准备事例。\n";
        return;
    }
    TMatrixD mat_global_m(kLayers, kSamples);
    try {
        mat_global_m = load_total_global_m(response);
    } catch (const std::exception& error) {
        std::cerr << "无法读取全局 M：" << error.what() << '\n';
        return;
    }
    const Long64_t count = observations->GetEntries();
    // ===== 2. 创建输出文件、charges 树与统计矩阵 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建径迹重建输出：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    begin_total_method_data(
        data, method_name, prepared_file, response_file,
        "径迹 X 总波形 y[j]=sum_{types[s]==0} waveforms_conv[s][5j]（j=0..27）；"
        "真值 q_l=tier_avalanche_ne[l]；纯 OLS 用固定 global_ols M 求 q=M_global*y，"
        "忽略 j=0（VwaveOLS j=1..27 权重 1）；residual=q_reco-q_true；"
        "summary layer=-1 为总电荷，bias=均值、std=样本标准差、rmse=sqrt(mean residual^2)。");
    TotalObservation input;
    TotalEvent output_fields;
    bind_total_observation(*observations, input);
    TTree charges("charges", "逐径迹五层全局纯 OLS 重建电荷");
    bind_total_charges(charges, input, output_fields);
    const int matrix_rows = count > 0 ? static_cast<int>(count) : 1;
    TMatrixD truth_mat(matrix_rows, kLayers + 1);
    TMatrixD reco_mat(matrix_rows, kLayers + 1);
    int fallback_count = 0;
    // ===== 3. 逐径迹用固定全局 M 求纯 OLS 电荷 =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        observations->GetEntry(entry);
        const TVectorD observed_vec = build_total_observed(*input.observed);
        record_total_truth(input, entry, output_fields, truth_mat);
        // 【定义】q=M_global*y，y 为 28 点 X 总波形；真值为五层 avalanche 电子数。
        const TVectorD q = mat_global_m * observed_vec;
        output_fields.fallback = 0;
        record_total_reco(q, entry, output_fields, reco_mat);
        charges.Fill();
    }
    // ===== 4. 写 charges 树与逐层/总电荷 summary =====
    write_total_charges_and_summary(data, charges, reco_mat, truth_mat, count, method_id, fallback_count,
                                "逐径迹全局纯 OLS 电荷统计；layer=-1 为总电荷");
    finish_total_output(output, data, output_file);
}
