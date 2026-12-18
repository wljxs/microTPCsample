#include "../TrackTotalSolver_AIinit.h"

#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TTree.h>
#include <TVectorD.h>

#include <filesystem>
#include <iostream>

// 输入约定：preparedFile 的 data/observations 含 event、tier_avalanche_ne[5]、kx、bx、ky、by、
// track_mid_x、track_mid_y、observed（28 点 X 总波形）；responseFile 为只读单电子 templates_uniform
// 4×5 response.root，含 data/global_ols/M。本宏用固定全局 M 求五层纯 OLS 电荷。
// 输出 data/method_name、data/prepared_file、data/response_file、data/charges、data/summary（6 行）、
// data/solve_status。
void garfield_track_xy_ols_global_AIinit(const char* preparedFile, const char* responseFile,
                                         const char* outputFile) {
    using namespace TrackTotalOls;
    const int methodId = 0;
    const char* methodName = "global_ols";
    // ===== 1. 读取准备事例与只读全局 OLS 矩阵 =====
    TFile prepared(preparedFile, "READ");
    TFile response(responseFile, "READ");
    const auto* prepareStatus = prepared.Get<TNamed>("data/prepare_status");
    auto* observations = prepared.Get<TTree>("data/observations");
    if (prepared.IsZombie() || response.IsZombie() || !prepareStatus || !observations ||
        TString(prepareStatus->GetTitle()) != "success") {
        std::cerr << "无法读取径迹准备事例。\n";
        return;
    }
    TMatrixD globalM(kLayers, kSamples);
    try {
        globalM = LoadTotalGlobalM(response);
    } catch (const std::exception& error) {
        std::cerr << "无法读取全局 M：" << error.what() << '\n';
        return;
    }
    const Long64_t count = observations->GetEntries();
    // ===== 2. 创建输出文件、charges 树与统计矩阵 =====
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建径迹重建输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    BeginTotalMethodData(
        data, methodName, preparedFile, responseFile,
        "径迹 X 总波形 y[j]=sum_{types[s]==0} waveforms_conv[s][5j]（j=0..27）；"
        "真值 q_l=tier_avalanche_ne[l]；纯 OLS 用固定 global_ols M 求 q=M_global*y，"
        "忽略 j=0（VwaveOLS j=1..27 权重 1）；residual=q_reco-q_true；"
        "summary layer=-1 为总电荷，bias=均值、std=样本标准差、rmse=sqrt(mean residual^2)。");
    TotalObservation input;
    TotalEvent outputFields;
    BindTotalObservation(*observations, input);
    TTree charges("charges", "逐径迹五层全局纯 OLS 重建电荷");
    BindTotalCharges(charges, input, outputFields);
    const int matrixRows = count > 0 ? static_cast<int>(count) : 1;
    TMatrixD truthMat(matrixRows, kLayers + 1);
    TMatrixD recoMat(matrixRows, kLayers + 1);
    int fallbackCount = 0;
    // ===== 3. 逐径迹用固定全局 M 求纯 OLS 电荷 =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        observations->GetEntry(entry);
        const TVectorD observedVec = BuildTotalObserved(*input.observed);
        RecordTotalTruth(input, entry, outputFields, truthMat);
        // 【定义】q=M_global*y，y 为 28 点 X 总波形；真值为五层 avalanche 电子数。
        const TVectorD q = globalM * observedVec;
        outputFields.fallback = 0;
        RecordTotalReco(q, entry, outputFields, recoMat);
        charges.Fill();
    }
    // ===== 4. 写 charges 树与逐层/总电荷 summary =====
    WriteTotalChargesAndSummary(data, charges, recoMat, truthMat, count, methodId, fallbackCount,
                                "逐径迹全局纯 OLS 电荷统计；layer=-1 为总电荷");
    FinishTotalOutput(output, data, outputFile);
}
