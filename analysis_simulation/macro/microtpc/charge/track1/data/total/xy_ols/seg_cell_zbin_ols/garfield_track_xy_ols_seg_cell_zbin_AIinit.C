#include "../TrackTotalSolver_AIinit.h"

#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TTree.h>
#include <TVectorD.h>

#include <filesystem>
#include <iostream>

// 输入约定：preparedFile 的 data/observations 含 event、tier_avalanche_ne[5]、kx、bx、ky、by、
// track_mid_x、track_mid_y、observed（28 点 X 总波形）；responseFile 为单电子 4×5 response.root，
// 含 data/cell_grid/{nx,ny,x_edges,y_edges}、data/global_zbin/{A_zbin(28×50),nz_sub=10,tier_lower[5],
// tier_upper[5]} 与 data/cell_grid_zbin/{cell_zbin_sparse(20×50),cell_<ix>_<iy>/A_zbin(28×50)}。
// 本宏在每层取 100 个均匀中点路径，逐点折叠落格并按 z 落入 10 子 z 桶，直接取原样 28 点平均列，
// 空桶回退 global_zbin 对应列并记 fallback，平均组装 A_track。
// 输出 data/method_name、data/prepared_file、data/response_file、data/charges、data/summary（6 行）、
// data/solve_status。
void garfield_track_xy_ols_seg_cell_zbin_AIinit(const char* preparedFile, const char* responseFile,
                                                const char* outputFile) {
    using namespace TrackTotalOls;
    const int methodId = 5;
    const char* methodName = "seg_cell_zbin_ols";
    // ===== 1. 读取准备事例与单电子 10 子 z 桶响应 =====
    TFile prepared(preparedFile, "READ");
    TFile response(responseFile, "READ");
    const auto* prepareStatus = prepared.Get<TNamed>("data/prepare_status");
    auto* observations = prepared.Get<TTree>("data/observations");
    if (prepared.IsZombie() || response.IsZombie() || !prepareStatus || !observations ||
        TString(prepareStatus->GetTitle()) != "success") {
        std::cerr << "无法读取径迹准备事例。\n";
        return;
    }
    TotalZbinGrid grid;
    try {
        grid = LoadTotalZbinGrid(response);
    } catch (const std::exception& error) {
        std::cerr << "无法读取单电子 10 子 z 桶响应：" << error.what() << '\n';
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
        "真值 q_l=tier_avalanche_ne[l]；每层在 [tier_lower[l],tier_upper[l]] 取 100 个均匀中点 z_k，"
        "逐点折叠落格并取 iz=clamp(floor((z_k-tier_lower[l])/(tier_upper[l]-tier_lower[l])*nz_sub),"
        "0,nz_sub-1)，直接取 cell_grid_zbin A_zbin 的 (layer,iz) 原样列（空桶 cell_zbin_sparse 回退 "
        "global_zbin A_zbin 对应列）算术平均组装 A_track，用 Whiten(A_track,VwaveOLS).M "
        "做纯 OLS（j=1..27）；residual=q_reco-q_true；summary layer=-1 为总电荷。");
    TotalObservation input;
    TotalEvent outputFields;
    BindTotalObservation(*observations, input);
    TTree charges("charges", "逐径迹五层路径平均 cell_grid 10 子 z 桶无插值纯 OLS 重建电荷");
    BindTotalCharges(charges, input, outputFields);
    const int matrixRows = count > 0 ? static_cast<int>(count) : 1;
    TMatrixD truthMat(matrixRows, kLayers + 1);
    TMatrixD recoMat(matrixRows, kLayers + 1);
    int fallbackCount = 0;
    // ===== 3. 逐径迹构造层内子 z 桶平均 A_track 并求纯 OLS 电荷 =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        observations->GetEntry(entry);
        const TVectorD observedVec = BuildTotalObserved(*input.observed);
        RecordTotalTruth(input, entry, outputFields, truthMat);
        bool fallback = false;
        const TMatrixD aZbin = BuildSegZbinA(grid, input, fallback);
        outputFields.fallback = fallback ? 1 : 0;
        const TVectorD q = SolveTotalOls(aZbin, observedVec);
        RecordTotalReco(q, entry, outputFields, recoMat);
        charges.Fill();
        if (fallback)
            ++fallbackCount;
    }
    // ===== 4. 写 charges 树与逐层/总电荷 summary =====
    WriteTotalChargesAndSummary(
        data, charges, recoMat, truthMat, count, methodId, fallbackCount,
        "逐径迹路径平均 cell_grid 10 子 z 桶无插值纯 OLS 电荷统计；layer=-1 为总电荷");
    FinishTotalOutput(output, data, outputFile);
}
