#include "../TrackTotalSolver_AIinit.h"

#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TTree.h>
#include <TVectorD.h>

#include <filesystem>
#include <iostream>

// 输入约定：preparedFile 的 data/observations 含 event、tier_avalanche_ne[5]、kx、bx、ky、by、
// track_mid_x、track_mid_y、observed（28 点 X 总波形），data/tierCenter 存 5 层中心深度（mm）；
// responseFile 为只读单电子 templates_uniform 4×5 response.root，含 data/cell_grid 的 nx、ny、
// x_edges、y_edges、cell_sparse、cell_<ix>_<iy>/{A,M}。本宏取每层 tierCenter 落格 A 第 l 列组装 A_track。
// 输出 data/method_name、data/prepared_file、data/response_file、data/charges、data/summary（6 行）、
// data/solve_status。
void garfield_track_xy_ols_mid_cell_AIinit(const char* preparedFile, const char* responseFile,
                                            const char* outputFile) {
    using namespace TrackTotalOls;
    const int methodId = 1;
    const char* methodName = "mid_cell_ols";
    // ===== 1. 读取准备事例、层中心与只读单电子 cell_grid 响应 =====
    TFile prepared(preparedFile, "READ");
    TFile response(responseFile, "READ");
    const auto* prepareStatus = prepared.Get<TNamed>("data/prepare_status");
    auto* observations = prepared.Get<TTree>("data/observations");
    const auto* tierCenter = prepared.Get<TVectorD>("data/tierCenter");
    if (prepared.IsZombie() || response.IsZombie() || !prepareStatus || !observations || !tierCenter ||
        tierCenter->GetNoElements() != kLayers ||
        TString(prepareStatus->GetTitle()) != "success") {
        std::cerr << "无法读取径迹准备事例或层中心。\n";
        return;
    }
    TotalCellGrid grid;
    try {
        grid = LoadTotalCellGrid(response);
    } catch (const std::exception& error) {
        std::cerr << "无法读取单电子 cell_grid 响应：" << error.what() << '\n';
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
        "真值 q_l=tier_avalanche_ne[l]；每层取 tierCenter[l] 的 (x,y)，周期折叠落格后取 cell_grid "
        "A 第 l 列组装 A_track，用 Whiten(A_track,VwaveOLS).M 做纯 OLS（j=1..27）；"
        "residual=q_reco-q_true；summary layer=-1 为总电荷。");
    TotalObservation input;
    TotalEvent outputFields;
    BindTotalObservation(*observations, input);
    TTree charges("charges", "逐径迹五层中心单点 cell_grid 纯 OLS 重建电荷");
    BindTotalCharges(charges, input, outputFields);
    const int matrixRows = count > 0 ? static_cast<int>(count) : 1;
    TMatrixD truthMat(matrixRows, kLayers + 1);
    TMatrixD recoMat(matrixRows, kLayers + 1);
    int fallbackCount = 0;
    // ===== 3. 逐径迹构造层中心单点 A_track 并求纯 OLS 电荷 =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        observations->GetEntry(entry);
        const TVectorD observedVec = BuildTotalObserved(*input.observed);
        RecordTotalTruth(input, entry, outputFields, truthMat);
        // 【定义】aMid 第 l 列为第 l 层 tierCenter 处落格 A 的第 l 列，行 j 为采样时刻。
        TMatrixD aMid(kSamples, kLayers);
        bool fallback = false;
        for (int layer = 0; layer < kLayers; ++layer) {
            const double zMid = (*tierCenter)(layer);
            const double xMid = input.kx * zMid + input.bx;
            const double yMid = input.ky * zMid + input.by;
            const TotalCellPoint point = LocateTotalCell(grid, xMid, yMid);
            if (grid.cellSparse[point.ix][point.iy] > 0.5)
                fallback = true;
            for (int sample = 0; sample < kSamples; ++sample)
                aMid(sample, layer) = grid.cellA[point.ix][point.iy](sample, layer);
        }
        outputFields.fallback = fallback ? 1 : 0;
        const TVectorD q = SolveTotalOls(aMid, observedVec);
        RecordTotalReco(q, entry, outputFields, recoMat);
        charges.Fill();
        if (fallback)
            ++fallbackCount;
    }
    // ===== 4. 写 charges 树与逐层/总电荷 summary =====
    WriteTotalChargesAndSummary(data, charges, recoMat, truthMat, count, methodId, fallbackCount,
                                "逐径迹中心单点 cell_grid 纯 OLS 电荷统计；layer=-1 为总电荷");
    FinishTotalOutput(output, data, outputFile);
}
