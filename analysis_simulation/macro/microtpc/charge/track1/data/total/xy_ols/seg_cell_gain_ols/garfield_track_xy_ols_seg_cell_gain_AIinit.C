#include "../TrackTotalSolver_AIinit.h"

#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TTree.h>
#include <TVectorD.h>

#include <filesystem>
#include <iostream>

// 输入约定：preparedFile 的 data/observations 含 event、tier_avalanche_ne[5]、kx、bx、ky、by、
// track_mid_x、track_mid_y、observed（28 点 X 总波形），data/{tierLower,tierUpper} 存 5 层 z 边界（mm）；
// responseFile 为只读单电子 templates_uniform 4×5 response.root，含 data/global_ols/A 与
// data/cell_grid 的 nx、ny、x_edges、y_edges、cell_sparse、cell_gain。本宏在每层取 100 个均匀中点平均增益。
// 输出 data/method_name、data/prepared_file、data/response_file、data/charges、data/summary（6 行）、
// data/solve_status。
void garfield_track_xy_ols_seg_cell_gain_AIinit(const char* preparedFile, const char* responseFile,
                                                const char* outputFile) {
    using namespace TrackTotalOls;
    const int methodId = 3;
    const char* methodName = "seg_cell_gain_ols";
    // ===== 1. 读取准备事例、层边界与只读单电子 cell_grid 响应 =====
    TFile prepared(preparedFile, "READ");
    TFile response(responseFile, "READ");
    const auto* prepareStatus = prepared.Get<TNamed>("data/prepare_status");
    auto* observations = prepared.Get<TTree>("data/observations");
    const auto* tierLower = prepared.Get<TVectorD>("data/tierLower");
    const auto* tierUpper = prepared.Get<TVectorD>("data/tierUpper");
    if (prepared.IsZombie() || response.IsZombie() || !prepareStatus || !observations || !tierLower ||
        !tierUpper || tierLower->GetNoElements() != kLayers ||
        tierUpper->GetNoElements() != kLayers ||
        TString(prepareStatus->GetTitle()) != "success") {
        std::cerr << "无法读取径迹准备事例或层边界。\n";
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
        "真值 q_l=tier_avalanche_ne[l]；每层在 [tierLower[l],tierUpper[l]] 取 100 个均匀中点折叠落格，"
        "平均 cell_gain 得 gbar_l，A_gain[:,l]=gbar_l*A_global[:,l]，用 Whiten(A_gain,VwaveOLS).M "
        "做纯 OLS（j=1..27）；residual=q_reco-q_true；summary layer=-1 为总电荷。");
    TotalObservation input;
    TotalEvent outputFields;
    BindTotalObservation(*observations, input);
    TTree charges("charges", "逐径迹五层路径增益平均 cell_grid 纯 OLS 重建电荷");
    BindTotalCharges(charges, input, outputFields);
    const int matrixRows = count > 0 ? static_cast<int>(count) : 1;
    TMatrixD truthMat(matrixRows, kLayers + 1);
    TMatrixD recoMat(matrixRows, kLayers + 1);
    int fallbackCount = 0;
    // ===== 3. 逐径迹构造层内路径增益平均 A_track 并求纯 OLS 电荷 =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        observations->GetEntry(entry);
        const TVectorD observedVec = BuildTotalObserved(*input.observed);
        RecordTotalTruth(input, entry, outputFields, truthMat);
        // 【定义】aGain 第 l 列为 100 点平均 cell_gain 乘 A_global 第 l 列，行 j 为采样时刻。
        TMatrixD aGain(kSamples, kLayers);
        bool fallback = false;
        for (int layer = 0; layer < kLayers; ++layer) {
            const double zLow = (*tierLower)(layer);
            const double zHigh = (*tierUpper)(layer);
            double firstGain = 0.;
            double gainDelta = 0.;
            for (int step = 0; step < kSegments; ++step) {
                const double z = zLow + (step + 0.5) / kSegments * (zHigh - zLow);
                const double x = input.kx * z + input.bx;
                const double y = input.ky * z + input.by;
                const TotalCellPoint point = LocateTotalCell(grid, x, y);
                if (grid.cellSparse[point.ix][point.iy] > 0.5)
                    fallback = true;
                const double gain = grid.cellGain[point.ix][point.iy];
                if (step == 0) {
                    firstGain = gain;
                    continue;
                }
                gainDelta += gain - firstGain;
            }
            const double gBar = firstGain + gainDelta / kSegments;
            for (int sample = 0; sample < kSamples; ++sample)
                aGain(sample, layer) = gBar * grid.globalA(sample, layer);
        }
        outputFields.fallback = fallback ? 1 : 0;
        const TVectorD q = SolveTotalOls(aGain, observedVec);
        RecordTotalReco(q, entry, outputFields, recoMat);
        charges.Fill();
        if (fallback)
            ++fallbackCount;
    }
    // ===== 4. 写 charges 树与逐层/总电荷 summary =====
    WriteTotalChargesAndSummary(data, charges, recoMat, truthMat, count, methodId, fallbackCount,
                                "逐径迹路径增益平均 cell_grid 纯 OLS 电荷统计；layer=-1 为总电荷");
    FinishTotalOutput(output, data, outputFile);
}
