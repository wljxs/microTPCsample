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
// responseFile 为单电子 4×5 response.root，含 data/cell_grid/{nx,ny,x_edges,y_edges,cell_sparse}、
// data/global_zmid5ns_cubic/{A5ns(140×5),dt_dz[5],tier_center[5]} 与
// data/cell_grid_zmid5ns_cubic/cell_<ix>_<iy>/A5ns(140×5)。
// 本宏预计算全局及各格 140 点模板的自然三次样条二阶导；在每层 100 个均匀中点路径上，
// 按 Δt_k=(z_k-tier_center[l])*dt_dz[l] 在 s=5j-Δt_k/5.0（越界取 0）求值平均组装 A_track。
// 输出 data/method_name、data/prepared_file、data/response_file、data/charges、data/summary（6 行）、
// data/solve_status。
void garfield_track_xy_ols_seg_cell_zcubic_AIinit(const char* preparedFile, const char* responseFile,
                                                  const char* outputFile) {
    using namespace TrackTotalOls;
    const int methodId = 4;
    const char* methodName = "seg_cell_zcubic_ols";
    // ===== 1. 读取准备事例、层边界与单电子 5ns 自然三次样条层中点响应 =====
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
    TotalZcubicGrid grid;
    try {
        grid = LoadTotalZcubicGrid(response);
    } catch (const std::exception& error) {
        std::cerr << "无法读取单电子 5ns 三次样条 z 响应：" << error.what() << '\n';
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
        "真值 q_l=tier_avalanche_ne[l]；每层在 [tierLower[l],tierUpper[l]] 取 100 个均匀中点 z_k，"
        "逐点折叠落格取 cell_grid_zmid5ns_cubic A5ns 第 l 列（稀疏格回退 global_zmid5ns_cubic A5ns），"
        "按 Δt_k=(z_k-tier_center[l])*dt_dz[l] 在 s=5j-Δt_k/5.0 处自然三次样条求值"
        "（0<=s<=139，s==139 取末点，否则 0）后算术平均组装 A_track，"
        "用 Whiten(A_track,VwaveOLS).M 做纯 OLS（j=1..27）；"
        "residual=q_reco-q_true；summary layer=-1 为总电荷。");
    TotalObservation input;
    TotalEvent outputFields;
    BindTotalObservation(*observations, input);
    TTree charges("charges", "逐径迹五层路径平均 cell_grid 5ns 自然三次样条 z 时移纯 OLS 重建电荷");
    BindTotalCharges(charges, input, outputFields);
    const int matrixRows = count > 0 ? static_cast<int>(count) : 1;
    TMatrixD truthMat(matrixRows, kLayers + 1);
    TMatrixD recoMat(matrixRows, kLayers + 1);
    int fallbackCount = 0;
    // ===== 3. 逐径迹构造层内 z 时刻路径平均 A_track 并求纯 OLS 电荷 =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        observations->GetEntry(entry);
        const TVectorD observedVec = BuildTotalObserved(*input.observed);
        RecordTotalTruth(input, entry, outputFields, truthMat);
        bool fallback = false;
        const TMatrixD aCubic = BuildSegZcubicA(grid, *tierLower, *tierUpper, input, fallback);
        outputFields.fallback = fallback ? 1 : 0;
        const TVectorD q = SolveTotalOls(aCubic, observedVec);
        RecordTotalReco(q, entry, outputFields, recoMat);
        charges.Fill();
        if (fallback)
            ++fallbackCount;
    }
    // ===== 4. 写 charges 树与逐层/总电荷 summary =====
    WriteTotalChargesAndSummary(
        data, charges, recoMat, truthMat, count, methodId, fallbackCount,
        "逐径迹路径平均 cell_grid 5ns 自然三次样条 z 时移纯 OLS 电荷统计；layer=-1 为总电荷");
    FinishTotalOutput(output, data, outputFile);
}
