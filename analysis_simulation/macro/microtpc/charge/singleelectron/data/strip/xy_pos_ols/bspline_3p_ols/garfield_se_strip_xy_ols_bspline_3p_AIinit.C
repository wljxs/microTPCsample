#include "../SeStripSolver_AIinit.h"

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>

// 输入：preparedFile 的 data/validation；responseFile 的 data/bspline_3p_X/Y（du_edges、v_edges、
// cell_sparse、cell_<iu>_<iv>/{A,M}）与 data/global_ols_X/Y 回退矩阵。
// 本宏对每事例在每个方向按真实初始位置 x0/y0 查正交格与 Δu 格，仅使用 |Δu|<0.60 的参考条
// s=1..3 的格 M 解五层电荷；空/稀疏格回退 global M/A。位置用真发射层 q_s 做 signed/clipped 质心；
// 同时汇总 Emit/Crosstalk/Total 电荷误差与参与条相对波形残差 RMS（仅 j=1..27）。
void garfield_se_strip_xy_ols_bspline_3p_AIinit(const char* preparedFile, const char* responseFile,
                                                 const char* outputFile) {
    using namespace SeStrip;
    TFile prepared(preparedFile, "READ");
    TFile response(responseFile, "READ");
    const auto* prepareStatus = prepared.Get<TNamed>("data/prepare_status");
    const auto* responseStatus = response.Get<TNamed>("data/response_status");
    auto* validation = prepared.Get<TTree>("data/validation");
    if (prepared.IsZombie() || response.IsZombie() || !prepareStatus || !responseStatus ||
        !validation || TString(prepareStatus->GetTitle()) != "success" ||
        TString(responseStatus->GetTitle()) != "success") {
        std::cerr << "无法读取准备事例或 bspline_3p 响应：" << responseFile << '\n';
        return;
    }
    SeGlobalModel models[2];
    SeStripGrid grids[2];
    try {
        models[0] = LoadSeGlobalModel(response, "X");
        models[1] = LoadSeGlobalModel(response, "Y");
        grids[0] = LoadSeStripGrid(response, "bspline_3p_X");
        grids[1] = LoadSeStripGrid(response, "bspline_3p_Y");
    } catch (const std::exception& error) {
        std::cerr << "无法读取 bspline_3p 响应表：" << error.what() << '\n';
        return;
    }
    SeValidationEvent input;
    BindSeValidationEvent(*validation, input);
    const Long64_t count = validation->GetEntries();
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建 bspline_3p_ols 输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    BeginSeMethodData(
        data, "bspline_3p_ols", preparedFile, responseFile,
        "按真实初始 x0/y0 折叠定位 2D bspline_3p 格（X: Δu=x0-x_s, v=y0；Y: Δu=y0-y_s, v=x0）；"
        "仅参考条 s=1..3 且 |Δu|<0.60 参与，取格 M 解五层电荷；cell_sparse>0.5 回退 global A/M。"
        "位置质心在真发射层用 signed q_s[layer] 或 clipped max(q_s,0)，分母阈值 1e-12；"
        "Emit=q[layer]-ne；Crosstalk 为四非发射层合并；Total=Σ_l q[l]-ne；"
        "相对波形残差 RMS 对参与且 ||w||>0 的条按 ||w_s-A q_s||/||w_s||（j=1..27）平方平均开根。");
    SeEventResult outputFields;
    TTree results("events", "逐验证事例 bspline_3p_ols 五层单读出条位置与电荷");
    BindSeEventResultBranches(results, input, outputFields, true, true);
    SeValidationStats stats;
    // ===== 1. 逐验证事例按 |Δu| 选条查格解五层电荷并求质心、电荷与波形残差 =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        validation->GetEntry(entry);
        const double (*waves[2])[kSamples] = {input.xWave, input.yWave};
        SeStripReco reco[2];
        for (int direction = 0; direction < 2; ++direction) {
            const SeStripGrid& grid = grids[direction];
            const double duMin = grid.duEdges(0);
            const double duMax = grid.duEdges(grid.nu);
            const double duHalf = 0.5 * (duMax - duMin);
            const double vMin = grid.vEdges(0);
            const double vMax = grid.vEdges(grid.nv);
            const double u0 = direction == 0 ? input.x0 : input.y0;
            const double v0 = direction == 0 ? input.y0 : input.x0;
            const int iv = std::clamp(
                static_cast<int>(std::floor((v0 - vMin) / (vMax - vMin) * grid.nv)),
                0, grid.nv - 1);
            SeCentroidAccumulator accumulator;
            bool fallback = false;
            for (int reference = 0; reference < 3; ++reference) {
                const int strip = 1 + reference;
                const double center = (strip + 0.5) * kPitchMm;
                const double deltaU = u0 - center;
                if (!(std::abs(deltaU) < duHalf))
                    continue;
                const int iu = std::clamp(
                    static_cast<int>(std::floor((deltaU - duMin) / (duMax - duMin) * grid.nu)),
                    0, grid.nu - 1);
                const bool sparse = grid.cellSparse[iu][iv] > 0.5;
                if (sparse)
                    fallback = true;
                const TMatrixD& matrixA = sparse ? models[direction].A : grid.cellA[iu][iv];
                const TMatrixD& matrixM = sparse ? models[direction].M : grid.cellM[iu][iv];
                const SeStripFit fit = SolveSeStrip(matrixM, matrixA, waves[direction][strip]);
                CollectSeStrip(stats, direction, accumulator, fit, input.layer, center);
            }
            reco[direction] = accumulator.Finish(fallback);
        }
        RecordSeEvent(stats, input, reco, true);
        UpdateSeEventResult(outputFields, reco, true);
        results.Fill();
    }
    results.Write();
    data->cd();
    // ===== 2. 写位置、五层电荷与波形残差统计 =====
    WriteSePositionSummary(data, "bspline_3p_ols", stats);
    WriteSeChargeSummary(data, "bspline_3p_ols", stats);
    WriteSeFitSummary(data, "bspline_3p_ols", stats);
    WriteSeMethodTail(output, data, "bspline_3p_ols", outputFile, count, 1,
                      stats.fallbackEventCount[0], stats.fallbackEventCount[1]);
}
