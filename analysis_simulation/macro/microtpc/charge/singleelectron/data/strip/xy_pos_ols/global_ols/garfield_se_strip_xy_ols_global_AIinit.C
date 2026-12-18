#include "../SeStripSolver_AIinit.h"

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>

#include <filesystem>
#include <iostream>

// 输入：preparedFile 的 data/validation 含 event、layer、ne、x0、y0、xe1、ye1、x_wave、y_wave；
// responseFile 的 data/global_ols_X/Y 各含固定中心物理条 s=2 的 A(28×5) 与 M(5×28)。
// 本宏对五根物理条均用对应方向全局 M 解五层电荷，再以 q_s[layer]（signed/clipped）做质心；
// 同时汇总 Emit=q[layer]-ne、Crosstalk=四个非发射层 q 合并、Total=Σ_l q[l]-ne（单位 e），
// 以及参与重建读出条的相对波形残差 RMS（仅 j=1..27，||w_s-A q_s||/||w_s||）。
void garfield_se_strip_xy_ols_global_AIinit(const char* preparedFile, const char* responseFile,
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
        std::cerr << "无法读取准备事例或全局中心条响应。\n";
        return;
    }
    SeGlobalModel models[2];
    try {
        models[0] = LoadSeGlobalModel(response, "X");
        models[1] = LoadSeGlobalModel(response, "Y");
    } catch (const std::exception& error) {
        std::cerr << "无法读取全局中心条 A/M 矩阵：" << error.what() << '\n';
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
        std::cerr << "无法创建 global_ols 输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    BeginSeMethodData(
        data, "global_ols", preparedFile, responseFile,
        "五根物理条 s=0..4 均用全局中心条 s=2 的 M_global 解五层电荷 q_s；"
        "位置质心在真发射层用 q_s[layer]（signed）或 max(q_s,0)（clipped），"
        "signed 在 |Σq|<=1e-12、clipped 在 Σmax(q,0)<=1e-12 时无效并排除统计；"
        "Emit=q[layer]-ne；Crosstalk 为四个非发射层 q 合并；Total=Σ_l q[l]-ne；"
        "相对波形残差 RMS 为验证集全部参与重建且 ||w||>0 的物理条 "
        "sqrt(mean((||w_s-A q_s||/||w_s||)²))，范数仅取 j=1..27。");
    SeEventResult outputFields;
    TTree results("events", "逐验证事例 global_ols 五层单读出条位置与电荷");
    BindSeEventResultBranches(results, input, outputFields, false, true);
    SeValidationStats stats;
    // ===== 1. 逐验证事例解五根物理条的五层电荷并求质心、电荷与波形残差 =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        validation->GetEntry(entry);
        const double (*waves[2])[kSamples] = {input.xWave, input.yWave};
        SeStripReco reco[2];
        for (int direction = 0; direction < 2; ++direction) {
            SeCentroidAccumulator accumulator;
            for (int strip = 0; strip < kStrips; ++strip) {
                if (!IsNonzeroWave(waves[direction][strip]))
                    continue;
                const SeStripFit fit = SolveSeStrip(models[direction].M, models[direction].A,
                                                    waves[direction][strip]);
                CollectSeStrip(stats, direction, accumulator, fit, input.layer,
                               (strip + 0.5) * kPitchMm);
            }
            reco[direction] = accumulator.Finish(false);
        }
        RecordSeEvent(stats, input, reco, true);
        UpdateSeEventResult(outputFields, reco, true);
        results.Fill();
    }
    results.Write();
    data->cd();
    // ===== 2. 写位置、五层电荷与波形残差统计 =====
    WriteSePositionSummary(data, "global_ols", stats);
    WriteSeChargeSummary(data, "global_ols", stats);
    WriteSeFitSummary(data, "global_ols", stats);
    WriteSeMethodTail(output, data, "global_ols", outputFile, count, 1, 0, 0);
}
