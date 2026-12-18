#include "../SeStripSolver_AIinit.h"

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>

#include <filesystem>
#include <iostream>

// 输入：preparedFile 的 data/validation 含 event、layer、ne、x0、y0、xe1、ye1、x_wave[5][28]、
// y_wave[5][28]。本宏为 area_centroid 基线：每根物理条 s=0..4 对 j=1..27 求和得面积权重
// q_s，条中心 (s+0.5)*0.40 mm；signed 用全部 q_s，clipped 将负 q_s 截零；
// |denom|<=1e-12（clipped 为 denom<=1e-12）记无效不纳入统计。位置误差统一 μm。
void garfield_se_strip_xy_ols_area_centroid_AIinit(const char* preparedFile, const char* outputFile) {
    using namespace SeStrip;
    TFile prepared(preparedFile, "READ");
    const auto* prepareStatus = prepared.Get<TNamed>("data/prepare_status");
    auto* validation = prepared.Get<TTree>("data/validation");
    if (prepared.IsZombie() || !prepareStatus || !validation ||
        TString(prepareStatus->GetTitle()) != "success") {
        std::cerr << "无法读取单电子单读出条验证事例：" << preparedFile << '\n';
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
        std::cerr << "无法创建 area_centroid 输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    BeginSeMethodData(
        data, "area_centroid", preparedFile, nullptr,
        "物理条 s=0..4 中心 (s+0.5)*0.40 mm；q_s=Σ_{j=1..27} wave_s[j]；"
        "signed 质心 x_hat=Σ q_s*x_s/Σ q_s；clipped 将负 q_s 截零；"
        "signed 在 |Σq_s|<=1e-12、clipped 在 Σmax(q_s,0)<=1e-12 时无效并排除统计；"
        "x0/y0 为逐层与总计初始位置真值，xe1/ye1 为总计终点位置真值；位置残差单位 μm。");
    SeEventResult outputFields;
    TTree results("events", "逐验证事例 area_centroid 位置重建");
    BindSeEventResultBranches(results, input, outputFields, false, false);
    SeValidationStats stats;
    // ===== 1. 逐验证事例计算 X/Y signed 与 clipped 面积质心 =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        validation->GetEntry(entry);
        const double (*waves[2])[kSamples] = {input.xWave, input.yWave};
        SeStripReco reco[2];
        for (int direction = 0; direction < 2; ++direction) {
            SeCentroidAccumulator accumulator;
            for (int strip = 0; strip < kStrips; ++strip) {
                double area = 0.;
                for (int sample = 1; sample < kSamples; ++sample)
                    area += waves[direction][strip][sample];
                accumulator.AddWeight(area, (strip + 0.5) * kPitchMm);
            }
            reco[direction] = accumulator.Finish(false);
        }
        RecordSeEvent(stats, input, reco, false);
        UpdateSeEventResult(outputFields, reco, false);
        results.Fill();
    }
    results.Write();
    data->cd();
    // ===== 2. 写 X/Y、signed/clipped、逐层与总计位置统计 =====
    WriteSePositionSummary(data, "area_centroid", stats);
    WriteSeMethodTail(output, data, "area_centroid", outputFile, count, 0, 0, 0);
}
