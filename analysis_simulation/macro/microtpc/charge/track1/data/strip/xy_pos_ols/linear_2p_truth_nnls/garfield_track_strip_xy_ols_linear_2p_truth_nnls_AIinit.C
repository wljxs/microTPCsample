#include "../StripNormalSolver_AIinit.h"

#include <TDirectory.h>
#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>

#include <array>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <vector>

// 输入：preparedFile 的 data/events 含 event、track_x0、track_y0、x_wave/y_wave[nStrips][28]；
// data 含 pitch（mm）、n_strips；templateFile 的 data/template_status=success，data/strip_layer_{X,Y}
// 含 du/v 边界与 140×5 cell/wave5ns。
// 按真值 u_true/v_true 选 |Δu|<duHalf 的条并折叠查格 A(27×5) 做 NNLS 解非负电荷；层/条位置为
// 条中心 clipped 质心；分母<=1e-12 写 quiet_NaN()，输出 data 元数据与 7 Branch events。
void garfield_track_strip_xy_ols_linear_2p_truth_nnls_AIinit(const char* preparedFile,
                                                            const char* templateFile,
                                                            const char* outputFile) {
    using namespace Track1StripOls;
    TFile prepared(preparedFile, "READ");
    TFile templates(templateFile, "READ");
    const auto* templateStatus = templates.Get<TNamed>("data/template_status");
    auto* preparedEvents = prepared.Get<TTree>("data/events");
    const auto* pitchParam = prepared.Get<TParameter<double>>("data/pitch");
    const auto* stripParam = prepared.Get<TParameter<int>>("data/n_strips");
    if (prepared.IsZombie() || templates.IsZombie() || !templateStatus || !preparedEvents ||
        !pitchParam || !stripParam || TString(templateStatus->GetTitle()) != "success") {
        std::cerr << "无法读取径迹准备事例或条模板文件：" << templateFile << '\n';
        return;
    }
    const double pitch = pitchParam->GetVal();
    const int nStrips = stripParam->GetVal();
    std::array<StripNormalTemplate, 2> grids;
    try {
        grids[0] = LoadStripLayerA25ns(templates, "X");
        grids[1] = LoadStripLayerA25ns(templates, "Y");
    } catch (const std::exception& error) {
        std::cerr << "无法读取 linear_2p 条层模板：" << error.what() << '\n';
        return;
    }
    int event = 0;
    double trackX0 = 0.;
    double trackY0 = 0.;
    double xWave[kMaxStrips][kNSamples]{};
    double yWave[kMaxStrips][kNSamples]{};
    BindNormalWaveInputs(*preparedEvents, event, xWave, yWave);
    BindNormalTruthInputs(*preparedEvents, trackX0, trackY0);
    const Long64_t count = preparedEvents->GetEntries();
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建 linear_2p_truth_nnls 输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    BeginNormalChargeMethodData(
        data, "linear_2p_truth_nnls", preparedFile, templateFile,
        "真值选条：X 用 u_true=track_x0、v_true=track_y0，Y 用 u_true=track_y0、"
        "v_true=track_x0；仅选 |u_true-u_s|<duHalf 的条（u_s=(s+0.5)*pitch mm）；"
        "正交坐标按 vPeriod=vMax-vMin 周期折叠后与 Δu 一起查 du_edges/v_edges 格（clamp）；"
        "对选中条取 j=1..27 段，用 SimAnalysis::SolveNNLSLawHanson(w_s[1..27], "
        "A_cell[1..27]) 解五层非负电荷 q_s>=0；层电荷 Q_l=Σ_s q_s(l)；层位置 u_l 为条中心按 "
        "max(q_s(l),0) 的 clipped 质心；track 为条中心按 max(Σ_l q_s(l),0) 的质心；"
        "分母<=1e-12 写 quiet_NaN()。");
    TTree events("events", "逐事例 linear_2p 真值选条单读出条位置与五层电荷");
    NormalTrackReco reco[2];
    BindNormalEventBranches(events, event, reco);
    for (Long64_t entry = 0; entry < count; ++entry) {
        preparedEvents->GetEntry(entry);
        const double uTrue[2] = {trackX0, trackY0};
        const double vTrue[2] = {trackY0, trackX0};
        for (int direction = 0; direction < 2; ++direction) {
            const StripNormalTemplate& grid = grids[direction];
            const double (*wave)[kNSamples] = direction == 0 ? xWave : yWave;
            const std::vector<int> strips =
                SelectTruthStrips(uTrue[direction], nStrips, pitch, NormalDuHalfMm(grid));
            reco[direction] = SolveHardCellNnls(grid, strips, uTrue[direction], vTrue[direction],
                                                wave, pitch);
        }
        events.Fill();
    }
    events.Write();
    if (!WriteNormalMethodTail(output, data, "linear_2p_truth_nnls", outputFile, count))
        return;
}
