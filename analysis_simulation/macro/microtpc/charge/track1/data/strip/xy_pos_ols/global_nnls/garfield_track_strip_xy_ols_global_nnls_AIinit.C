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

// 输入：preparedFile 的 data/events 含 event、x_wave/y_wave[nStrips][28]；data 含 pitch（mm）、
// n_strips；templateFile 的 data/template_status=success，data/global_{X,Y}/wave5ns 为 140×5。
// 每方向对非零波形条用 A(27×5) 调 SolveNNLSLawHanson 解五层非负电荷；层/条位置为条中心按
// max(q,0) 的 clipped 质心；分母<=1e-12 写 quiet_NaN()，输出 data 元数据与 7 Branch events。
void garfield_track_strip_xy_ols_global_nnls_AIinit(const char* preparedFile,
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
    std::array<TMatrixD, 2> globalA27;
    try {
        globalA27[0].ResizeTo(kSignalSamples, kNLayers);
        globalA27[1].ResizeTo(kSignalSamples, kNLayers);
        globalA27[0] = LoadGlobalA25ns(templates, "X");
        globalA27[1] = LoadGlobalA25ns(templates, "Y");
    } catch (const std::exception& error) {
        std::cerr << "无法读取全局 5 ns 模板：" << error.what() << '\n';
        return;
    }
    int event = 0;
    double xWave[kMaxStrips][kNSamples]{};
    double yWave[kMaxStrips][kNSamples]{};
    BindNormalWaveInputs(*preparedEvents, event, xWave, yWave);
    const Long64_t count = preparedEvents->GetEntries();
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建 global_nnls 输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    BeginNormalChargeMethodData(
        data, "global_nnls", preparedFile, templateFile,
        "每条非零波形条取 j=1..27，用 SimAnalysis::SolveNNLSLawHanson(w_s[1..27], "
        "A_global[1..27]) 解五层非负电荷 q_s>=0；层电荷 Q_l=Σ_s q_s(l)；层位置 u_l 为条中心 "
        "(s+0.5)*pitch 按 max(q_s(l),0) 的 clipped 质心；track 为条中心按 "
        "max(Σ_l q_s(l),0) 的质心；分母<=1e-12 写 quiet_NaN()。");
    TTree events("events", "逐事例 global_nnls 单读出条位置与五层电荷");
    NormalTrackReco reco[2];
    BindNormalEventBranches(events, event, reco);
    for (Long64_t entry = 0; entry < count; ++entry) {
        preparedEvents->GetEntry(entry);
        reco[0] = SolveGlobalNnls(globalA27[0], xWave, nStrips, pitch);
        reco[1] = SolveGlobalNnls(globalA27[1], yWave, nStrips, pitch);
        events.Fill();
    }
    events.Write();
    if (!WriteNormalMethodTail(output, data, "global_nnls", outputFile, count))
        return;
}
