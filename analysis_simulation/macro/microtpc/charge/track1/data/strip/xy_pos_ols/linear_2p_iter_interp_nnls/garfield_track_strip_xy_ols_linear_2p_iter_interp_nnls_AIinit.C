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

// 输入：preparedFile 的 data/events 仅启用 event、x_wave/y_wave[nStrips][28]（不读真值分支）；
// data 含 pitch（mm）、n_strips；templateFile 的 data/template_status=success，含 global_{X,Y}
// 与 strip_layer_{X,Y} 的 140×5 5 ns 模板。
// 盲迭代 NNLS（Δu 线性插值）：global A 初值，每次按估计位置选条对 A_interp 解五层非负电荷；
// 阻尼 alpha=0.5、最多 10 次、步长阈值 0.0005 mm；输出 data 元数据与 7 Branch events。
void garfield_track_strip_xy_ols_linear_2p_iter_interp_nnls_AIinit(const char* preparedFile,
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
    std::array<StripNormalTemplate, 2> grids;
    try {
        globalA27[0].ResizeTo(kSignalSamples, kNLayers);
        globalA27[1].ResizeTo(kSignalSamples, kNLayers);
        globalA27[0] = LoadGlobalA25ns(templates, "X");
        globalA27[1] = LoadGlobalA25ns(templates, "Y");
        grids[0] = LoadStripLayerA25ns(templates, "X");
        grids[1] = LoadStripLayerA25ns(templates, "Y");
    } catch (const std::exception& error) {
        std::cerr << "无法读取 global/linear_2p 5 ns 模板：" << error.what() << '\n';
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
        std::cerr << "无法创建 linear_2p_iter_interp_nnls 输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    BeginNormalChargeMethodData(
        data, "linear_2p_iter_interp_nnls", preparedFile, templateFile,
        "盲迭代 NNLS（Δu 线性插值，阻尼 alpha=0.5，最多 10 次，步长阈值 0.0005 mm）："
        "初值为 global_nnls 定义的 track（仅用非零波形条与 global A[1..27]）；"
        "按 |u_est-u_s|<0.40 选条，空则取最近单条；正交 v_est 周期折叠后由 v_edges 确定 iv；"
        "Δu=u_est-u_s 在 du_edges 格中心间线性插值同 iv 相邻格 A[1..27]，超出端点钳到端格；"
        "对 j=1..27 波形与 A_interp[1..27] 用 SolveNNLSLawHanson 解五层非负电荷；候选 track 按 "
        "max(Σ_l q_s(l),0) 加权条中心；max(step_X,step_Y)<0.0005 mm 或达 10 次后停止并在最终"
        "估计处重新选条求解；层电荷 Q_l=Σ_s q_s(l)，层位置与 track 为条中心 clipped 质心；"
        "分母<=1e-12 写 quiet_NaN()；iter_unconverged_count 计最后一步 "
        "max(step_X,step_Y)>=0.0005 mm 的事例数。");
    TTree events("events", "逐事例 linear_2p 插值 NNLS 盲迭代单读出条位置与五层电荷");
    NormalIterReco iteration;
    BindNormalEventBranches(events, event, iteration.result);
    Long64_t iterUnconvergedCount = 0;
    for (Long64_t entry = 0; entry < count; ++entry) {
        preparedEvents->GetEntry(entry);
        iteration = SolveIterInterpNnls(globalA27.data(), grids.data(), xWave, yWave, nStrips,
                                        pitch);
        if (iteration.unconverged)
            ++iterUnconvergedCount;
        events.Fill();
    }
    events.Write();
    if (!WriteNormalIterTail(output, data, "linear_2p_iter_interp_nnls", outputFile, count,
                             iterUnconvergedCount))
        return;
}
