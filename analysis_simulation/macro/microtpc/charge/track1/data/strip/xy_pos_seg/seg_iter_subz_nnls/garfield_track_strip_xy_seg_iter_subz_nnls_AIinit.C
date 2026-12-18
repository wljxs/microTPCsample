#include "../StripLayerSolver_AIinit.h"
#include "../StripSubZTemplate_AIinit.h"
#include "../TrackLineFit_AIinit.h"

#include <TTree.h>
#include <TNamed.h>
#include <TParameter.h>

#include <array>
#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace {
constexpr int kMaxStrips = 32;
}

// 输入约定：preparedFile 的 data/events 仅启用 event、x_wave/y_wave[nStrips][28]；
// data 含 pitch、n_strips、tierCenter；templateFile 的 data/template_status 为 success，
// data/global_{X,Y}/wave5ns 与 data/strip_subz_{X,Y} 为 5 ns 模板。
// 物理零真值读取：global NNLS 得初始直线；每轮两方向 Gauss-Seidel 沿当前直线做 20 点
// f_A 加权路径 NNLS（子 z 桶列 layer*10+iz），阻尼 0.5 更新直线，最多 10 轮；
// 最终直线再解路径输出层位置/电荷，track 取最终直线 z_ref=2.5 mm 处中点，
// 初值无效或未收敛计入 iter_unconverged_count。
void garfield_track_strip_xy_seg_iter_subz_nnls_AIinit(const char* preparedFile,
                                                       const char* templateFile,
                                                       const char* outputFile) {
    using namespace Track1StripSeg;
    TFile prepared(preparedFile, "READ");
    TFile templates(templateFile, "READ");
    const auto* templateStatus = templates.Get<TNamed>("data/template_status");
    auto* preparedEvents = prepared.Get<TTree>("data/events");
    const auto* pitchParam = prepared.Get<TParameter<double>>("data/pitch");
    const auto* stripParam = prepared.Get<TParameter<int>>("data/n_strips");
    const auto* centerVec = prepared.Get<TVectorD>("data/tierCenter");
    if (prepared.IsZombie() || templates.IsZombie() || !templateStatus || !preparedEvents ||
        !pitchParam || !stripParam || !centerVec ||
        TString(templateStatus->GetTitle()) != "success") {
        std::cerr << "无法读取径迹准备事例、层中心或子 z 模板文件。\n";
        return;
    }
    const double pitch = pitchParam->GetVal();
    const int nStrips = stripParam->GetVal();
    double layerZ[kNLayers]{};
    for (int layer = 0; layer < kNLayers; ++layer)
        layerZ[layer] = (*centerVec)(layer);
    std::array<TMatrixD, 2> globalA27;
    std::array<StripSubZTemplate, 2> tables;
    try {
        globalA27[0].ResizeTo(kSignalSamples, kNLayers);
        globalA27[1].ResizeTo(kSignalSamples, kNLayers);
        globalA27[0] = LoadGlobalTemplate25ns(templates, "X");
        globalA27[1] = LoadGlobalTemplate25ns(templates, "Y");
        tables[0] = LoadStripSubZTemplate(templates, "X");
        tables[1] = LoadStripSubZTemplate(templates, "Y");
    } catch (const std::exception& error) {
        std::cerr << "无法读取 5 ns 子 z 模板：" << error.what() << '\n';
        return;
    }
    preparedEvents->SetBranchStatus("*", 0);
    for (const char* name : {"event", "x_wave", "y_wave"})
        preparedEvents->SetBranchStatus(name, 1);
    int event = 0;
    double xWave[kMaxStrips][kNSamples]{};
    double yWave[kMaxStrips][kNSamples]{};
    preparedEvents->SetBranchAddress("event", &event);
    preparedEvents->SetBranchAddress("x_wave", &xWave[0][0]);
    preparedEvents->SetBranchAddress("y_wave", &yWave[0][0]);
    const Long64_t count = preparedEvents->GetEntries();
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建 seg_iter_subz_nnls 输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("solve_status", "failed").Write();
    TNamed("method_name", "seg_iter_subz_nnls").Write();
    TNamed("prepared_file", preparedFile).Write();
    TNamed("template_file", templateFile).Write();
    TNamed("definition",
           "零真值读取：global NNLS 得初始直线后，沿当前直线做 20 点 f_A=1-|Δu|/0.40 加权"
           "路径 NNLS（5 ns 子 z 桶模板 iz=clamp(floor((z-lower)/(upper-lower)*10),0,9)，"
           "列 layer*10+iz），按两方向 Gauss-Seidel、阻尼 0.5、最多 10 轮更新；最终直线"
           "再解路径输出层位置/电荷，track 取最终直线 z_ref=2.5 mm 处中点，"
           "初值无效或未收敛事例计入 iter_unconverged_count。")
        .Write();
    TTree events("events", "逐事例 seg_iter_subz_nnls 单读出条层位置、电荷与径迹 z=2.5 mm 位置");
    LayerRecoResult result[2]{};
    double trackMid[2]{};
    events.Branch("event", &event);
    events.Branch("x_layer_mm", result[0].pos, "x_layer_mm[5]/D");
    events.Branch("y_layer_mm", result[1].pos, "y_layer_mm[5]/D");
    events.Branch("x_charge_layer", result[0].charge, "x_charge_layer[5]/D");
    events.Branch("y_charge_layer", result[1].charge, "y_charge_layer[5]/D");
    events.Branch("x_track_mm", &trackMid[0]);
    events.Branch("y_track_mm", &trackMid[1]);
    Long64_t iterUnconvergedCount = 0;
    for (Long64_t entry = 0; entry < count; ++entry) {
        preparedEvents->GetEntry(entry);
        const auto solved = SolveIterativePathNNLS(
            tables.data(), globalA27.data(), layerZ, xWave, yWave, nStrips, pitch);
        if (!solved.converged)
            ++iterUnconvergedCount;
        for (int direction = 0; direction < 2; ++direction) {
            result[direction] = solved.result[direction];
            trackMid[direction] = solved.trackMid[direction];
        }
        events.Fill();
    }
    events.Write();
    data->cd();
    TParameter<Long64_t>("count", count).Write();
    TParameter<int>("has_layers", 1).Write();
    TParameter<int>("has_charge", 1).Write();
    TParameter<Long64_t>("iter_unconverged_count", iterUnconvergedCount).Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存 seg_iter_subz_nnls 输出：" << outputFile << '\n';
        return;
    }
    data->cd();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
}
