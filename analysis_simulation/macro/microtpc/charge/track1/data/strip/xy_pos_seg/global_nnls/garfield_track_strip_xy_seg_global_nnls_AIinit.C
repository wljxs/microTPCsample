#include "../StripLayerTemplate_AIinit.h"
#include "../StripLayerSolver_AIinit.h"
#include "../TrackLineFit_AIinit.h"

#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TVectorD.h>

#include <array>
#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace {
constexpr int kMaxStrips = 32;
}

// 输入约定：preparedFile 的 data/events 含 event、x_wave/y_wave[nStrips][28]，
// data 含 pitch、n_strips、tierCenter；templateFile 的 data/template_status 为 success，
// data/global_{X,Y}/wave5ns 为 140×5 5 ns 全局模板。
// 每条非零波形条做 global NNLS 得五层非负电荷，层位置为条中心按 max(q,0) 的质心，
// track 为有效层按层电荷加权直线在 z_ref=2.5 mm 处值。
void garfield_track_strip_xy_seg_global_nnls_AIinit(const char* preparedFile,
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
        std::cerr << "无法读取径迹准备事例、层中心或层模板文件。\n";
        return;
    }
    const double pitch = pitchParam->GetVal();
    const int nStrips = stripParam->GetVal();
    double layerZ[kNLayers]{};
    for (int layer = 0; layer < kNLayers; ++layer)
        layerZ[layer] = (*centerVec)(layer);
    std::array<TMatrixD, 2> globalA27;
    try {
        globalA27[0].ResizeTo(kSignalSamples, kNLayers);
        globalA27[1].ResizeTo(kSignalSamples, kNLayers);
        globalA27[0] = LoadGlobalTemplate25ns(templates, "X");
        globalA27[1] = LoadGlobalTemplate25ns(templates, "Y");
    } catch (const std::exception& error) {
        std::cerr << "无法读取全局 5 ns 模板：" << error.what() << '\n';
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
        std::cerr << "无法创建 global_nnls 输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("solve_status", "failed").Write();
    TNamed("method_name", "global_nnls").Write();
    TNamed("prepared_file", preparedFile).Write();
    TNamed("template_file", templateFile).Write();
    TNamed("definition",
           "每条非零波形条取 j=1..27 用 layer 模板 global_{X,Y}/wave5ns 做 NNLS 解五层非负电荷；"
           "层位置为条中心按 max(q,0) 的质心，track 为有效层按层电荷加权直线在 z_ref=2.5 mm 处值。")
        .Write();
    TTree events("events", "逐事例 global_nnls 单读出条层位置、电荷与径迹 z=2.5 mm 位置");
    double layerPos[2][kNLayers]{};
    double chargeLayer[2][kNLayers]{};
    double trackMid[2]{};
    events.Branch("event", &event);
    events.Branch("x_layer_mm", layerPos[0], "x_layer_mm[5]/D");
    events.Branch("y_layer_mm", layerPos[1], "y_layer_mm[5]/D");
    events.Branch("x_charge_layer", chargeLayer[0], "x_charge_layer[5]/D");
    events.Branch("y_charge_layer", chargeLayer[1], "y_charge_layer[5]/D");
    events.Branch("x_track_mm", &trackMid[0]);
    events.Branch("y_track_mm", &trackMid[1]);
    for (Long64_t entry = 0; entry < count; ++entry) {
        preparedEvents->GetEntry(entry);
        for (int direction = 0; direction < 2; ++direction) {
            const double (*wave)[kNSamples] = direction == 0 ? xWave : yWave;
            const LayerRecoResult result =
                SolveGlobalNNLS(wave, nStrips, pitch, globalA27[direction]);
            for (int layer = 0; layer < kNLayers; ++layer) {
                layerPos[direction][layer] = result.pos[layer];
                chargeLayer[direction][layer] = result.charge[layer];
            }
            trackMid[direction] = FitTrackLine(layerZ, result.pos, result.charge, kZRef).mid;
        }
        events.Fill();
    }
    events.Write();
    data->cd();
    TParameter<Long64_t>("count", count).Write();
    TParameter<int>("has_layers", 1).Write();
    TParameter<int>("has_charge", 1).Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存 global_nnls 输出：" << outputFile << '\n';
        return;
    }
    data->cd();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
}
