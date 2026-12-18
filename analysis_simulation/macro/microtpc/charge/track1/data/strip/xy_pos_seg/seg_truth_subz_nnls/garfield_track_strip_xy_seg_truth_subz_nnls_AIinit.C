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

// 输入约定：preparedFile 的 data/events 含 event、x_wave/y_wave[nStrips][28] 及真值
// track_mid_x/y、kx/ky；data 含 pitch、n_strips、tierCenter。templateFile 的
// data/template_status 为 success，data/strip_subz_{X,Y} 为 140×50 5 ns 子 z 桶模板。
// 真值直线仅用于模板路由（X: u=x,v=y；Y: u=y,v=x）；每层沿直线 20 个 z 中点按
// iz=clamp(floor((z-lower)/(upper-lower)*10),0,9) 取列 layer*10+iz 做路径平均 NNLS，
// 输出层位置/电荷，track 为层位置/层电荷加权直线在 z_ref=2.5 mm 处值。
void garfield_track_strip_xy_seg_truth_subz_nnls_AIinit(const char* preparedFile,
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
    std::array<StripSubZTemplate, 2> tables;
    try {
        tables[0] = LoadStripSubZTemplate(templates, "X");
        tables[1] = LoadStripSubZTemplate(templates, "Y");
    } catch (const std::exception& error) {
        std::cerr << "无法读取 5 ns 子 z 模板：" << error.what() << '\n';
        return;
    }
    preparedEvents->SetBranchStatus("*", 0);
    for (const char* name : {"event", "x_wave", "y_wave", "track_mid_x", "track_mid_y",
                             "kx", "ky"})
        preparedEvents->SetBranchStatus(name, 1);
    int event = 0;
    double truthMidX = 0., truthMidY = 0., truthKx = 0., truthKy = 0.;
    double xWave[kMaxStrips][kNSamples]{};
    double yWave[kMaxStrips][kNSamples]{};
    preparedEvents->SetBranchAddress("event", &event);
    preparedEvents->SetBranchAddress("track_mid_x", &truthMidX);
    preparedEvents->SetBranchAddress("track_mid_y", &truthMidY);
    preparedEvents->SetBranchAddress("kx", &truthKx);
    preparedEvents->SetBranchAddress("ky", &truthKy);
    preparedEvents->SetBranchAddress("x_wave", &xWave[0][0]);
    preparedEvents->SetBranchAddress("y_wave", &yWave[0][0]);
    const Long64_t count = preparedEvents->GetEntries();
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建 seg_truth_subz_nnls 输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("solve_status", "failed").Write();
    TNamed("method_name", "seg_truth_subz_nnls").Write();
    TNamed("prepared_file", preparedFile).Write();
    TNamed("template_file", templateFile).Write();
    TNamed("definition",
           "真值直线仅用于模板路由（X: u=x,v=y；Y: u=y,v=x）：每层 20 个 z 中点按子 z 桶 "
           "iz=clamp(floor((z-lower)/(upper-lower)*10),0,9) 取 cell wave5ns(140×50) 列 "
           "layer*10+iz，做 v 周期折叠、Δu 线性插值与 f_A=1-|Δu|/0.40 加权并按条解 NNLS；"
           "层位置为条中心按 max(q,0) 的质心，track 为层电荷加权直线在 z_ref=2.5 mm 处值。")
        .Write();
    TTree events("events", "逐事例 seg_truth_subz_nnls 单读出条层位置、电荷与径迹 z=2.5 mm 位置");
    LayerRecoResult result[2]{};
    double trackMid[2]{};
    events.Branch("event", &event);
    events.Branch("x_layer_mm", result[0].pos, "x_layer_mm[5]/D");
    events.Branch("y_layer_mm", result[1].pos, "y_layer_mm[5]/D");
    events.Branch("x_charge_layer", result[0].charge, "x_charge_layer[5]/D");
    events.Branch("y_charge_layer", result[1].charge, "y_charge_layer[5]/D");
    events.Branch("x_track_mm", &trackMid[0]);
    events.Branch("y_track_mm", &trackMid[1]);
    for (Long64_t entry = 0; entry < count; ++entry) {
        preparedEvents->GetEntry(entry);
        const TrackLine xLine{truthMidX, truthKx, true};
        const TrackLine yLine{truthMidY, truthKy, true};
        for (int direction = 0; direction < 2; ++direction) {
            const TrackLine& uLine = direction == 0 ? xLine : yLine;
            const TrackLine& vLine = direction == 0 ? yLine : xLine;
            const double (*wave)[kNSamples] = direction == 0 ? xWave : yWave;
            result[direction] = SolveSubZSegmentNNLS(
                tables[direction], uLine, vLine, wave, nStrips, pitch);
            trackMid[direction] =
                FitTrackLine(layerZ, result[direction].pos, result[direction].charge, kZRef).mid;
        }
        events.Fill();
    }
    events.Write();
    data->cd();
    TParameter<Long64_t>("count", count).Write();
    TParameter<int>("has_layers", 1).Write();
    TParameter<int>("has_charge", 1).Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存 seg_truth_subz_nnls 输出：" << outputFile << '\n';
        return;
    }
    data->cd();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
}
