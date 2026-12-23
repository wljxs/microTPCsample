#include "../../../../../../public/strip_solvers/StripLayerTemplate_AIinit.h"
#include "../../../../../../public/strip_solvers/StripLayerSolver_AIinit.h"
#include "../../TrackLineFit_AIinit.h"

#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TVectorD.h>

#include <array>
#include <iostream>
#include <stdexcept>
#include <TSystem.h>

namespace {
constexpr int kMaxStrips = 32;
}

// 输入约定：preparedFile 的 data/events 含 event、x_wave/y_wave[nStrips][28]，
// data 含 pitch、n_strips、tierCenter；templateFile 的 data/template_status 为 success，
// data/global_{X,Y}/wave5ns 为 140×5 5 ns 全局模板。
// 每条非零波形条做 global NNLS 得五层非负电荷，层位置为条中心按 max(q,0) 的质心，
// track 为有效层按层电荷加权直线在 z_ref=2.5 mm 处值。
void garfield_track_strip_xy_seg_global_nnls_AIinit(const char* prepared_file,
                                                    const char* template_file,
                                                    const char* output_file) {
    using namespace Track1StripSeg;
    TFile prepared(prepared_file, "READ");
    TFile templates(template_file, "READ");
    const auto* template_status = templates.Get<TNamed>("data/template_status");
    auto* prepared_events = prepared.Get<TTree>("data/events");
    const auto* pitch_param = prepared.Get<TParameter<double>>("data/pitch");
    const auto* strip_param = prepared.Get<TParameter<int>>("data/n_strips");
    const auto* center_vec = prepared.Get<TVectorD>("data/tierCenter");
    if (prepared.IsZombie() || templates.IsZombie() || !template_status || !prepared_events ||
        !pitch_param || !strip_param || !center_vec ||
        TString(template_status->GetTitle()) != "success") {
        std::cerr << "无法读取径迹准备事例、层中心或层模板文件。\n";
        return;
    }
    const double pitch = pitch_param->GetVal();
    const int n_strips = strip_param->GetVal();
    double layer_z[kNLayers]{};
    for (int i_layer = 0; i_layer < kNLayers; ++i_layer)
        layer_z[i_layer] = (*center_vec)(i_layer);
    std::array<TMatrixD, 2> mat_global_a27;
    try {
        mat_global_a27[0].ResizeTo(kSignalSamples, kNLayers);
        mat_global_a27[1].ResizeTo(kSignalSamples, kNLayers);
        mat_global_a27[0] = load_global_template25ns(templates, "X");
        mat_global_a27[1] = load_global_template25ns(templates, "Y");
    } catch (const std::exception& error) {
        std::cerr << "无法读取全局 5 ns 模板：" << error.what() << '\n';
        return;
    }
    prepared_events->SetBranchStatus("*", 0);
    for (const char* name : {"event", "x_wave", "y_wave"})
        prepared_events->SetBranchStatus(name, 1);
    int event = 0;
    double x_wave[kMaxStrips][kNSamples]{};
    double y_wave[kMaxStrips][kNSamples]{};
    prepared_events->SetBranchAddress("event", &event);
    prepared_events->SetBranchAddress("x_wave", &x_wave[0][0]);
    prepared_events->SetBranchAddress("y_wave", &y_wave[0][0]);
    const Long64_t count = prepared_events->GetEntries();
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建 global_nnls 输出：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("solve_status", "failed").Write();
    TNamed("method_name", "global_nnls").Write();
    TNamed("prepared_file", prepared_file).Write();
    TNamed("template_file", template_file).Write();
    TNamed("definition",
           "每条非零波形条取 j=1..27 用 layer 模板 global_{X,Y}/wave5ns 做 NNLS 解五层非负电荷；"
           "层位置为条中心按 max(q,0) 的质心，track 为有效层按层电荷加权直线在 z_ref=2.5 mm 处值。")
        .Write();
    TTree events("events", "逐事例 global_nnls 单读出条层位置、电荷与径迹 z=2.5 mm 位置");
    double layer_pos[2][kNLayers]{};
    double charge_layer[2][kNLayers]{};
    double track_mid[2]{};
    events.Branch("event", &event);
    events.Branch("x_layer_mm", layer_pos[0], "x_layer_mm[5]/D");
    events.Branch("y_layer_mm", layer_pos[1], "y_layer_mm[5]/D");
    events.Branch("x_charge_layer", charge_layer[0], "x_charge_layer[5]/D");
    events.Branch("y_charge_layer", charge_layer[1], "y_charge_layer[5]/D");
    events.Branch("x_track_mm", &track_mid[0]);
    events.Branch("y_track_mm", &track_mid[1]);
    for (Long64_t entry = 0; entry < count; ++entry) {
        prepared_events->GetEntry(entry);
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            const double (*wave)[kNSamples] = i_dir == 0 ? x_wave : y_wave;
            const LayerRecoResult result =
                SolveGlobalNNLS(wave, n_strips, pitch, mat_global_a27[i_dir]);
            for (int i_layer = 0; i_layer < kNLayers; ++i_layer) {
                layer_pos[i_dir][i_layer] = result.pos[i_layer];
                charge_layer[i_dir][i_layer] = result.charge[i_layer];
            }
            track_mid[i_dir] = FitTrackLine(layer_z, result.pos, result.charge, kZRef).mid;
        }
        events.Fill();
    }
    events.Write();
    data->cd();
    TParameter<Long64_t>("count", count).Write();
    TParameter<int>("has_layers", 1).Write();
    TParameter<int>("has_charge", 1).Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存 global_nnls 输出：" << output_file << '\n';
        return;
    }
    data->cd();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
}
