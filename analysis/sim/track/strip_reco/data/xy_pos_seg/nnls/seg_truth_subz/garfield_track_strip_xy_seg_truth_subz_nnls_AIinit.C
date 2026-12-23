#include "../../../../../../public/strip_solvers/StripLayerSolver_AIinit.h"
#include "../../../../../../public/strip_solvers/StripSubZTemplate_AIinit.h"
#include "../../TrackLineFit_AIinit.h"

#include <TTree.h>
#include <TNamed.h>
#include <TParameter.h>

#include <array>
#include <iostream>
#include <stdexcept>
#include <TSystem.h>

namespace {
constexpr int kMaxStrips = 32;
}

// 输入约定：preparedFile 的 data/events 含 event、x_wave/y_wave[nStrips][28] 及真值
// track_mid_x/y、kx/ky；data 含 pitch、n_strips、tierCenter。templateFile 的
// data/template_status 为 success，data/strip_subz_{X,Y} 为 140×50 5 ns 子 z 桶模板。
// 真值直线仅用于模板路由（X: u=x,v=y；Y: u=y,v=x）；每层沿直线 20 个 z 中点按
// iz=clamp(floor((z-lower)/(upper-lower)*10),0,9) 取列 layer*10+iz 做路径平均 NNLS，
// 输出层位置/电荷，track 为层位置/层电荷加权直线在 z_ref=2.5 mm 处值。
void garfield_track_strip_xy_seg_truth_subz_nnls_AIinit(const char* prepared_file,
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
        std::cerr << "无法读取径迹准备事例、层中心或子 z 模板文件。\n";
        return;
    }
    const double pitch = pitch_param->GetVal();
    const int n_strips = strip_param->GetVal();
    double layer_z[kNLayers]{};
    for (int i_layer = 0; i_layer < kNLayers; ++i_layer)
        layer_z[i_layer] = (*center_vec)(i_layer);
    std::array<StripSubZTemplate, 2> tables;
    try {
        tables[0] = load_strip_sub_z_template(templates, "X");
        tables[1] = load_strip_sub_z_template(templates, "Y");
    } catch (const std::exception& error) {
        std::cerr << "无法读取 5 ns 子 z 模板：" << error.what() << '\n';
        return;
    }
    prepared_events->SetBranchStatus("*", 0);
    for (const char* name : {"event", "x_wave", "y_wave", "track_mid_x", "track_mid_y",
                             "kx", "ky"})
        prepared_events->SetBranchStatus(name, 1);
    int event = 0;
    double truth_mid_x = 0., truth_mid_y = 0., truth_kx = 0., truth_ky = 0.;
    double x_wave[kMaxStrips][kNSamples]{};
    double y_wave[kMaxStrips][kNSamples]{};
    prepared_events->SetBranchAddress("event", &event);
    prepared_events->SetBranchAddress("track_mid_x", &truth_mid_x);
    prepared_events->SetBranchAddress("track_mid_y", &truth_mid_y);
    prepared_events->SetBranchAddress("kx", &truth_kx);
    prepared_events->SetBranchAddress("ky", &truth_ky);
    prepared_events->SetBranchAddress("x_wave", &x_wave[0][0]);
    prepared_events->SetBranchAddress("y_wave", &y_wave[0][0]);
    const Long64_t count = prepared_events->GetEntries();
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建 seg_truth_subz_nnls 输出：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("solve_status", "failed").Write();
    TNamed("method_name", "seg_truth_subz_nnls").Write();
    TNamed("prepared_file", prepared_file).Write();
    TNamed("template_file", template_file).Write();
    TNamed("definition",
           "真值直线仅用于模板路由（X: u=x,v=y；Y: u=y,v=x）：每层 20 个 z 中点按子 z 桶 "
           "iz=clamp(floor((z-lower)/(upper-lower)*10),0,9) 取 cell wave5ns(140×50) 列 "
           "layer*10+iz，做 v 周期折叠、Δu 线性插值与 f_A=1-|Δu|/0.40 加权并按条解 NNLS；"
           "层位置为条中心按 max(q,0) 的质心，track 为层电荷加权直线在 z_ref=2.5 mm 处值。")
        .Write();
    TTree events("events", "逐事例 seg_truth_subz_nnls 单读出条层位置、电荷与径迹 z=2.5 mm 位置");
    LayerRecoResult result[2]{};
    double track_mid[2]{};
    events.Branch("event", &event);
    events.Branch("x_layer_mm", result[0].pos, "x_layer_mm[5]/D");
    events.Branch("y_layer_mm", result[1].pos, "y_layer_mm[5]/D");
    events.Branch("x_charge_layer", result[0].charge, "x_charge_layer[5]/D");
    events.Branch("y_charge_layer", result[1].charge, "y_charge_layer[5]/D");
    events.Branch("x_track_mm", &track_mid[0]);
    events.Branch("y_track_mm", &track_mid[1]);
    for (Long64_t entry = 0; entry < count; ++entry) {
        prepared_events->GetEntry(entry);
        const TrackLine x_line{truth_mid_x, truth_kx, true};
        const TrackLine y_line{truth_mid_y, truth_ky, true};
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            const TrackLine& u_line = i_dir == 0 ? x_line : y_line;
            const TrackLine& v_line = i_dir == 0 ? y_line : x_line;
            const double (*wave)[kNSamples] = i_dir == 0 ? x_wave : y_wave;
            result[i_dir] = solve_sub_z_segment_nnls(
                tables[i_dir], u_line, v_line, wave, n_strips, pitch);
            track_mid[i_dir] =
                FitTrackLine(layer_z, result[i_dir].pos, result[i_dir].charge, kZRef).mid;
        }
        events.Fill();
    }
    events.Write();
    data->cd();
    TParameter<Long64_t>("count", count).Write();
    TParameter<int>("has_layers", 1).Write();
    TParameter<int>("has_charge", 1).Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存 seg_truth_subz_nnls 输出：" << output_file << '\n';
        return;
    }
    data->cd();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
}
