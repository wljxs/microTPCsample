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

// 输入约定：preparedFile 的 data/events 仅启用 event、x_wave/y_wave[nStrips][28]；
// data 含 pitch、n_strips、tierCenter；templateFile 的 data/template_status 为 success，
// data/global_{X,Y}/wave5ns 与 data/strip_subz_{X,Y} 为 5 ns 模板。
// 物理零真值读取：global NNLS 得初始直线；每轮两方向 Gauss-Seidel 沿当前直线做 20 点
// f_A 加权路径 NNLS（子 z 桶列 layer*10+iz），阻尼 0.5 更新直线，最多 10 轮；
// 最终直线再解路径输出层位置/电荷，track 取最终直线 z_ref=2.5 mm 处中点，
// 初值无效或未收敛计入 iter_unconverged_count。
void garfield_track_strip_xy_seg_iter_subz_nnls_AIinit(const char* prepared_file,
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
    std::array<TMatrixD, 2> mat_global_a27;
    std::array<StripSubZTemplate, 2> tables;
    try {
        mat_global_a27[0].ResizeTo(kSignalSamples, kNLayers);
        mat_global_a27[1].ResizeTo(kSignalSamples, kNLayers);
        mat_global_a27[0] = load_global_template25ns(templates, "X");
        mat_global_a27[1] = load_global_template25ns(templates, "Y");
        tables[0] = load_strip_sub_z_template(templates, "X");
        tables[1] = load_strip_sub_z_template(templates, "Y");
    } catch (const std::exception& error) {
        std::cerr << "无法读取 5 ns 子 z 模板：" << error.what() << '\n';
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
        std::cerr << "无法创建 seg_iter_subz_nnls 输出：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("solve_status", "failed").Write();
    TNamed("method_name", "seg_iter_subz_nnls").Write();
    TNamed("prepared_file", prepared_file).Write();
    TNamed("template_file", template_file).Write();
    TNamed("definition",
           "零真值读取：global NNLS 得初始直线后，沿当前直线做 20 点 f_A=1-|Δu|/0.40 加权"
           "路径 NNLS（5 ns 子 z 桶模板 iz=clamp(floor((z-lower)/(upper-lower)*10),0,9)，"
           "列 layer*10+iz），按两方向 Gauss-Seidel、阻尼 0.5、最多 10 轮更新；最终直线"
           "再解路径输出层位置/电荷，track 取最终直线 z_ref=2.5 mm 处中点，"
           "初值无效或未收敛事例计入 iter_unconverged_count。")
        .Write();
    TTree events("events", "逐事例 seg_iter_subz_nnls 单读出条层位置、电荷与径迹 z=2.5 mm 位置");
    LayerRecoResult result[2]{};
    double track_mid[2]{};
    events.Branch("event", &event);
    events.Branch("x_layer_mm", result[0].pos, "x_layer_mm[5]/D");
    events.Branch("y_layer_mm", result[1].pos, "y_layer_mm[5]/D");
    events.Branch("x_charge_layer", result[0].charge, "x_charge_layer[5]/D");
    events.Branch("y_charge_layer", result[1].charge, "y_charge_layer[5]/D");
    events.Branch("x_track_mm", &track_mid[0]);
    events.Branch("y_track_mm", &track_mid[1]);
    Long64_t iter_unconverged_count = 0;
    for (Long64_t entry = 0; entry < count; ++entry) {
        prepared_events->GetEntry(entry);
        const auto solved = solve_iterative_path_nnls(
            tables.data(), mat_global_a27.data(), layer_z, x_wave, y_wave, n_strips, pitch);
        if (!solved.is_converged)
            ++iter_unconverged_count;
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            result[i_dir] = solved.result[i_dir];
            track_mid[i_dir] = solved.track_mid[i_dir];
        }
        events.Fill();
    }
    events.Write();
    data->cd();
    TParameter<Long64_t>("count", count).Write();
    TParameter<int>("has_layers", 1).Write();
    TParameter<int>("has_charge", 1).Write();
    TParameter<Long64_t>("iter_unconverged_count", iter_unconverged_count).Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存 seg_iter_subz_nnls 输出：" << output_file << '\n';
        return;
    }
    data->cd();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
}
