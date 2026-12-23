#include "../../StripNormalSolver_AIinit.h"

#include <TDirectory.h>
#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>

#include <array>
#include <iostream>
#include <stdexcept>
#include <TSystem.h>

// 输入：preparedFile 的 data/events 含 event、x_wave/y_wave[nStrips][28]；data 含 pitch（mm）、
// n_strips；templateFile 的 data/template_status=success，data/global_{X,Y}/wave5ns 为 140×5。
// 每方向对非零波形条用 A(27×5) 调 SolveNNLSLawHanson 解五层非负电荷；层/条位置为条中心按
// max(q,0) 的 clipped 质心；分母<=1e-12 写 quiet_NaN()，输出 data 元数据与 7 Branch events。
void garfield_track_strip_xy_ols_global_nnls_AIinit(const char* prepared_file,
                                                    const char* template_file,
                                                    const char* output_file) {
    using namespace Track1StripOls;
    TFile prepared(prepared_file, "READ");
    TFile templates(template_file, "READ");
    const auto* template_status = templates.Get<TNamed>("data/template_status");
    auto* prepared_events = prepared.Get<TTree>("data/events");
    const auto* pitch_param = prepared.Get<TParameter<double>>("data/pitch");
    const auto* strip_param = prepared.Get<TParameter<int>>("data/n_strips");
    if (prepared.IsZombie() || templates.IsZombie() || !template_status || !prepared_events ||
        !pitch_param || !strip_param || TString(template_status->GetTitle()) != "success") {
        std::cerr << "无法读取径迹准备事例或条模板文件：" << template_file << '\n';
        return;
    }
    const double pitch = pitch_param->GetVal();
    const int n_strips = strip_param->GetVal();
    std::array<TMatrixD, 2> mat_global_a27;
    try {
        mat_global_a27[0].ResizeTo(kSignalSamples, kNLayers);
        mat_global_a27[1].ResizeTo(kSignalSamples, kNLayers);
        mat_global_a27[0] = load_global_a25ns(templates, "X");
        mat_global_a27[1] = load_global_a25ns(templates, "Y");
    } catch (const std::exception& error) {
        std::cerr << "无法读取全局 5 ns 模板：" << error.what() << '\n';
        return;
    }
    int event = 0;
    double x_wave[kMaxStrips][kNSamples]{};
    double y_wave[kMaxStrips][kNSamples]{};
    bind_normal_wave_inputs(*prepared_events, event, x_wave, y_wave);
    const Long64_t count = prepared_events->GetEntries();
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建 global_nnls 输出：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    begin_normal_charge_method_data(
        data, "global_nnls", prepared_file, template_file,
        "每条非零波形条取 j=1..27，用 SimAnalysis::SolveNNLSLawHanson(w_s[1..27], "
        "A_global[1..27]) 解五层非负电荷 q_s>=0；层电荷 Q_l=Σ_s q_s(l)；层位置 u_l 为条中心 "
        "(s+0.5)*pitch 按 max(q_s(l),0) 的 clipped 质心；track 为条中心按 "
        "max(Σ_l q_s(l),0) 的质心；分母<=1e-12 写 quiet_NaN()。");
    TTree events("events", "逐事例 global_nnls 单读出条位置与五层电荷");
    NormalTrackReco reco[2];
    bind_normal_event_branches(events, event, reco);
    for (Long64_t entry = 0; entry < count; ++entry) {
        prepared_events->GetEntry(entry);
        reco[0] = solve_global_nnls(mat_global_a27[0], x_wave, n_strips, pitch);
        reco[1] = solve_global_nnls(mat_global_a27[1], y_wave, n_strips, pitch);
        events.Fill();
    }
    events.Write();
    if (!write_normal_method_tail(output, data, "global_nnls", output_file, count))
        return;
}
