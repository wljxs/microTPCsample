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
#include <vector>
#include <TSystem.h>

// 输入：preparedFile 的 data/events 含 event、track_x0、track_y0、x_wave/y_wave[nStrips][28]；
// data 含 pitch（mm）、n_strips；templateFile 的 data/template_status=success，data/strip_layer_{X,Y}
// 含 du/v 边界与 140×5 cell/wave5ns。
// 按真值 u_true/v_true 选 |Δu|<duHalf 的条并折叠查格 A(27×5) 做 NNLS 解非负电荷；层/条位置为
// 条中心 clipped 质心；分母<=1e-12 写 quiet_NaN()，输出 data 元数据与 7 Branch events。
void garfield_track_strip_xy_ols_linear_2p_truth_nnls_AIinit(const char* prepared_file,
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
    std::array<StripNormalTemplate, 2> grids;
    try {
        grids[0] = load_strip_layer_a25ns(templates, "X");
        grids[1] = load_strip_layer_a25ns(templates, "Y");
    } catch (const std::exception& error) {
        std::cerr << "无法读取 linear_2p 条层模板：" << error.what() << '\n';
        return;
    }
    int event = 0;
    double track_x0 = 0.;
    double track_y0 = 0.;
    double x_wave[kMaxStrips][kNSamples]{};
    double y_wave[kMaxStrips][kNSamples]{};
    bind_normal_wave_inputs(*prepared_events, event, x_wave, y_wave);
    bind_normal_truth_inputs(*prepared_events, track_x0, track_y0);
    const Long64_t count = prepared_events->GetEntries();
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建 linear_2p_truth_nnls 输出：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    begin_normal_charge_method_data(
        data, "linear_2p_truth_nnls", prepared_file, template_file,
        "真值选条：X 用 u_true=track_x0、v_true=track_y0，Y 用 u_true=track_y0、"
        "v_true=track_x0；仅选 |u_true-u_s|<duHalf 的条（u_s=(s+0.5)*pitch mm）；"
        "正交坐标按 vPeriod=vMax-vMin 周期折叠后与 Δu 一起查 du_edges/v_edges 格（clamp）；"
        "对选中条取 j=1..27 段，用 SimAnalysis::SolveNNLSLawHanson(w_s[1..27], "
        "A_cell[1..27]) 解五层非负电荷 q_s>=0；层电荷 Q_l=Σ_s q_s(l)；层位置 u_l 为条中心按 "
        "max(q_s(l),0) 的 clipped 质心；track 为条中心按 max(Σ_l q_s(l),0) 的质心；"
        "分母<=1e-12 写 quiet_NaN()。");
    TTree events("events", "逐事例 linear_2p 真值选条单读出条位置与五层电荷");
    NormalTrackReco reco[2];
    bind_normal_event_branches(events, event, reco);
    for (Long64_t entry = 0; entry < count; ++entry) {
        prepared_events->GetEntry(entry);
        const double u_true[2] = {track_x0, track_y0};
        const double v_true[2] = {track_y0, track_x0};
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            const StripNormalTemplate& grid = grids[i_dir];
            const double (*wave)[kNSamples] = i_dir == 0 ? x_wave : y_wave;
            const std::vector<int> strips =
                select_truth_strips(u_true[i_dir], n_strips, pitch, normal_du_half_mm(grid));
            reco[i_dir] = solve_hard_cell_nnls(grid, strips, u_true[i_dir], v_true[i_dir],
                                                wave, pitch);
        }
        events.Fill();
    }
    events.Write();
    if (!write_normal_method_tail(output, data, "linear_2p_truth_nnls", output_file, count))
        return;
}
