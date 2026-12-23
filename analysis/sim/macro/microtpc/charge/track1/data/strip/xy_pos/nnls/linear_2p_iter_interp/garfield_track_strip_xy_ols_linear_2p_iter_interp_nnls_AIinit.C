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

// 输入：preparedFile 的 data/events 仅启用 event、x_wave/y_wave[nStrips][28]（不读真值分支）；
// data 含 pitch（mm）、n_strips；templateFile 的 data/template_status=success，含 global_{X,Y}
// 与 strip_layer_{X,Y} 的 140×5 5 ns 模板。
// 盲迭代 NNLS（Δu 线性插值）：global A 初值，每次按估计位置选条对 A_interp 解五层非负电荷；
// 阻尼 alpha=0.5、最多 10 次、步长阈值 0.0005 mm；输出 data 元数据与 7 Branch events。
void garfield_track_strip_xy_ols_linear_2p_iter_interp_nnls_AIinit(const char* prepared_file,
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
    std::array<StripNormalTemplate, 2> grids;
    try {
        mat_global_a27[0].ResizeTo(kSignalSamples, kNLayers);
        mat_global_a27[1].ResizeTo(kSignalSamples, kNLayers);
        mat_global_a27[0] = load_global_a25ns(templates, "X");
        mat_global_a27[1] = load_global_a25ns(templates, "Y");
        grids[0] = load_strip_layer_a25ns(templates, "X");
        grids[1] = load_strip_layer_a25ns(templates, "Y");
    } catch (const std::exception& error) {
        std::cerr << "无法读取 global/linear_2p 5 ns 模板：" << error.what() << '\n';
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
        std::cerr << "无法创建 linear_2p_iter_interp_nnls 输出：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    begin_normal_charge_method_data(
        data, "linear_2p_iter_interp_nnls", prepared_file, template_file,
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
    bind_normal_event_branches(events, event, iteration.result);
    Long64_t iter_unconverged_count = 0;
    for (Long64_t entry = 0; entry < count; ++entry) {
        prepared_events->GetEntry(entry);
        iteration = solve_iter_interp_nnls(mat_global_a27.data(), grids.data(), x_wave, y_wave, n_strips,
                                        pitch);
        if (iteration.is_unconverged)
            ++iter_unconverged_count;
        events.Fill();
    }
    events.Write();
    if (!write_normal_iter_tail(output, data, "linear_2p_iter_interp_nnls", output_file, count,
                             iter_unconverged_count))
        return;
}
