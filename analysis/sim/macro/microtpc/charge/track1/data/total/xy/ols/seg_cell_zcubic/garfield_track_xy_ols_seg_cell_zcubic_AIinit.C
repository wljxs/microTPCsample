#include "../../TrackTotalSolver_AIinit.h"

#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TTree.h>
#include <TVectorD.h>

#include <iostream>
#include <TSystem.h>

// 输入约定：preparedFile 的 data/observations 含 event、tier_avalanche_ne[5]、kx、bx、ky、by、
// track_mid_x、track_mid_y、observed（28 点 X 总波形），data/{tierLower,tierUpper} 存 5 层 z 边界（mm）；
// responseFile 为单电子 4×5 response.root，含 data/cell_grid/{nx,ny,x_edges,y_edges,cell_sparse}、
// data/global_zmid5ns_cubic/{A5ns(140×5),dt_dz[5],tier_center[5]} 与
// data/cell_grid_zmid5ns_cubic/cell_<ix>_<iy>/A5ns(140×5)。
// 本宏预计算全局及各格 140 点模板的自然三次样条二阶导；在每层 100 个均匀中点路径上，
// 按 Δt_k=(z_k-tier_center[l])*dt_dz[l] 在 s=5j-Δt_k/5.0（越界取 0）求值平均组装 A_track。
// 输出 data/method_name、data/prepared_file、data/response_file、data/charges、data/summary（6 行）、
// data/solve_status。
void garfield_track_xy_ols_seg_cell_zcubic_AIinit(const char* prepared_file, const char* response_file,
                                                  const char* output_file) {
    using namespace TrackTotalOls;
    const int method_id = 4;
    const char* method_name = "seg_cell_zcubic_ols";
    // ===== 1. 读取准备事例、层边界与单电子 5ns 自然三次样条层中点响应 =====
    TFile prepared(prepared_file, "READ");
    TFile response(response_file, "READ");
    const auto* prepare_status = prepared.Get<TNamed>("data/prepare_status");
    auto* observations = prepared.Get<TTree>("data/observations");
    const auto* vec_tier_lower = prepared.Get<TVectorD>("data/tierLower");
    const auto* vec_tier_upper = prepared.Get<TVectorD>("data/tierUpper");
    if (prepared.IsZombie() || response.IsZombie() || !prepare_status || !observations || !vec_tier_lower ||
        !vec_tier_upper || vec_tier_lower->GetNoElements() != kLayers ||
        vec_tier_upper->GetNoElements() != kLayers ||
        TString(prepare_status->GetTitle()) != "success") {
        std::cerr << "无法读取径迹准备事例或层边界。\n";
        return;
    }
    TotalZcubicGrid grid;
    try {
        grid = load_total_zcubic_grid(response);
    } catch (const std::exception& error) {
        std::cerr << "无法读取单电子 5ns 三次样条 z 响应：" << error.what() << '\n';
        return;
    }
    const Long64_t count = observations->GetEntries();
    // ===== 2. 创建输出文件、charges 树与统计矩阵 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建径迹重建输出：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    begin_total_method_data(
        data, method_name, prepared_file, response_file,
        "径迹 X 总波形 y[j]=sum_{types[s]==0} waveforms_conv[s][5j]（j=0..27）；"
        "真值 q_l=tier_avalanche_ne[l]；每层在 [tierLower[l],tierUpper[l]] 取 100 个均匀中点 z_k，"
        "逐点折叠落格取 cell_grid_zmid5ns_cubic A5ns 第 l 列（稀疏格回退 global_zmid5ns_cubic A5ns），"
        "按 Δt_k=(z_k-tier_center[l])*dt_dz[l] 在 s=5j-Δt_k/5.0 处自然三次样条求值"
        "（0<=s<=139，s==139 取末点，否则 0）后算术平均组装 A_track，"
        "用 Whiten(A_track,VwaveOLS).M 做纯 OLS（j=1..27）；"
        "residual=q_reco-q_true；summary layer=-1 为总电荷。");
    TotalObservation input;
    TotalEvent output_fields;
    bind_total_observation(*observations, input);
    TTree charges("charges", "逐径迹五层路径平均 cell_grid 5ns 自然三次样条 z 时移纯 OLS 重建电荷");
    bind_total_charges(charges, input, output_fields);
    const int matrix_rows = count > 0 ? static_cast<int>(count) : 1;
    TMatrixD truth_mat(matrix_rows, kLayers + 1);
    TMatrixD reco_mat(matrix_rows, kLayers + 1);
    int fallback_count = 0;
    // ===== 3. 逐径迹构造层内 z 时刻路径平均 A_track 并求纯 OLS 电荷 =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        observations->GetEntry(entry);
        const TVectorD observed_vec = build_total_observed(*input.observed);
        record_total_truth(input, entry, output_fields, truth_mat);
        bool is_fallback = false;
        const TMatrixD a_cubic = build_seg_zcubic_a(grid, *vec_tier_lower, *vec_tier_upper, input, is_fallback);
        output_fields.fallback = is_fallback ? 1 : 0;
        const TVectorD q = solve_total_ols(a_cubic, observed_vec);
        record_total_reco(q, entry, output_fields, reco_mat);
        charges.Fill();
        if (is_fallback)
            ++fallback_count;
    }
    // ===== 4. 写 charges 树与逐层/总电荷 summary =====
    write_total_charges_and_summary(
        data, charges, reco_mat, truth_mat, count, method_id, fallback_count,
        "逐径迹路径平均 cell_grid 5ns 自然三次样条 z 时移纯 OLS 电荷统计；layer=-1 为总电荷");
    finish_total_output(output, data, output_file);
}
