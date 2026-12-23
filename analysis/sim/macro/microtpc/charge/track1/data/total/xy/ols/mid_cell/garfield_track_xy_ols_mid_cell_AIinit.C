#include "../../TrackTotalSolver_AIinit.h"

#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TTree.h>
#include <TVectorD.h>

#include <iostream>
#include <TSystem.h>

// 输入约定：preparedFile 的 data/observations 含 event、tier_avalanche_ne[5]、kx、bx、ky、by、
// track_mid_x、track_mid_y、observed（28 点 X 总波形），data/tierCenter 存 5 层中心深度（mm）；
// responseFile 为只读单电子 templates_uniform 4×5 response.root，含 data/cell_grid 的 nx、ny、
// x_edges、y_edges、cell_sparse、cell_<ix>_<iy>/{A,M}。本宏取每层 tierCenter 落格 A 第 l 列组装 A_track。
// 输出 data/method_name、data/prepared_file、data/response_file、data/charges、data/summary（6 行）、
// data/solve_status。
void garfield_track_xy_ols_mid_cell_AIinit(const char* prepared_file, const char* response_file,
                                            const char* output_file) {
    using namespace TrackTotalOls;
    const int method_id = 1;
    const char* method_name = "mid_cell_ols";
    // ===== 1. 读取准备事例、层中心与只读单电子 cell_grid 响应 =====
    TFile prepared(prepared_file, "READ");
    TFile response(response_file, "READ");
    const auto* prepare_status = prepared.Get<TNamed>("data/prepare_status");
    auto* observations = prepared.Get<TTree>("data/observations");
    const auto* vec_tier_center = prepared.Get<TVectorD>("data/tierCenter");
    if (prepared.IsZombie() || response.IsZombie() || !prepare_status || !observations || !vec_tier_center ||
        vec_tier_center->GetNoElements() != kLayers ||
        TString(prepare_status->GetTitle()) != "success") {
        std::cerr << "无法读取径迹准备事例或层中心。\n";
        return;
    }
    TotalCellGrid grid;
    try {
        grid = load_total_cell_grid(response);
    } catch (const std::exception& error) {
        std::cerr << "无法读取单电子 cell_grid 响应：" << error.what() << '\n';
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
        "真值 q_l=tier_avalanche_ne[l]；每层取 tierCenter[l] 的 (x,y)，周期折叠落格后取 cell_grid "
        "A 第 l 列组装 A_track，用 Whiten(A_track,VwaveOLS).M 做纯 OLS（j=1..27）；"
        "residual=q_reco-q_true；summary layer=-1 为总电荷。");
    TotalObservation input;
    TotalEvent output_fields;
    bind_total_observation(*observations, input);
    TTree charges("charges", "逐径迹五层中心单点 cell_grid 纯 OLS 重建电荷");
    bind_total_charges(charges, input, output_fields);
    const int matrix_rows = count > 0 ? static_cast<int>(count) : 1;
    TMatrixD truth_mat(matrix_rows, kLayers + 1);
    TMatrixD reco_mat(matrix_rows, kLayers + 1);
    int fallback_count = 0;
    // ===== 3. 逐径迹构造层中心单点 A_track 并求纯 OLS 电荷 =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        observations->GetEntry(entry);
        const TVectorD observed_vec = build_total_observed(*input.observed);
        record_total_truth(input, entry, output_fields, truth_mat);
        // 【定义】aMid 第 l 列为第 l 层 tierCenter 处落格 A 的第 l 列，行 j 为采样时刻。
        TMatrixD a_mid(kSamples, kLayers);
        bool is_fallback = false;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
            const double z_mid = (*vec_tier_center)(i_layer);
            const double x_mid = input.kx * z_mid + input.bx;
            const double y_mid = input.ky * z_mid + input.by;
            const TotalCellPoint point = locate_total_cell(grid, x_mid, y_mid);
            if (grid.mat_cell_sparse[point.i_x][point.i_y] > 0.5)
                is_fallback = true;
            for (int i_sample = 0; i_sample < kSamples; ++i_sample)
                a_mid(i_sample, i_layer) = grid.mat_cell_a[point.i_x][point.i_y](i_sample, i_layer);
        }
        output_fields.fallback = is_fallback ? 1 : 0;
        const TVectorD q = solve_total_ols(a_mid, observed_vec);
        record_total_reco(q, entry, output_fields, reco_mat);
        charges.Fill();
        if (is_fallback)
            ++fallback_count;
    }
    // ===== 4. 写 charges 树与逐层/总电荷 summary =====
    write_total_charges_and_summary(data, charges, reco_mat, truth_mat, count, method_id, fallback_count,
                                "逐径迹中心单点 cell_grid 纯 OLS 电荷统计；layer=-1 为总电荷");
    finish_total_output(output, data, output_file);
}
