#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

// 输入为新版雪崩库异方差 GLS 的配对结果与拟合覆盖汇总，库格为 0–9。
void garfield_library_gls_heteroscedastic_plot_AIinit(const char* summary_file, const char* output_file) {
    TFile file_in(summary_file, "READ");
    auto* t_cells = file_in.Get<TTree>("data/cells");
    auto* t_events = file_in.Get<TTree>("data/events");
    auto* t_statistics = file_in.Get<TTree>("data/statistics");
    if (!t_cells || !t_events || !t_statistics) {
        std::cerr << "无法读取异方差 GLS 对照：" << summary_file << '\n';
        return;
    }
    // ===== 1. 读取库格坐标，画有效训练档和验证覆盖率 =====
    struct Cell {
        int x = 0, y = 0;
    };
    Cell cell_row;
    int fitted_bins = 0;
    Long64_t event_count = 0, global_count = 0, local_count = 0;
    t_cells->SetBranchAddress("x", &cell_row.x);
    t_cells->SetBranchAddress("y", &cell_row.y);
    t_cells->SetBranchAddress("count", &event_count);
    t_cells->SetBranchAddress("fitted_bins", &fitted_bins);
    t_cells->SetBranchAddress("global_count", &global_count);
    t_cells->SetBranchAddress("local_count", &local_count);
    constexpr int kCells = 10;
    TH2D h2_training("fitted_bins", "Training bins with at least 30 events;Library x cell;Library y cell",
                  kCells, -.5, kCells - .5, kCells, -.5, kCells - .5);
    TH2D h2_global_coverage("global_coverage", "Global model: validation coverage [%];Library x cell;Library y cell",
                        kCells, -.5, kCells - .5, kCells, -.5, kCells - .5);
    TH2D h2_local_coverage("local_coverage", "Per-cell model: validation coverage [%];Library x cell;Library y cell",
                       kCells, -.5, kCells - .5, kCells, -.5, kCells - .5);
    std::vector<Cell> vec_coordinates;
    for (Long64_t i_evt = 0; i_evt < t_cells->GetEntries(); ++i_evt) {
        if (t_cells->GetEntry(i_evt) <= 0)
            return;
        vec_coordinates.push_back(cell_row);
        h2_training.SetBinContent(cell_row.x + 1, cell_row.y + 1, fitted_bins);
        h2_global_coverage.SetBinContent(cell_row.x + 1, cell_row.y + 1, event_count > 0 ? 100. * global_count / event_count : 0.);
        h2_local_coverage.SetBinContent(cell_row.x + 1, cell_row.y + 1, event_count > 0 ? 100. * local_count / event_count : 0.);
    }
    t_cells->ResetBranchAddresses();

    // ===== 2. 按库格投影，左右比较同一批事例的固定与异方差残差 =====
    const char* kScopeTitles[] = {"Global", "Per-cell"};
    const char* kScopes[] = {"global", "local"};
    const char* kAxisTitles[] = {"x", "y"};
    double vec_fixed_residual[2]{}, vec_hetero_residual[2]{};
    int cell_index = 0;
    t_events->SetBranchAddress("cell_index", &cell_index);
    t_events->SetBranchAddress("fixed_global_residual", &vec_fixed_residual[0]);
    t_events->SetBranchAddress("fixed_local_residual", &vec_fixed_residual[1]);
    t_events->SetBranchAddress("heteroscedastic_global_residual", &vec_hetero_residual[0]);
    t_events->SetBranchAddress("heteroscedastic_local_residual", &vec_hetero_residual[1]);
    TH2D h2_distributions[2][2][2]; // 标定范围、库轴、协方差方法。
    for (int i_scope = 0; i_scope < 2; ++i_scope) {
        for (int i_axis = 0; i_axis < 2; ++i_axis) {
            for (int i_model = 0; i_model < 2; ++i_model) {
                const char* method_label = i_model == 0 ? "Fixed covariance" : "Heteroscedastic";
                auto& h2_histogram = h2_distributions[i_scope][i_axis][i_model];
                h2_histogram = TH2D(Form("%s_%s_%d", kScopes[i_scope], kAxisTitles[i_axis], i_model),
                            Form("%s | %s;Library %s cell;Q - ne [electrons]", kScopeTitles[i_scope], method_label, kAxisTitles[i_axis]),
                            kCells, -.5, kCells - .5, 120, -300., 300.);
                h2_histogram.SetDirectory(nullptr);
                h2_histogram.SetStats(false);
            }
        }
    }
    for (Long64_t i_evt = 0; i_evt < t_events->GetEntries(); ++i_evt) {
        if (t_events->GetEntry(i_evt) <= 0)
            return;
        const auto& cell = vec_coordinates[cell_index];
        const int indices[]{cell.x, cell.y};
        for (int i_scope = 0; i_scope < 2; ++i_scope) {
            if (!std::isfinite(vec_hetero_residual[i_scope]))
                continue;
            for (int i_axis = 0; i_axis < 2; ++i_axis) {
                h2_distributions[i_scope][i_axis][0].Fill(indices[i_axis], vec_fixed_residual[i_scope]);
                h2_distributions[i_scope][i_axis][1].Fill(indices[i_axis], vec_hetero_residual[i_scope]);
            }
        }
    }
    t_events->ResetBranchAddresses();

    // ===== 3. 写覆盖图、残差密度和各标定范围的配对统计 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建异方差 GLS 画布：" << output_file << '\n';
        return;
    }
    TCanvas c_coverage("coverage", "Training-bin and validation coverage", 1510, 530);
    c_coverage.Divide(3, 1);
    gStyle->SetPaintTextFormat(".3g");
    TH2D* vec_coverage_maps[]{&h2_training, &h2_global_coverage, &h2_local_coverage};
    for (int i_map = 0; i_map < 3; ++i_map) {
        c_coverage.cd(i_map + 1)->SetRightMargin(.17);
        auto* h2_map = vec_coverage_maps[i_map];
        h2_map->SetStats(false);
        if (i_map > 0) {
            h2_map->SetMinimum(0.);
            h2_map->SetMaximum(100.);
        }
        h2_map->DrawCopy("COLZ TEXT0");
    }
    c_coverage.Write();
    for (int i_scope = 0; i_scope < 2; ++i_scope) {
        if (h2_distributions[i_scope][0][1].GetEntries() == 0.)
            continue;
        TCanvas c_residual(Form("%s_charge_residual", kScopes[i_scope]), "Charge residual by library position", 1220, 920);
        c_residual.Divide(2, 2);
        for (int i_axis = 0; i_axis < 2; ++i_axis) {
            const double maximum_value = std::max(h2_distributions[i_scope][i_axis][0].GetMaximum(),
                                            h2_distributions[i_scope][i_axis][1].GetMaximum());
            for (int i_model = 0; i_model < 2; ++i_model) {
                auto* p_pad = c_residual.cd(2 * i_axis + i_model + 1);
                p_pad->SetRightMargin(.16);
                auto& h2_histogram = h2_distributions[i_scope][i_axis][i_model];
                h2_histogram.SetMaximum(maximum_value);
                h2_histogram.DrawCopy("COLZ");
            }
        }
        c_residual.Write();
    }

    // ===== 4. 用已保存的同批统计画 RMSE 对照 =====
    TH1D h_global_rmse("global_rmse", "Global;Covariance;RMSE [electrons]", 2, .5, 2.5);
    TH1D h_local_rmse("local_rmse", "Per-cell;Covariance;RMSE [electrons]", 2, .5, 2.5);
    TH1D h_common_rmse("common_rmse", "Common validation events;;RMSE [electrons]", 4, .5, 4.5);
    TH1D* h_rmse_panels[]{&h_global_rmse, &h_local_rmse, &h_common_rmse};
    const char* kPairLabels[]{"Fixed", "Heteroscedastic"};
    const char* kCommonLabels[]{"Global fixed", "Global hetero.", "Per-cell fixed", "Per-cell hetero."};
    for (int i_panel = 0; i_panel < 3; ++i_panel) {
        auto* h_histogram = h_rmse_panels[i_panel];
        h_histogram->SetDirectory(nullptr);
        h_histogram->SetStats(false);
        h_histogram->SetFillColor(kAzure - 9);
        h_histogram->SetMinimum(0.);
        for (int i_bin = 1; i_bin <= h_histogram->GetNbinsX(); ++i_bin)
            h_histogram->GetXaxis()->SetBinLabel(i_bin, i_panel == 2 ? kCommonLabels[i_bin - 1] : kPairLabels[i_bin - 1]);
    }
    int x_value = 0;
    double rmse_value = 0.;
    std::string method_name;
    auto* method_ptr = &method_name;
    t_statistics->SetBranchAddress("x", &x_value);
    t_statistics->SetBranchAddress("method", &method_ptr);
    t_statistics->SetBranchAddress("count", &event_count);
    t_statistics->SetBranchAddress("rmse", &rmse_value);
    for (Long64_t i_evt = 0; i_evt < t_statistics->GetEntries(); ++i_evt) {
        if (t_statistics->GetEntry(i_evt) <= 0)
            return;
        if (x_value >= 0 || event_count == 0)
            continue;
        const bool is_global = method_ptr->find("global_") == 0;
        const bool is_heteroscedastic = method_ptr->find("_heteroscedastic") != std::string::npos;
        const int i_panel = x_value == -2 ? 2 : (is_global ? 0 : 1);
        const int i_bin = (is_heteroscedastic ? 2 : 1) + (i_panel == 2 && !is_global ? 2 : 0);
        auto* h_histogram = h_rmse_panels[i_panel];
        h_histogram->SetBinContent(i_bin, rmse_value);
        const char* kTitles[]{"Global", "Per-cell", "Common validation events"};
        h_histogram->SetTitle(Form("%s (N = %lld);;RMSE [electrons]", kTitles[i_panel], event_count));
    }
    t_statistics->ResetBranchAddresses();
    TCanvas c_rmse_comparison("rmse_comparison", "Paired validation RMSE", 1420, 530);
    c_rmse_comparison.Divide(3, 1);
    for (int i_panel = 0; i_panel < 3; ++i_panel) {
        auto* h_histogram = h_rmse_panels[i_panel];
        if (h_histogram->GetMaximum() <= 0.)
            continue;
        c_rmse_comparison.cd(i_panel + 1);
        h_histogram->SetMaximum(1.15 * h_histogram->GetMaximum());
        h_histogram->DrawCopy("BAR TEXT");
    }
    c_rmse_comparison.Write();
    TNamed("summary_file", summary_file).Write();
    TNamed("residual_display", "二维残差图每 5 电子一箱，展示 ±300 电子，范围外仍计入 underflow/overflow。").Write();
}
