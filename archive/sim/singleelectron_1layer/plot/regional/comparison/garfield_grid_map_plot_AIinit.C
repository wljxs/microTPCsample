#include "../garfield_grid_map_number_AIinit.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TString.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

// 输入是同一条件的 comparison 目录。抽样格号为 z/y/x，库格号为 y/x。
void garfield_grid_map_plot_AIinit(const char* comparison_directory, const char* output_file) {
    // ===== 1. 读取 GLS 和 PCA 已保存的逐格统计 =====
    enum Metric {
        kBias, kSd, kChargeRmse, kBeforeRmse, kCovarianceRmse, kCorrelationRmse,
        kCovarianceFraction, kCorrelationFraction, kMetricCount
    };
    struct Cell {
        std::string cell_name;
        int x = 0, y = 0, z = 0;
        double values[kMetricCount][2]{}; // 第二个下标 0/1 为全局/本格。
    };
    TFile file_charge(TString::Format("%s/grid_charge_comparison.root", comparison_directory), "READ");
    auto* t_charge = file_charge.Get<TTree>("data/comparison");
    if (!t_charge || t_charge->GetEntries() == 0) {
        std::cerr << "无法读取 GLS 逐格对照：" << comparison_directory << '\n';
        return;
    }
    Cell cell_row;
    std::string* cell_name_ptr = nullptr;
    t_charge->SetBranchAddress("cell", &cell_name_ptr);
    const char* kChargeNames[]{"bias", "sd", "rmse"};
    for (int i_metric = kBias; i_metric <= kChargeRmse; ++i_metric) {
        t_charge->SetBranchAddress(TString::Format("global_%s", kChargeNames[i_metric]), &cell_row.values[i_metric][0]);
        t_charge->SetBranchAddress(TString::Format("local_%s", kChargeNames[i_metric]), &cell_row.values[i_metric][1]);
    }
    std::vector<Cell> vec_cells;
    for (Long64_t i_evt = 0; i_evt < t_charge->GetEntries(); ++i_evt) {
        t_charge->GetEntry(i_evt);
        cell_row.cell_name = *cell_name_ptr;
        cell_row.z = 0;
        if (std::sscanf(cell_row.cell_name.c_str(), "z%d/y%d/x%d", &cell_row.z, &cell_row.y, &cell_row.x) != 3 &&
            std::sscanf(cell_row.cell_name.c_str(), "y%d/x%d", &cell_row.y, &cell_row.x) != 2) {
            std::cerr << "无法识别格号：" << cell_row.cell_name << '\n';
            return;
        }
        vec_cells.push_back(cell_row);
    }

    const char* kMethods[]{"covariance", "correlation"};
    for (int i_method = 0; i_method < 2; ++i_method) {
        for (int i_scope = 0; i_scope < 2; ++i_scope) {
            const char* prefix = i_scope == 0 ? "global_" : "";
            TFile file_pca(TString::Format("%s/grid_%spca_%s_summary.root",
                                      comparison_directory, prefix, kMethods[i_method]), "READ");
            auto* t_summary = file_pca.Get<TTree>("data/summary");
            if (!t_summary) {
                std::cerr << "无法读取 PCA 逐格汇总：" << file_pca.GetName() << '\n';
                return;
            }
            std::string* pca_cell_ptr = nullptr;
            int removed_components = 0;
            double waveform_rmse = 0., remaining_fraction = 0.;
            t_summary->SetBranchAddress("cell", &pca_cell_ptr);
            t_summary->SetBranchAddress("removed_components", &removed_components);
            t_summary->SetBranchAddress("waveform_rmse", &waveform_rmse);
            t_summary->SetBranchAddress("remaining_variance_fraction", &remaining_fraction);
            for (Long64_t i_evt = 0; i_evt < t_summary->GetEntries(); ++i_evt) {
                t_summary->GetEntry(i_evt);
                if (removed_components != 3 && (removed_components != 0 || i_method != 0))
                    continue;
                const auto cell_it = std::find_if(vec_cells.begin(), vec_cells.end(), [&](const Cell& item) {
                    return item.cell_name == *pca_cell_ptr;
                });
                if (cell_it == vec_cells.end()) {
                    std::cerr << "PCA 格号不在 GLS 对照树中：" << *pca_cell_ptr << '\n';
                    return;
                }
                if (removed_components == 0)
                    cell_it->values[kBeforeRmse][i_scope] = waveform_rmse * 1.e6;
                else {
                    cell_it->values[kCovarianceRmse + i_method][i_scope] = waveform_rmse * 1.e6;
                    cell_it->values[kCovarianceFraction + i_method][i_scope] = 100. * remaining_fraction;
                }
            }
        }
    }

    // ===== 2. 按 z 层画 x/y 空间图，全局和本格共用色标 =====
    const char* kNames[]{"gls_bias", "gls_sd", "gls_rmse", "waveform_rmse_k0", "covariance_rmse_k3",
                        "correlation_rmse_k3", "covariance_fraction_k3", "correlation_fraction_k3"};
    const char* kTitles[]{"GLS bias [electrons]", "GLS SD [electrons]", "GLS RMSE [electrons]",
                         "Waveform RMSE, K = 0 [10^{-6} sim. amplitude]",
                         "Covariance PCA RMSE, K = 3 [10^{-6} sim. amplitude]",
                         "Correlation PCA RMSE, K = 3 [10^{-6} sim. amplitude]",
                         "Covariance PCA remaining variance, K = 3 [%]",
                         "Correlation PCA remaining variance, K = 3 [%]"};
    const char* kViews[]{"Global", "Per cell", "Per cell - global"};
    std::vector<int> vec_layers;
    for (const auto& cell : vec_cells)
        vec_layers.push_back(cell.z);
    std::sort(vec_layers.begin(), vec_layers.end());
    vec_layers.erase(std::unique(vec_layers.begin(), vec_layers.end()), vec_layers.end());
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建逐格空间画布文件：" << output_file << '\n';
        return;
    }
    for (int z_layer : vec_layers) {
        int max_x = 0, max_y = 0;
        for (const auto& cell : vec_cells) {
            if (cell.z != z_layer)
                continue;
            max_x = std::max(max_x, cell.x);
            max_y = std::max(max_y, cell.y);
        }
        for (int i_metric = 0; i_metric < kMetricCount; ++i_metric) {
            TCanvas c_map(TString::Format("%s_z%d", kNames[i_metric], z_layer), kTitles[i_metric], 1480, 500);
            c_map.Divide(3, 1);
            double value_low = std::numeric_limits<double>::infinity(), value_high = -value_low, delta_extent = 0.;
            for (const auto& cell : vec_cells) {
                if (cell.z != z_layer)
                    continue;
                const auto& cell_values = cell.values[i_metric];
                value_low = std::min({value_low, cell_values[0], cell_values[1]});
                value_high = std::max({value_high, cell_values[0], cell_values[1]});
                delta_extent = std::max(delta_extent, std::abs(cell_values[1] - cell_values[0]));
            }
            const double padding = value_high > value_low ? 0.01 * (value_high - value_low) : 1.;
            if (delta_extent == 0.)
                delta_extent = 1.;
            for (int i_scope = 0; i_scope < 3; ++i_scope) {
                c_map.cd(i_scope + 1)->SetRightMargin(.17);
                TH2D h2_map(TString::Format("%s_z%d_%d", kNames[i_metric], z_layer, i_scope),
                         TString::Format("%s, z%d | %s;x cell;y cell", kViews[i_scope], z_layer, kTitles[i_metric]),
                         max_x + 1, -.5, max_x + .5, max_y + 1, -.5, max_y + .5);
                h2_map.SetDirectory(nullptr);
                h2_map.SetStats(false);
                h2_map.GetXaxis()->SetNdivisions(max_x + 1, false);
                h2_map.GetYaxis()->SetNdivisions(max_y + 1, false);
                h2_map.SetMinimum(i_scope == 2 ? -delta_extent : value_low - padding);
                h2_map.SetMaximum(i_scope == 2 ? delta_extent : value_high + padding);
                for (const auto& cell : vec_cells) {
                    if (cell.z != z_layer)
                        continue;
                    const auto& cell_values = cell.values[i_metric];
                    h2_map.SetBinContent(cell.x + 1, cell.y + 1,
                                         i_scope == 2 ? cell_values[1] - cell_values[0] : cell_values[i_scope]);
                }
                h2_map.DrawCopy("COLZ");
                for (const auto& cell : vec_cells)
                    if (cell.z == z_layer)
                        draw_grid_map_number(h2_map, cell.x + 1, cell.y + 1);
            }
            if (c_map.Write() <= 0) {
                std::cerr << "无法保存逐格空间画布：" << c_map.GetName() << '\n';
                return;
            }
        }
    }
    TNamed("comparison_directory", comparison_directory).Write();
}
