#include "../garfield_grid_map_number_AIinit.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TString.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

// 从 grid_waveform_charge.root 画逐格总波形和验证 ne 统计。
void garfield_grid_waveform_summary_plot_AIinit(const char* summary_file, const char* output_file) {
    constexpr int kMetrics = 9;
    const char* kNames[]{"observed_peak", "observed_integral", "response_integral",
                        "residual_integral", "bias_rms", "residual_sd", "waveform_rmse", "mean_ne", "ne_sd"};
    const char* kTitles[]{"Absolute peak of mean observed waveform", "Integral of mean observed waveform",
                         "Integral of training response per electron", "Integral of mean validation residual",
                         "Validation residual bias RMS", "Validation residual SD", "Validation waveform RMSE",
                         "Mean validation ne", "Validation ne sample SD"};
    TFile file_in(summary_file, "READ");
    auto* t_cells = file_in.Get<TTree>("data/cells");
    if (!t_cells || t_cells->GetEntries() == 0) {
        std::cerr << "无法读取逐格波形摘要：" << summary_file << '\n';
        return;
    }
    struct Cell {
        int x = 0, y = 0, z = 0;
        double vec_values[kMetrics]{};
        double vec_relative_bias[2]{};
    };
    Cell cell_row;
    t_cells->SetBranchAddress("x", &cell_row.x);
    t_cells->SetBranchAddress("y", &cell_row.y);
    t_cells->SetBranchAddress("z", &cell_row.z);
    for (int i_metric = 0; i_metric < kMetrics; ++i_metric)
        t_cells->SetBranchAddress(kNames[i_metric], &cell_row.vec_values[i_metric]);
    t_cells->SetBranchAddress("global_relative_bias", &cell_row.vec_relative_bias[0]);
    t_cells->SetBranchAddress("local_relative_bias", &cell_row.vec_relative_bias[1]);
    std::vector<Cell> vec_cells;
    std::vector<int> vec_layers;
    for (Long64_t i_evt = 0; i_evt < t_cells->GetEntries(); ++i_evt) {
        t_cells->GetEntry(i_evt);
        vec_cells.push_back(cell_row);
        vec_layers.push_back(cell_row.z);
    }
    std::sort(vec_layers.begin(), vec_layers.end());
    vec_layers.erase(std::unique(vec_layers.begin(), vec_layers.end()), vec_layers.end());
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建逐格波形摘要画布：" << output_file << '\n';
        return;
    }
    for (int z_layer : vec_layers) {
        int nx = 0, ny = 0;
        for (const auto& cell : vec_cells)
            if (cell.z == z_layer) {
                nx = std::max(nx, cell.x + 1);
                ny = std::max(ny, cell.y + 1);
            }
        TCanvas c_summary(TString::Format("waveformSummary_z%d", z_layer), "Waveform and gain by cell", 1560, 1400);
        c_summary.Divide(3, 3);
        for (int i_metric = 0; i_metric < kMetrics; ++i_metric) {
            c_summary.cd(i_metric + 1)->SetRightMargin(.17);
            TH2D h2_map(kNames[i_metric], TString::Format("%s;x cell;y cell", kTitles[i_metric]),
                    nx, -.5, nx - .5, ny, -.5, ny - .5);
            h2_map.SetDirectory(nullptr);
            h2_map.SetStats(false);
            double extent = 1.e-30;
            for (const auto& cell : vec_cells) {
                if (cell.z != z_layer)
                    continue;
                h2_map.SetBinContent(cell.x + 1, cell.y + 1, cell.vec_values[i_metric]);
                extent = std::max(extent, std::abs(cell.vec_values[i_metric]));
            }
            if (i_metric == 3) {
                h2_map.SetMinimum(-extent);
                h2_map.SetMaximum(extent);
            }
            h2_map.DrawCopy("COLZ");
            for (const auto& cell : vec_cells)
                if (cell.z == z_layer)
                    draw_grid_map_number(h2_map, cell.x + 1, cell.y + 1);
        }
        if (c_summary.Write() <= 0) {
            std::cerr << "无法保存 z" << z_layer << " 的逐格波形摘要画布\n";
            return;
        }
        TCanvas c_bias(TString::Format("relativeBiasByCell_z%d", z_layer), "Relative waveform bias by cell", 1250, 520);
        c_bias.Divide(2, 1);
        double bias_max = 1.e-15;
        for (const auto& cell : vec_cells)
            if (cell.z == z_layer)
                bias_max = std::max({bias_max, cell.vec_relative_bias[0], cell.vec_relative_bias[1]});
        const char* kScopes[]{"Global", "Per cell"};
        for (int i_scope = 0; i_scope < 2; ++i_scope) {
            c_bias.cd(i_scope + 1)->SetRightMargin(.17);
            TH2D h2_map(TString::Format("relative_bias_%d", i_scope),
                     TString::Format("%s relative bias;x cell;y cell;Bias RMS / observed peak [%%]", kScopes[i_scope]),
                     nx, -.5, nx - .5, ny, -.5, ny - .5);
            h2_map.SetDirectory(nullptr);
            h2_map.SetStats(false);
            h2_map.SetMinimum(0.);
            h2_map.SetMaximum(100. * bias_max);
            for (const auto& cell : vec_cells)
                if (cell.z == z_layer && std::isfinite(cell.vec_relative_bias[i_scope]))
                    h2_map.SetBinContent(cell.x + 1, cell.y + 1, 100. * cell.vec_relative_bias[i_scope]);
            h2_map.DrawCopy("COLZ");
            for (const auto& cell : vec_cells)
                if (cell.z == z_layer && std::isfinite(cell.vec_relative_bias[i_scope]))
                    draw_grid_map_number(h2_map, cell.x + 1, cell.y + 1);
        }
        if (c_bias.Write() <= 0) {
            std::cerr << "无法保存 z" << z_layer << " 的波形相对偏差画布\n";
            return;
        }
    }
    TNamed("summary_file", summary_file).Write();
}
