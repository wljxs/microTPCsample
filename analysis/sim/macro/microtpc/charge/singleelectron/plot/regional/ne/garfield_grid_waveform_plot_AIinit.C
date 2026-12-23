#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TString.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

// 从 grid_waveform_charge.root 读取逐格波形。抽样每层画一组，雪崩库为 z0。
void garfield_grid_waveform_plot_AIinit(const char* summary_file, const char* output_file) {
    constexpr int kSamples = 28;
    struct Cell {
        int x = 0, y = 0, z = 0;
        Long64_t event_count = 0;
        double vec_observed[kSamples]{}, vec_predicted[kSamples]{}, vec_local_residual[kSamples]{};
        double vec_global_residual[kSamples]{}, vec_sample_sd[kSamples]{};
    };
    TFile file_in(summary_file, "READ");
    auto* t_cells = file_in.Get<TTree>("data/cells");
    if (!t_cells || t_cells->GetEntries() == 0) {
        std::cerr << "无法读取逐格波形统计：" << summary_file << '\n';
        return;
    }

    // ===== 1. 读取各格的观察、预测和残差 =====
    Cell cell_row;
    t_cells->SetBranchAddress("x", &cell_row.x);
    t_cells->SetBranchAddress("y", &cell_row.y);
    t_cells->SetBranchAddress("z", &cell_row.z);
    t_cells->SetBranchAddress("count", &cell_row.event_count);
    t_cells->SetBranchAddress("mean_observed", cell_row.vec_observed);
    t_cells->SetBranchAddress("local_prediction", cell_row.vec_predicted);
    t_cells->SetBranchAddress("local_residual", cell_row.vec_local_residual);
    t_cells->SetBranchAddress("global_residual", cell_row.vec_global_residual);
    t_cells->SetBranchAddress("local_sd", cell_row.vec_sample_sd);
    std::vector<Cell> vec_cells;
    std::vector<int> vec_layers;
    for (Long64_t i_evt = 0; i_evt < t_cells->GetEntries(); ++i_evt) {
        t_cells->GetEntry(i_evt);
        vec_cells.push_back(cell_row);
        vec_layers.push_back(cell_row.z);
    }
    std::sort(vec_layers.begin(), vec_layers.end());
    vec_layers.erase(std::unique(vec_layers.begin(), vec_layers.end()), vec_layers.end());
    double vec_times[kSamples]{};
    for (int i_t = 0; i_t < kSamples; ++i_t)
        vec_times[i_t] = 25. * i_t;
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建逐格波形画布文件：" << output_file << '\n';
        return;
    }

    for (int z_layer : vec_layers) {
        int nx = 0, ny = 0;
        double wave_min = 0., wave_max = 0., residual_extent = 1.e-15;
        for (const auto& cell : vec_cells) {
            if (cell.z != z_layer)
                continue;
            nx = std::max(nx, cell.x + 1);
            ny = std::max(ny, cell.y + 1);
            for (int i_t = 0; i_t < kSamples; ++i_t) {
                wave_min = std::min({wave_min, cell.vec_observed[i_t], cell.vec_predicted[i_t], cell.vec_local_residual[i_t] - cell.vec_sample_sd[i_t]});
                wave_max = std::max({wave_max, cell.vec_observed[i_t], cell.vec_predicted[i_t], cell.vec_local_residual[i_t] + cell.vec_sample_sd[i_t]});
                residual_extent = std::max({residual_extent, std::abs(cell.vec_global_residual[i_t]), std::abs(cell.vec_local_residual[i_t])});
            }
        }

        // ===== 2. 按 x/y 排每格波形及全局、本格平均残差 =====
        TCanvas c_waveform(TString::Format("waveform_z%d", z_layer), "Observed and predicted by cell", 330 * nx, 250 * ny);
        TCanvas c_residuals(TString::Format("meanWaveformComparison_z%d", z_layer), "Global and local residual by cell", 330 * nx, 250 * ny);
        c_waveform.Divide(nx, ny);
        c_residuals.Divide(nx, ny);
        const double padding = .08 * (wave_max - wave_min);
        for (const auto& cell : vec_cells) {
            if (cell.z != z_layer)
                continue;
            const int panel_index = (ny - 1 - cell.y) * nx + cell.x + 1;
            const TString label = TString::Format("y%d/x%d | N = %lld;Time [ns];Sim. amplitude", cell.y, cell.x, cell.event_count);
            c_waveform.cd(panel_index);
            TGraphErrors g_band(kSamples, vec_times, cell.vec_local_residual, nullptr, cell.vec_sample_sd);
            g_band.SetName("residual_sd_band");
            g_band.SetTitle(label);
            g_band.SetMinimum(wave_min - padding);
            g_band.SetMaximum(wave_max + padding);
            g_band.SetFillColor(kAzure - 9);
            auto* g_shown_band = g_band.DrawClone("A3");
            TGraph g_observed(kSamples, vec_times, cell.vec_observed), g_prediction(kSamples, vec_times, cell.vec_predicted);
            g_observed.SetName("mean_observed");
            g_prediction.SetName("mean_predicted");
            g_prediction.SetLineColor(kRed + 1);
            g_prediction.SetLineStyle(2);
            auto* g_shown_observed = g_observed.DrawClone("L SAME");
            auto* g_shown_prediction = g_prediction.DrawClone("L SAME");
            if (panel_index == 1) {
                TLegend legend(.40, .66, .89, .89);
                legend.SetBorderSize(0);
                legend.AddEntry(g_shown_observed, "Observed", "l");
                legend.AddEntry(g_shown_prediction, "Per-cell prediction", "l");
                legend.AddEntry(g_shown_band, "Residual #pm event SD", "f");
                legend.DrawClone();
            }
            c_residuals.cd(panel_index);
            TGraph g_global(kSamples, vec_times, cell.vec_global_residual), g_local(kSamples, vec_times, cell.vec_local_residual);
            g_global.SetName("global_residual");
            g_local.SetName("local_residual");
            g_global.SetTitle(label);
            g_global.SetMinimum(-1.08 * residual_extent);
            g_global.SetMaximum(1.08 * residual_extent);
            g_global.SetLineColor(kRed + 1);
            g_local.SetLineColor(kBlue + 1);
            auto* g_shown_global = g_global.DrawClone("AL");
            auto* g_shown_local = g_local.DrawClone("L SAME");
            if (panel_index == 1) {
                TLegend legend(.53, .74, .89, .89);
                legend.SetBorderSize(0);
                legend.AddEntry(g_shown_global, "Global", "l");
                legend.AddEntry(g_shown_local, "Per cell", "l");
                legend.DrawClone();
            }
        }

        // ===== 3. 按事例数加权，分别固定 y 沿 X 平均及固定 x 沿 Y 平均 =====
        TCanvas c_directional(TString::Format("meanWaveformsByDirection_z%d", z_layer), "Mean waveforms along X and Y", 1360, 1200);
        c_directional.Divide(2, 3);
        const int kSizes[]{ny, nx};
        const char* kDirections[]{"Along X (fixed y)", "Along Y (fixed x)"};
        const char* kQuantities[]{"Observed", "Global residual", "Per-cell residual"};
        const int kColors[]{kBlue + 1, kOrange + 7, kGreen + 2, kMagenta + 1, kCyan + 2,
                           kRed + 1, kViolet - 3, kTeal + 3, kPink + 8, kAzure + 7};
        for (int i_direction = 0; i_direction < 2; ++i_direction) {
            for (int i_quantity = 0; i_quantity < 3; ++i_quantity) {
                std::vector<std::array<double, kSamples>> vec_sums(kSizes[i_direction]);
                std::vector<Long64_t> vec_counts(kSizes[i_direction]);
                std::array<double, kSamples> vec_layer_sum{};
                Long64_t layer_count = 0;
                for (const auto& cell : vec_cells) {
                    if (cell.z != z_layer)
                        continue;
                    const int fixed_index = i_direction == 0 ? cell.y : cell.x;
                    const double* value_arrays[]{cell.vec_observed, cell.vec_global_residual, cell.vec_local_residual};
                    vec_counts[fixed_index] += cell.event_count;
                    layer_count += cell.event_count;
                    for (int i_t = 0; i_t < kSamples; ++i_t) {
                        const double weighted_sum = cell.event_count * value_arrays[i_quantity][i_t];
                        vec_sums[fixed_index][i_t] += weighted_sum;
                        vec_layer_sum[i_t] += weighted_sum;
                    }
                }
                auto* p_pad = c_directional.cd(2 * i_quantity + i_direction + 1);
                const double low_edge = i_quantity == 0 ? wave_min - padding : -1.08 * residual_extent;
                const double high_edge = i_quantity == 0 ? wave_max + padding : 1.08 * residual_extent;
                p_pad->DrawFrame(0., low_edge, 675., high_edge, TString::Format("%s | %s;Time [ns];Sim. amplitude",
                                                                      kQuantities[i_quantity], kDirections[i_direction]));
                TLegend legend(.54, .68, .89, .89);
                legend.SetNColumns(3);
                legend.SetBorderSize(0);
                for (int fixed_index = 0; fixed_index < kSizes[i_direction]; ++fixed_index) {
                    if (vec_counts[fixed_index] == 0)
                        continue;
                    TGraph g_curve(kSamples);
                    g_curve.SetName(TString::Format("%c%d", i_direction == 0 ? 'y' : 'x', fixed_index));
                    g_curve.SetLineColor(kColors[fixed_index % 10]);
                    for (int i_t = 0; i_t < kSamples; ++i_t)
                        g_curve.SetPoint(i_t, vec_times[i_t], vec_sums[fixed_index][i_t] / vec_counts[fixed_index]);
                    legend.AddEntry(g_curve.DrawClone("L SAME"), g_curve.GetName(), "l");
                }
                TGraph g_layer(kSamples);
                g_layer.SetName("layer_mean");
                g_layer.SetLineStyle(2);
                g_layer.SetLineWidth(2);
                for (int i_t = 0; i_t < kSamples; ++i_t)
                    g_layer.SetPoint(i_t, vec_times[i_t], vec_layer_sum[i_t] / layer_count);
                legend.AddEntry(g_layer.DrawClone("L SAME"), "Layer mean", "l");
                legend.DrawClone();
            }
        }
        if (c_waveform.Write() <= 0 || c_residuals.Write() <= 0 || c_directional.Write() <= 0) {
            std::cerr << "无法保存 z" << z_layer << " 的逐格波形画布\n";
            return;
        }
    }
    TNamed("summary_file", summary_file).Write();
}
