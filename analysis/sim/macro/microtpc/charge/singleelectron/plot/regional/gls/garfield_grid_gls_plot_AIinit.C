#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TString.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

// 从 grid_waveform_charge.root 画逐格 GLS 电荷残差分布、回代协方差及沿 X/Y 的分布。
void garfield_grid_gls_plot_AIinit(const char* summary_file, const char* output_file) {
    constexpr int kSamples = 28;
    struct Cell {
        int x = 0, y = 0, z = 0;
        double mat_vwave[kSamples][kSamples]{};
    };
    TFile file_in(summary_file, "READ");
    auto* t_cells = file_in.Get<TTree>("data/cells");
    auto* t_events = file_in.Get<TTree>("data/charge_events");
    if (!t_cells || !t_events || t_cells->GetEntries() == 0 || t_events->GetEntries() == 0) {
        std::cerr << "无法读取逐格 GLS 诊断数据：" << summary_file << '\n';
        return;
    }

    // ===== 1. 读取格号和各格回代协方差，确定电荷残差分箱 =====
    Cell cell_row;
    t_cells->SetBranchAddress("x", &cell_row.x);
    t_cells->SetBranchAddress("y", &cell_row.y);
    t_cells->SetBranchAddress("z", &cell_row.z);
    t_cells->SetBranchAddress("Vwave_after_gls", cell_row.mat_vwave[0]);
    std::vector<Cell> vec_cells;
    std::vector<int> vec_layers;
    for (Long64_t i_evt = 0; i_evt < t_cells->GetEntries(); ++i_evt) {
        t_cells->GetEntry(i_evt);
        vec_cells.push_back(cell_row);
        vec_layers.push_back(cell_row.z);
    }
    std::sort(vec_layers.begin(), vec_layers.end());
    vec_layers.erase(std::unique(vec_layers.begin(), vec_layers.end()), vec_layers.end());
    int cell_index = 0;
    double vec_charge_residual[2]{}, max_residual = 0.;
    t_events->SetBranchAddress("cell_index", &cell_index);
    t_events->SetBranchAddress("global_charge_residual", &vec_charge_residual[0]);
    t_events->SetBranchAddress("local_charge_residual", &vec_charge_residual[1]);
    for (Long64_t i_evt = 0; i_evt < t_events->GetEntries(); ++i_evt) {
        t_events->GetEntry(i_evt);
        max_residual = std::max({max_residual, std::abs(vec_charge_residual[0]), std::abs(vec_charge_residual[1])});
    }
    // 保留全部事例，每 5 个电子一档。画布默认显示旧图的 ±300 电子。
    const int half_bins = std::max(60, static_cast<int>(std::floor(max_residual / 5.)) + 1);
    const double residual_extent = 5. * half_bins;
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建逐格 GLS 画布文件：" << output_file << '\n';
        return;
    }

    for (int z_layer : vec_layers) {
        int nx = 0, ny = 0;
        double covariance_extent = 1.e-30;
        for (const auto& cell : vec_cells) {
            if (cell.z != z_layer)
                continue;
            nx = std::max(nx, cell.x + 1);
            ny = std::max(ny, cell.y + 1);
            for (const auto& sample_row : cell.mat_vwave)
                for (double value : sample_row)
                    covariance_extent = std::max(covariance_extent, std::abs(value));
        }

        // ===== 2. 全局和本格的电荷残差分别填充逐格及沿轴直方图 =====
        const char* kScopes[]{"global", "local"};
        const char* kScopeTitles[]{"Global", "Per cell"};
        const char* kAxes[]{"X", "Y"};
        const int kSizes[]{nx, ny};
        std::vector<TH1D> vec_by_cell[2];
        TH2D h2_by_axis[2][2];
        for (int i_scope = 0; i_scope < 2; ++i_scope) {
            vec_by_cell[i_scope].resize(vec_cells.size());
            for (std::size_t i_cell = 0; i_cell < vec_cells.size(); ++i_cell) {
                const auto& cell = vec_cells[i_cell];
                if (cell.z != z_layer)
                    continue;
                auto& h_histogram = vec_by_cell[i_scope][i_cell];
                h_histogram.SetName(TString::Format("chargeResidual_%s_y%d_x%d", kScopes[i_scope], cell.y, cell.x));
                h_histogram.SetTitle(TString::Format("y%d/x%d;Q - ne [electrons];Events", cell.y, cell.x));
                h_histogram.SetBins(2 * half_bins, -residual_extent, residual_extent);
                h_histogram.SetDirectory(nullptr);
                h_histogram.SetStats(false);
            }
            for (int i_axis = 0; i_axis < 2; ++i_axis) {
                auto& h_histogram = h2_by_axis[i_scope][i_axis];
                h_histogram.SetName(TString::Format("%s_residual_vs_%s", kScopes[i_scope], kAxes[i_axis]));
                h_histogram.SetTitle(TString::Format("%s GLS;%s cell;Q - ne [electrons]", kScopeTitles[i_scope], kAxes[i_axis]));
                h_histogram.SetBins(kSizes[i_axis], -.5, kSizes[i_axis] - .5, 2 * half_bins, -residual_extent, residual_extent);
                h_histogram.SetDirectory(nullptr);
                h_histogram.SetStats(false);
            }
        }
        for (Long64_t i_evt = 0; i_evt < t_events->GetEntries(); ++i_evt) {
            t_events->GetEntry(i_evt);
            const auto& cell = vec_cells[cell_index];
            if (cell.z != z_layer)
                continue;
            for (int i_scope = 0; i_scope < 2; ++i_scope) {
                vec_by_cell[i_scope][cell_index].Fill(vec_charge_residual[i_scope]);
                h2_by_axis[i_scope][0].Fill(cell.x, vec_charge_residual[i_scope]);
                h2_by_axis[i_scope][1].Fill(cell.y, vec_charge_residual[i_scope]);
            }
        }

        // ===== 3. 绘制全格直方图、回代协方差和位置分布 =====
        TCanvas c_charge(TString::Format("chargeResidual_z%d", z_layer), "GLS charge residual by cell", 330 * nx, 250 * ny);
        TCanvas c_covariance(TString::Format("covarianceAfterGLS_z%d", z_layer), "Per-cell GLS waveform residual covariance", 330 * nx, 250 * ny);
        c_charge.Divide(nx, ny);
        c_covariance.Divide(nx, ny);
        for (std::size_t i_cell = 0; i_cell < vec_cells.size(); ++i_cell) {
            const auto& cell = vec_cells[i_cell];
            if (cell.z != z_layer)
                continue;
            const int panel_index = (ny - 1 - cell.y) * nx + cell.x + 1;
            c_charge.cd(panel_index);
            auto& h_global = vec_by_cell[0][i_cell];
            auto& h_local = vec_by_cell[1][i_cell];
            h_global.GetXaxis()->SetRangeUser(-300., 300.);
            h_local.GetXaxis()->SetRangeUser(-300., 300.);
            h_global.SetLineColor(kRed + 1);
            h_local.SetLineColor(kBlue + 1);
            h_global.SetMaximum(1.12 * std::max(h_global.GetMaximum(), h_local.GetMaximum()));
            auto* h_shown_global = h_global.DrawCopy("HIST");
            auto* h_shown_local = h_local.DrawCopy("HIST SAME");
            if (panel_index == 1) {
                TLegend legend(.53, .72, .89, .89);
                legend.SetBorderSize(0);
                legend.AddEntry(h_shown_global, "Global", "l");
                legend.AddEntry(h_shown_local, "Per cell", "l");
                legend.DrawClone();
            }
            c_covariance.cd(panel_index)->SetRightMargin(.16);
            TH2D h2_map(TString::Format("covariance_y%d_x%d", cell.y, cell.x),
                     TString::Format("y%d/x%d;Time [ns];Time [ns]", cell.y, cell.x),
                     kSamples, -12.5, 687.5, kSamples, -12.5, 687.5);
            h2_map.SetDirectory(nullptr);
            h2_map.SetStats(false);
            h2_map.SetMinimum(-covariance_extent);
            h2_map.SetMaximum(covariance_extent);
            for (int i_t = 0; i_t < kSamples; ++i_t)
                for (int i_other = 0; i_other < kSamples; ++i_other)
                    h2_map.SetBinContent(i_t + 1, i_other + 1, cell.mat_vwave[i_t][i_other]);
            h2_map.DrawCopy("COLZ");
        }
        TCanvas c_position(TString::Format("chargeResidualVsPosition_z%d", z_layer), "GLS charge residual vs position", 1300, 960);
        c_position.Divide(2, 2);
        for (int i_scope = 0; i_scope < 2; ++i_scope)
            for (int i_axis = 0; i_axis < 2; ++i_axis) {
                auto* p_pad = c_position.cd(2 * i_scope + i_axis + 1);
                p_pad->SetRightMargin(.17);
                p_pad->SetLogz();
                h2_by_axis[i_scope][i_axis].GetYaxis()->SetRangeUser(-300., 300.);
                h2_by_axis[i_scope][i_axis].DrawCopy("COLZ");
            }
        if (c_charge.Write() <= 0 || c_covariance.Write() <= 0 || c_position.Write() <= 0) {
            std::cerr << "无法保存 z" << z_layer << " 的逐格 GLS 画布\n";
            return;
        }
    }
    TNamed("summary_file", summary_file).Write();
}
