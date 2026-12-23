#include "../garfield_grid_map_number_AIinit.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>
#include <TNamed.h>
#include <TString.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

// 读取分格 PCA 形状统计。抽样按 z 层保存，雪崩库用 z0 表示全部 x/y 格。
void garfield_grid_pca_shape_plot_AIinit(const char* shape_file, const char* output_file) {
    constexpr int kSamples = 27;
    struct Cell {
        int x = 0, y = 0, z = 0;
        double mat_pc[2][kSamples]{}, mat_similarity[2][2]{};
    };
    TFile file_in(shape_file, "READ");
    auto* t_shapes = file_in.Get<TTree>("data/shapes");
    auto* t_validation = file_in.Get<TTree>("data/validation");
    if (!t_shapes || !t_validation || t_shapes->GetEntries() == 0) {
        std::cerr << "无法读取分格 PCA 形状统计：" << shape_file << '\n';
        return;
    }

    // ===== 1. 读格号、形状及逐事例得分 =====
    Cell cell_row;
    std::string* cell_name_ptr = nullptr;
    t_shapes->SetBranchAddress("cell", &cell_name_ptr);
    t_shapes->SetBranchAddress("pc", cell_row.mat_pc);
    t_shapes->SetBranchAddress("cosine_mean", cell_row.mat_similarity[0]);
    t_shapes->SetBranchAddress("cosine_derivative", cell_row.mat_similarity[1]);
    std::vector<Cell> vec_cells;
    std::vector<int> vec_layers;
    for (Long64_t i_evt = 0; i_evt < t_shapes->GetEntries(); ++i_evt) {
        t_shapes->GetEntry(i_evt);
        cell_row.z = 0;
        if (std::sscanf(cell_name_ptr->c_str(), "z%d/y%d/x%d", &cell_row.z, &cell_row.y, &cell_row.x) != 3 &&
            std::sscanf(cell_name_ptr->c_str(), "y%d/x%d", &cell_row.y, &cell_row.x) != 2) {
            std::cerr << "无法识别格号：" << *cell_name_ptr << '\n';
            return;
        }
        vec_cells.push_back(cell_row);
        vec_layers.push_back(cell_row.z);
    }
    std::sort(vec_layers.begin(), vec_layers.end());
    vec_layers.erase(std::unique(vec_layers.begin(), vec_layers.end()), vec_layers.end());
    int cell_index = 0;
    double vec_score[2]{}, vec_cosine[2]{}, vec_score_extent[2]{1.e-15, 1.e-15};
    t_validation->SetBranchAddress("cell_index", &cell_index);
    t_validation->SetBranchAddress("score", vec_score);
    t_validation->SetBranchAddress("cosine", vec_cosine);
    for (Long64_t i_evt = 0; i_evt < t_validation->GetEntries(); ++i_evt) {
        t_validation->GetEntry(i_evt);
        for (int i_pc = 0; i_pc < 2; ++i_pc)
            vec_score_extent[i_pc] = std::max(vec_score_extent[i_pc], std::abs(vec_score[i_pc]));
    }
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建分格 PCA 形状画布：" << output_file << '\n';
        return;
    }

    for (int z_layer : vec_layers) {
        int nx = 0, ny = 0, layer_cells = 0;
        double shape_extent = 1.e-15;
        for (const auto& cell : vec_cells) {
            if (cell.z != z_layer)
                continue;
            nx = std::max(nx, cell.x + 1);
            ny = std::max(ny, cell.y + 1);
            ++layer_cells;
            for (const auto& vec_row_pc : cell.mat_pc)
                for (double value : vec_row_pc)
                    shape_extent = std::max(shape_extent, std::abs(value));
        }

        // ===== 2. 画 M、D 空间图及得分、带符号余弦的位置分布 =====
        TCanvas c_similarity(TString::Format("pcShapeSimilarity_z%d", z_layer), "Training PCA shape similarity", 1360, 930);
        TCanvas c_scores(TString::Format("pcScoresVsPosition_z%d", z_layer), "Validation PCA scores by position", 1360, 930);
        TCanvas c_cosines(TString::Format("pcCosinesVsPosition_z%d", z_layer), "Validation residual-PC cosine by position", 1360, 930);
        c_similarity.Divide(2, 2);
        c_scores.Divide(2, 2);
        c_cosines.Divide(2, 2);
        TH2D h2_position[2][2][2]; // 得分/余弦、PC1/PC2、x/y。
        const char* kAxes[]{"x", "y"};
        const int kBinCounts[]{nx, ny};
        for (int i_pc = 0; i_pc < 2; ++i_pc) {
            for (int i_kind = 0; i_kind < 2; ++i_kind) {
                auto* p_pad = c_similarity.cd(2 * i_pc + i_kind + 1);
                p_pad->SetRightMargin(.17);
                const char* reference_name = i_kind == 0 ? "mean" : "derivative";
                TH2D h2_map(TString::Format("pc%d_cosine_%s", i_pc + 1, reference_name),
                         TString::Format("PC%d | %s;x cell;y cell;Absolute cosine", i_pc + 1, reference_name),
                         nx, -.5, nx - .5, ny, -.5, ny - .5);
                h2_map.SetDirectory(nullptr);
                h2_map.SetStats(false);
                h2_map.SetMinimum(0.);
                h2_map.SetMaximum(1.);
                for (const auto& cell : vec_cells)
                    if (cell.z == z_layer)
                        h2_map.SetBinContent(cell.x + 1, cell.y + 1, cell.mat_similarity[i_kind][i_pc]);
                h2_map.DrawCopy("COLZ");
                for (const auto& cell : vec_cells)
                    if (cell.z == z_layer)
                        draw_grid_map_number(h2_map, cell.x + 1, cell.y + 1);
            }
            for (int i_axis = 0; i_axis < 2; ++i_axis) {
                for (int i_kind = 0; i_kind < 2; ++i_kind) {
                    auto& h2_histogram = h2_position[i_kind][i_pc][i_axis];
                    const char* quantity_label = i_kind == 0 ? "score" : "signed cosine";
                    const double value_extent = i_kind == 0 ? 1.01 * vec_score_extent[i_pc] : 1.;
                    h2_histogram.SetName(TString::Format("pc%d_%s_vs_%s", i_pc + 1, i_kind == 0 ? "score" : "cosine", kAxes[i_axis]));
                    h2_histogram.SetTitle(TString::Format("PC%d validation %s;%s cell;%s", i_pc + 1, quantity_label, kAxes[i_axis], quantity_label));
                    h2_histogram.SetBins(kBinCounts[i_axis], -.5, kBinCounts[i_axis] - .5, 100, -value_extent, value_extent);
                    h2_histogram.SetStats(false);
                }
            }
        }
        for (Long64_t i_evt = 0; i_evt < t_validation->GetEntries(); ++i_evt) {
            t_validation->GetEntry(i_evt);
            const auto& cell = vec_cells[cell_index];
            if (cell.z != z_layer)
                continue;
            const int coord[]{cell.x, cell.y};
            for (int i_pc = 0; i_pc < 2; ++i_pc) {
                for (int i_axis = 0; i_axis < 2; ++i_axis) {
                    h2_position[0][i_pc][i_axis].Fill(coord[i_axis], vec_score[i_pc]);
                    if (std::isfinite(vec_cosine[i_pc]))
                        h2_position[1][i_pc][i_axis].Fill(coord[i_axis], std::min(1. - 1.e-12, vec_cosine[i_pc]));
                }
            }
        }
        TCanvas* c_position_canvases[]{&c_scores, &c_cosines};
        for (int i_kind = 0; i_kind < 2; ++i_kind)
            for (int i_pc = 0; i_pc < 2; ++i_pc)
                for (int i_axis = 0; i_axis < 2; ++i_axis) {
                    auto* p_pad = c_position_canvases[i_kind]->cd(2 * i_pc + i_axis + 1);
                    p_pad->SetRightMargin(.16);
                    p_pad->SetLogz();
                    h2_position[i_kind][i_pc][i_axis].DrawCopy("COLZ");
                }

        // ===== 3. 各格沿 x/y 排图，平均形状先统一符号再逐格等权平均 =====
        TCanvas c_directional(TString::Format("meanPcShapesByDirection_z%d", z_layer), "Mean PC shapes by direction", 1440, 960);
        c_directional.Divide(2, 2);
        TCanvas c_combined(TString::Format("meanPcShapes_z%d", z_layer), "Mean sign-aligned PC1 and PC2", 960, 650);
        TLegend legend_combined(.7, .73, .9, .89);
        legend_combined.SetBorderSize(0);
        const int kColors[]{kBlue + 1, kOrange + 7, kGreen + 2, kMagenta + 1, kCyan + 2,
                           kRed + 1, kViolet - 3, kTeal + 3, kPink + 8, kAzure + 7};
        for (int i_pc = 0; i_pc < 2; ++i_pc) {
            TMatrixDSym mat_outer_products(kSamples);
            for (const auto& cell : vec_cells)
                if (cell.z == z_layer)
                    mat_outer_products.Rank1Update(TVectorD(kSamples, cell.mat_pc[i_pc]));
            const TMatrixDSymEigen eigen_decomp(mat_outer_products);
            TVectorD vec_reference(TMatrixDColumn_const(eigen_decomp.GetEigenVectors(), 0));
            if (vec_reference.Max() < -vec_reference.Min())
                vec_reference *= -1.;
            std::vector<std::array<double, kSamples>> vec_sums[2];
            std::vector<int> vec_counts[2];
            for (int i_axis = 0; i_axis < 2; ++i_axis) {
                vec_sums[i_axis].resize(kBinCounts[i_axis]);
                vec_counts[i_axis].resize(kBinCounts[i_axis]);
            }
            double vec_total[kSamples]{};
            TCanvas c_grid(TString::Format("PC%d_z%d", i_pc + 1, z_layer), "Training PC shape by cell", 330 * nx, 250 * ny);
            c_grid.Divide(nx, ny);
            for (const auto& cell : vec_cells) {
                if (cell.z != z_layer)
                    continue;
                const TVectorD vec_direction(kSamples, cell.mat_pc[i_pc]);
                const double sign_value = vec_direction * vec_reference < 0. ? -1. : 1.;
                const int coord[]{cell.x, cell.y};
                ++vec_counts[0][cell.x];
                ++vec_counts[1][cell.y];
                c_grid.cd((ny - 1 - cell.y) * nx + cell.x + 1);
                TGraph g_plot(kSamples);
                g_plot.SetName(TString::Format("pc%d_y%d_x%d", i_pc + 1, cell.y, cell.x));
                g_plot.SetTitle(TString::Format("y%d/x%d;Time [ns];PC%d", cell.y, cell.x, i_pc + 1));
                g_plot.SetMinimum(-1.08 * shape_extent);
                g_plot.SetMaximum(1.08 * shape_extent);
                for (int i_t = 0; i_t < kSamples; ++i_t) {
                    g_plot.SetPoint(i_t, 25. * (i_t + 1), vec_direction[i_t]);
                    const double amplitude_value = sign_value * vec_direction[i_t];
                    vec_total[i_t] += amplitude_value;
                    for (int i_axis = 0; i_axis < 2; ++i_axis)
                        vec_sums[i_axis][coord[i_axis]][i_t] += amplitude_value;
                }
                g_plot.DrawClone("AL");
            }
            c_grid.Write();
            for (int i_axis = 1; i_axis >= 0; --i_axis) {
                auto* p_pad = c_directional.cd(2 * i_pc + (2 - i_axis));
                p_pad->DrawFrame(25., -1.1 * shape_extent, 675., 1.1 * shape_extent,
                               TString::Format("PC%d | Fixed %s;Time [ns];Sign-aligned mean", i_pc + 1, kAxes[i_axis]));
                TLegend legend_direction(.57, .67, .89, .89);
                legend_direction.SetNColumns(2);
                legend_direction.SetBorderSize(0);
                for (int i_cell = 0; i_cell < kBinCounts[i_axis]; ++i_cell) {
                    if (vec_counts[i_axis][i_cell] == 0)
                        continue;
                    TGraph g_curve(kSamples);
                    g_curve.SetName(TString::Format("pc%d_%s%d", i_pc + 1, kAxes[i_axis], i_cell));
                    g_curve.SetLineColor(kColors[i_cell % 10]);
                    g_curve.SetLineWidth(2);
                    for (int i_t = 0; i_t < kSamples; ++i_t)
                        g_curve.SetPoint(i_t, 25. * (i_t + 1), vec_sums[i_axis][i_cell][i_t] / vec_counts[i_axis][i_cell]);
                    legend_direction.AddEntry(g_curve.DrawClone("L SAME"), TString::Format("%s%d", kAxes[i_axis], i_cell), "l");
                }
                legend_direction.DrawClone();
            }
            c_combined.cd();
            TGraph g_mean(kSamples);
            g_mean.SetName(TString::Format("meanPC%d", i_pc + 1));
            g_mean.SetTitle("Mean PCA shapes;Time [ns];Sign-aligned mean");
            g_mean.SetLineColor(kColors[i_pc]);
            g_mean.SetLineWidth(2);
            g_mean.SetMinimum(-1.1 * shape_extent);
            g_mean.SetMaximum(1.1 * shape_extent);
            for (int i_t = 0; i_t < kSamples; ++i_t)
                g_mean.SetPoint(i_t, 25. * (i_t + 1), vec_total[i_t] / layer_cells);
            legend_combined.AddEntry(g_mean.DrawClone(i_pc == 0 ? "AL" : "L SAME"),
                                    TString::Format("PC%d", i_pc + 1), "l");
        }
        legend_combined.DrawClone();
        TCanvas* c_canvases[]{&c_similarity, &c_scores, &c_cosines, &c_directional, &c_combined};
        for (auto* p_canvas : c_canvases) {
            p_canvas->Update();
            if (p_canvas->Write() <= 0) {
                std::cerr << "无法保存分格 PCA 画布：" << p_canvas->GetName() << '\n';
                return;
            }
        }
    }
    TNamed("shape_file", shape_file).Write();
}
