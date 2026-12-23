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
#include <string>
#include <vector>

// 从 grid_pca_shape.root 画各格的训练协方差和 score/(PC·A) 对 ne 的分布。
void garfield_grid_pca_score_plot_AIinit(const char* shape_file, const char* output_file) {
    constexpr int kSamples = 27;
    struct Cell {
        int x = 0, y = 0, z = 0;
        double mat_covariance[kSamples][kSamples]{}, vec_response_projection[2]{};
        TH2D h2_scores[2];
    };
    TFile file_in(shape_file, "READ");
    auto* t_shapes = file_in.Get<TTree>("data/shapes");
    auto* t_validation = file_in.Get<TTree>("data/validation");
    if (!t_shapes || !t_validation || t_shapes->GetEntries() == 0) {
        std::cerr << "无法读取分格 PCA 形状统计：" << shape_file << '\n';
        return;
    }
    std::vector<Cell> vec_cells(t_shapes->GetEntries());
    std::string* cell_name_ptr = nullptr;
    double branch_covariance[kSamples][kSamples]{}, branch_response_projection[2]{}, covariance_extent = 1.e-30;
    t_shapes->SetBranchAddress("cell", &cell_name_ptr);
    t_shapes->SetBranchAddress("training_covariance", branch_covariance[0]);
    t_shapes->SetBranchAddress("response_projection", branch_response_projection);
    std::vector<int> vec_layers;
    for (Long64_t i_evt = 0; i_evt < t_shapes->GetEntries(); ++i_evt) {
        t_shapes->GetEntry(i_evt);
        auto& cell = vec_cells[i_evt];
        if (std::sscanf(cell_name_ptr->c_str(), "z%d/y%d/x%d", &cell.z, &cell.y, &cell.x) != 3 &&
            std::sscanf(cell_name_ptr->c_str(), "y%d/x%d", &cell.y, &cell.x) != 2) {
            std::cerr << "无法识别格号：" << *cell_name_ptr << '\n';
            return;
        }
        vec_layers.push_back(cell.z);
        for (int i_t = 0; i_t < kSamples; ++i_t) {
            for (int i_other = 0; i_other < kSamples; ++i_other) {
                cell.mat_covariance[i_t][i_other] = branch_covariance[i_t][i_other];
                covariance_extent = std::max(covariance_extent, std::abs(branch_covariance[i_t][i_other]));
            }
        }
        for (int i_pc = 0; i_pc < 2; ++i_pc) {
            cell.vec_response_projection[i_pc] = branch_response_projection[i_pc];
            if (!std::isfinite(branch_response_projection[i_pc]) || branch_response_projection[i_pc] == 0.) {
                std::cerr << "单位电子响应的 PC 投影无效：" << *cell_name_ptr << " PC" << i_pc + 1 << '\n';
                return;
            }
            auto& h2_score = cell.h2_scores[i_pc];
            h2_score.SetName(TString::Format("scoreVsNePC%d_z%d_y%d_x%d", i_pc + 1, cell.z, cell.y, cell.x));
            h2_score.SetTitle(TString::Format("y%d/x%d;ne [electrons];Score / (PC #upoint A) [electrons]", cell.y, cell.x));
            h2_score.SetBins(60, 0., 2000., 101, -300., 300.);
            h2_score.SetDirectory(nullptr);
            h2_score.SetStats(false);
        }
    }
    std::sort(vec_layers.begin(), vec_layers.end());
    vec_layers.erase(std::unique(vec_layers.begin(), vec_layers.end()), vec_layers.end());
    int cell_index = 0, ne = 0;
    double vec_score[2]{};
    t_validation->SetBranchAddress("cell_index", &cell_index);
    t_validation->SetBranchAddress("ne", &ne);
    t_validation->SetBranchAddress("score", vec_score);
    for (Long64_t i_evt = 0; i_evt < t_validation->GetEntries(); ++i_evt) {
        t_validation->GetEntry(i_evt);
        auto& cell = vec_cells[cell_index];
        for (int i_pc = 0; i_pc < 2; ++i_pc)
            cell.h2_scores[i_pc].Fill(ne, vec_score[i_pc] / cell.vec_response_projection[i_pc]);
    }

    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建分格 PCA 得分画布：" << output_file << '\n';
        return;
    }
    const char* kNames[]{"covarianceTraining", "scoreVsNePC1", "scoreVsNePC2"};
    for (int z_layer : vec_layers) {
        int nx = 0, ny = 0;
        for (const auto& cell : vec_cells) {
            if (cell.z == z_layer) {
                nx = std::max(nx, cell.x + 1);
                ny = std::max(ny, cell.y + 1);
            }
        }
        for (int i_plot = 0; i_plot < 3; ++i_plot) {
            TCanvas c_plot(TString::Format("%s_z%d", kNames[i_plot], z_layer), kNames[i_plot], 330 * nx, 250 * ny);
            c_plot.Divide(nx, ny);
            for (const auto& cell : vec_cells) {
                if (cell.z != z_layer)
                    continue;
                auto* p_pad = c_plot.cd((ny - 1 - cell.y) * nx + cell.x + 1);
                if (i_plot > 0) {
                    p_pad->SetLogz();
                    cell.h2_scores[i_plot - 1].DrawCopy("COLZ");
                    continue;
                }
                TH2D h2_map(TString::Format("covariance_z%d_y%d_x%d", z_layer, cell.y, cell.x),
                         TString::Format("y%d/x%d;Time [ns];Time [ns]", cell.y, cell.x),
                         27, 12.5, 687.5, 27, 12.5, 687.5);
                h2_map.SetDirectory(nullptr);
                h2_map.SetStats(false);
                h2_map.SetMinimum(-covariance_extent);
                h2_map.SetMaximum(covariance_extent);
                for (int i_t = 0; i_t < kSamples; ++i_t)
                    for (int i_other = 0; i_other < kSamples; ++i_other)
                        h2_map.SetBinContent(i_t + 1, i_other + 1, cell.mat_covariance[i_t][i_other]);
                h2_map.DrawCopy("COLZ");
            }
            if (c_plot.Write() <= 0) {
                std::cerr << "无法保存分格 PCA 画布：" << c_plot.GetName() << '\n';
                return;
            }
        }
    }
    TNamed("shape_file", shape_file).Write();
}
