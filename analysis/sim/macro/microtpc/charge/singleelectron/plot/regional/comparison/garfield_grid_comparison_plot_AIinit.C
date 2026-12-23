#include <TAxis.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TString.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <iostream>
#include <string>
#include <vector>

// 比较同一批 X_center 验证事例的全局和本格结果，每点一格。
// 输入目录须包含同一批格的 GLS 对照树和两种 PCA 的全局、本格汇总树。
void garfield_grid_comparison_plot_AIinit(const char* comparison_directory, const char* output_file,
                                         const char* sample_label) {
    // ===== 1. 读每格已经算好的 GLS 偏差、样本 SD 和 RMSE =====
    TFile file_charge(TString::Format("%s/grid_charge_comparison.root", comparison_directory), "READ");
    auto* t_charge = file_charge.Get<TTree>("data/comparison");
    if (!t_charge || t_charge->GetEntries() == 0) {
        std::cerr << "无法读取 GLS 对照树：" << file_charge.GetName() << '\n';
        return;
    }

    constexpr int kPlots = 6;
    std::array<TGraph, kPlots> g_graphs;
    std::vector<std::string> vec_cells;
    std::string* cell_name_ptr = nullptr;
    double vec_global_charge[3]{}, vec_local_charge[3]{};
    const char* kChargeFields[]{"bias", "sd", "rmse"};
    t_charge->SetBranchAddress("cell", &cell_name_ptr);
    for (int i_metric = 0; i_metric < 3; ++i_metric) {
        t_charge->SetBranchAddress(TString::Format("global_%s", kChargeFields[i_metric]), &vec_global_charge[i_metric]);
        t_charge->SetBranchAddress(TString::Format("local_%s", kChargeFields[i_metric]), &vec_local_charge[i_metric]);
    }
    for (Long64_t i_evt = 0; i_evt < t_charge->GetEntries(); ++i_evt) {
        t_charge->GetEntry(i_evt);
        vec_cells.push_back(*cell_name_ptr);
        for (int i_metric = 0; i_metric < 3; ++i_metric)
            g_graphs[i_metric].AddPoint(vec_global_charge[i_metric], vec_local_charge[i_metric]);
    }

    // ===== 2. 按同一格号归并两种 PCA 的全局和本格波形 RMSE =====
    struct WaveformRMSE {
        double waveform_rmse_k0 = -1.; // 负值表示尚未读到该格的结果。
        double waveform_rmse_k3 = -1.;
    };
    const char* kMethods[]{"covariance", "correlation"};
    for (int i_method = 0; i_method < 2; ++i_method) {
        std::vector<WaveformRMSE> vec_global_rmse(vec_cells.size()), vec_local_rmse(vec_cells.size());
        for (int i_scope = 0; i_scope < 2; ++i_scope) {
            const char* prefix = i_scope == 0 ? "global_" : "";
            auto& vec_rmse = i_scope == 0 ? vec_global_rmse : vec_local_rmse;
            TFile file_pca(TString::Format("%s/grid_%spca_%s_summary.root", comparison_directory,
                                           prefix, kMethods[i_method]), "READ");
            auto* t_summary = file_pca.Get<TTree>("data/summary");
            if (!t_summary) {
                std::cerr << "无法读取 PCA 汇总树：" << file_pca.GetName() << '\n';
                return;
            }
            std::string* pca_cell_ptr = nullptr;
            int removed_components = 0;
            double waveform_rmse = 0.;
            t_summary->SetBranchAddress("cell", &pca_cell_ptr);
            t_summary->SetBranchAddress("removed_components", &removed_components);
            t_summary->SetBranchAddress("waveform_rmse", &waveform_rmse);
            for (Long64_t i_evt = 0; i_evt < t_summary->GetEntries(); ++i_evt) {
                t_summary->GetEntry(i_evt);
                // 两种 PCA 的 K=0 相同，这一项只从协方差 PCA 读取。
                if (removed_components != 3 && (i_method != 0 || removed_components != 0))
                    continue;
                const auto match_index = std::find(vec_cells.begin(), vec_cells.end(), *pca_cell_ptr);
                if (match_index == vec_cells.end()) {
                    std::cerr << "PCA 格号不在 GLS 对照树中：" << *pca_cell_ptr << '\n';
                    return;
                }
                auto& point_value = vec_rmse[match_index - vec_cells.begin()];
                if (removed_components == 0)
                    point_value.waveform_rmse_k0 = waveform_rmse;
                else
                    point_value.waveform_rmse_k3 = waveform_rmse;
            }
        }
        for (std::size_t i_cell = 0; i_cell < vec_cells.size(); ++i_cell) {
            if (vec_global_rmse[i_cell].waveform_rmse_k3 < 0. || vec_local_rmse[i_cell].waveform_rmse_k3 < 0. ||
                (i_method == 0 && (vec_global_rmse[i_cell].waveform_rmse_k0 < 0. || vec_local_rmse[i_cell].waveform_rmse_k0 < 0.))) {
                std::cerr << "PCA 缺少全局或本格结果：" << kMethods[i_method] << "，" << vec_cells[i_cell] << '\n';
                return;
            }
            // 仅为缩短坐标轴数字，波形图以 10⁻⁶ 模拟幅度为单位。
            if (i_method == 0)
                g_graphs[3].AddPoint(vec_global_rmse[i_cell].waveform_rmse_k0 * 1.e6, vec_local_rmse[i_cell].waveform_rmse_k0 * 1.e6);
            g_graphs[4 + i_method].AddPoint(vec_global_rmse[i_cell].waveform_rmse_k3 * 1.e6, vec_local_rmse[i_cell].waveform_rmse_k3 * 1.e6);
        }
    }

    // ===== 3. 画逐格配对图并保存整张画布 =====
    const char* kNames[]{"gls_bias", "gls_sd", "gls_rmse", "waveform_rmse_k0",
                        "covariance_pca_rmse_k3", "correlation_pca_rmse_k3"};
    const char* kTitles[]{"GLS bias", "GLS sample SD", "GLS RMSE", "Waveform RMSE, K = 0",
                         "Covariance PCA RMSE, K = 3", "Correlation PCA RMSE, K = 3"};
    TCanvas c_comparison("grid_comparison", TString::Format("%s | X_{center}", sample_label), 1500, 1000);
    c_comparison.Divide(3, 2, 0.005, 0.008);
    for (int i_metric = 0; i_metric < kPlots; ++i_metric) {
        auto* p_pad = c_comparison.cd(i_metric + 1);
        p_pad->SetMargin(0.15, 0.04, 0.15, 0.11);
        p_pad->SetTicks(1, 1);
        auto& g_graph = g_graphs[i_metric];
        const char* unit_label = i_metric < 3 ? "electrons" : "10^{-6} sim. amplitude";
        g_graph.SetName(kNames[i_metric]);
        g_graph.SetTitle(TString::Format("%s;Global (%s);Per cell (%s)", kTitles[i_metric], unit_label, unit_label));
        g_graph.SetMarkerStyle(20);
        g_graph.SetMarkerSize(0.75);
        g_graph.SetMarkerColor(kBlue + 2);

        // 横纵轴用同一范围，以等值线判断每格结果的变化。
        double axis_min = 0., axis_max = 0.;
        for (int i_point = 0; i_point < g_graph.GetN(); ++i_point) {
            axis_min = std::min({axis_min, g_graph.GetPointX(i_point), g_graph.GetPointY(i_point)});
            axis_max = std::max({axis_max, g_graph.GetPointX(i_point), g_graph.GetPointY(i_point)});
        }
        const double margin = axis_max > axis_min ? 0.06 * (axis_max - axis_min) : 1.;
        axis_min = i_metric == 0 ? axis_min - margin : 0.;
        axis_max += margin;
        g_graph.GetXaxis()->SetLimits(axis_min, axis_max);
        g_graph.GetYaxis()->SetTitleOffset(1.45);
        g_graph.GetXaxis()->SetNdivisions(505);
        g_graph.GetYaxis()->SetNdivisions(505);
        g_graph.SetMinimum(axis_min);
        g_graph.SetMaximum(axis_max);
        g_graph.Draw("AP");
        TLine line_equality;
        line_equality.SetLineColor(kGray + 1);
        line_equality.SetLineStyle(2);
        line_equality.DrawLine(axis_min, axis_min, axis_max, axis_max);
    }
    c_comparison.Update();

    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie() || c_comparison.Write() <= 0) {
        std::cerr << "无法保存逐格对照画布：" << output_file << '\n';
        return;
    }
    TNamed("comparison_directory", comparison_directory).Write();
    TNamed("definition", "X_center 独立验证。每个点对应同一格，横轴用全局训练结果，"
                         "纵轴用本格训练结果。虚线为等值线。").Write();
}
