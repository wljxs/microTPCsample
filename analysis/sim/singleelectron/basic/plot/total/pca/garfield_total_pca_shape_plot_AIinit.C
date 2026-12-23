#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TString.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <iostream>

// 读取 PCA 的 shape.root，画前 3 个 PC 和全部 27 个 PC 的形状对照。
void garfield_total_pca_shape_plot_AIinit(const char* shape_file, const char* output_file) {
    TFile file_in(shape_file, "READ");
    const auto* mat_directions = file_in.Get<TMatrixD>("data/X_center/training_components");
    const auto* vec_mean_shape = file_in.Get<TVectorD>("data/X_center/unit_mean_shape");
    const auto* vec_derivative_shape = file_in.Get<TVectorD>("data/X_center/unit_derivative_shape");
    const auto* mat_fitted = file_in.Get<TMatrixD>("data/X_center/two_template_fitted_components");
    auto* t_statistics = file_in.Get<TTree>("data/X_center/shape_statistics");
    if (!mat_directions || !vec_mean_shape || !vec_derivative_shape || !mat_fitted || !t_statistics) {
        std::cerr << "无法读取 PCA 形状统计：" << shape_file << '\n';
        return;
    }

    constexpr int kSamples = 27;
    const char* kNames[]{"component", "mean_shape", "derivative_shape", "template_projection"};
    const char* kLabels[]{"PC", "Training mean shape", "Time derivative", "Two-template projection"};
    const int kColors[]{kBlack, kBlue + 1, kRed + 1, kGreen + 2};
    TCanvas c_shapes("firstThreeShapes", "X_{center} PCA shape comparison", 1600, 540);
    c_shapes.Divide(3, 1);
    for (int i_pc = 0; i_pc < 3; ++i_pc) {
        const TVectorD vec_direction(TMatrixDColumn_const(*mat_directions, i_pc));
        const TVectorD vec_projection(TMatrixDColumn_const(*mat_fitted, i_pc));
        const TVectorD* vec_curves[]{&vec_direction, vec_mean_shape, vec_derivative_shape, &vec_projection};
        double shape_extent = 0.;
        for (const auto* curve_ptr : vec_curves)
            shape_extent = std::max({shape_extent, std::abs(curve_ptr->Min()), std::abs(curve_ptr->Max())});
        c_shapes.cd(i_pc + 1);
        TLegend legend_shape(.43, .61, .89, .88);
        legend_shape.SetBorderSize(0);
        for (int i_curve = 0; i_curve < 4; ++i_curve) {
            TGraph g_graph(kSamples);
            g_graph.SetName(kNames[i_curve]);
            g_graph.SetTitle(TString::Format("PC%d shape comparison;Time [ns];Shape amplitude", i_pc + 1));
            g_graph.SetLineColor(kColors[i_curve]);
            g_graph.SetLineWidth(2);
            g_graph.SetMinimum(-1.1 * shape_extent);
            g_graph.SetMaximum(1.1 * shape_extent);
            for (int i_t = 0; i_t < kSamples; ++i_t)
                g_graph.SetPoint(i_t, 25. * (i_t + 1), (*vec_curves[i_curve])[i_t]);
            legend_shape.AddEntry(g_graph.DrawClone(i_curve == 0 ? "AL" : "L SAME"), kLabels[i_curve], "l");
        }
        legend_shape.AddEntry(static_cast<TObject*>(nullptr),
                        TString::Format("M = %.3f, D = %.3f", std::abs(vec_direction * *vec_mean_shape),
                                        std::abs(vec_direction * *vec_derivative_shape)), "");
        legend_shape.DrawClone();
    }

    int component_index = 0;
    double cosine_mean = 0., cosine_derivative = 0., span_fraction = 0.;
    t_statistics->SetBranchAddress("component", &component_index);
    t_statistics->SetBranchAddress("cosine_mean", &cosine_mean);
    t_statistics->SetBranchAddress("cosine_derivative", &cosine_derivative);
    t_statistics->SetBranchAddress("span_fraction", &span_fraction);
    TGraph g_overlap[3];
    for (Long64_t i_evt = 0; i_evt < t_statistics->GetEntries(); ++i_evt) {
        t_statistics->GetEntry(i_evt);
        g_overlap[0].AddPoint(component_index, std::abs(cosine_mean));
        g_overlap[1].AddPoint(component_index, std::abs(cosine_derivative));
        g_overlap[2].AddPoint(component_index, span_fraction);
    }
    TCanvas c_summary("shapeOverlap", "X_{center} PCA template overlap", 960, 660);
    const char* kMetricNames[]{"cosine_mean", "cosine_derivative", "span_fraction"};
    const char* kMetricLabels[]{"|cos(PC, mean)|", "|cos(PC, derivative)|", "Two-template squared projection"};
    TLegend legend_overlap(.53, .72, .91, .89);
    legend_overlap.SetBorderSize(0);
    for (int i_metric = 0; i_metric < 3; ++i_metric) {
        auto& g_graph = g_overlap[i_metric];
        g_graph.SetName(kMetricNames[i_metric]);
        g_graph.SetTitle("Template overlap by component;PC index;Overlap");
        g_graph.SetMinimum(0.);
        g_graph.SetMaximum(1.05);
        g_graph.SetMarkerStyle(20 + i_metric);
        g_graph.SetMarkerColor(kColors[i_metric + 1]);
        g_graph.SetLineColor(kColors[i_metric + 1]);
        legend_overlap.AddEntry(g_graph.DrawClone(i_metric == 0 ? "ALP" : "LP SAME"), kMetricLabels[i_metric], "lp");
    }
    legend_overlap.DrawClone();

    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie() || c_shapes.Write() <= 0 || c_summary.Write() <= 0) {
        std::cerr << "无法保存 PCA 形状画布：" << output_file << '\n';
        return;
    }
    TNamed("shape_file", shape_file).Write();
}
