#include "../../../../../../../pubilc/RootPlotUtils.h"
#include "../../../data/strip/garfield_strip_channels_AIinit.h"

#include <TGraph.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TPaveText.h>
#include <TSystem.h>

#include <array>
#include <iostream>

// 读取逐条训练 PC 和独立保存的形状统计，画本条对照及八条 PC1、PC2 叠加图。
void garfield_strip_pca_shape_plot_AIinit(const char* pca_file, const char* shape_file, const char* output_file) {
    TFile file_pca(pca_file, "READ"), file_shape(shape_file, "READ");
    auto* dir_shape_data = file_shape.GetDirectory("data");
    auto* t_statistics = file_shape.Get<TTree>("data/shape_statistics");
    if (file_pca.IsZombie() || !dir_shape_data || !t_statistics)
        return;
    double mat_cosine_means[8][27]{}, mat_cosine_derivs[8][27]{}, mat_span[8][27]{};
    int i_chan = 0, i_comp = 0;
    double cosine_mean = 0., cosine_deriv = 0., span_frac = 0.;
    t_statistics->SetBranchAddress("channel", &i_chan);
    t_statistics->SetBranchAddress("component", &i_comp);
    t_statistics->SetBranchAddress("cosine_mean", &cosine_mean);
    t_statistics->SetBranchAddress("cosine_derivative", &cosine_deriv);
    t_statistics->SetBranchAddress("two_template_projection_fraction", &span_frac);
    for (Long64_t i_entry = 0; i_entry < t_statistics->GetEntries(); ++i_entry) {
        if (t_statistics->GetEntry(i_entry) <= 0)
            return;
        mat_cosine_means[i_chan][i_comp - 1] = std::abs(cosine_mean);
        mat_cosine_derivs[i_chan][i_comp - 1] = std::abs(cosine_deriv);
        mat_span[i_chan][i_comp - 1] = span_frac;
    }
    t_statistics->ResetBranchAddresses();
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie())
        return;
    auto* dir_plots = file_out.mkdir("shape");
    TVectorD vec_times(27);
    double vec_index[27]{};
    for (int i_t = 0; i_t < 27; ++i_t) {
        vec_times[i_t] = 25. * (i_t + 1);
        vec_index[i_t] = i_t + 1;
    }
    for (i_chan = 0; i_chan < 8; ++i_chan) {
        const TString channel_name = Form("channel%d", i_chan);
        const auto* mat_components = file_pca.Get<TMatrixD>("data/" + channel_name + "/training_components");
        const auto* vec_mean = dir_shape_data->Get<TVectorD>(channel_name + "/unit_mean_shape");
        const auto* vec_time_deriv = dir_shape_data->Get<TVectorD>(channel_name + "/unit_derivative_shape");
        const auto* mat_projection = dir_shape_data->Get<TMatrixD>(channel_name + "/two_template_fitted_components");
        if (!mat_components || !vec_mean || !vec_time_deriv || !mat_projection)
            return;
        const auto& vec_mean_shape = *vec_mean;
        const auto& vec_derivative = *vec_time_deriv;
        const auto& mat_fitted = *mat_projection;
        const double* vec_cosine_means = mat_cosine_means[i_chan];
        const double* vec_cosine_derivs = mat_cosine_derivs[i_chan];
        const double* vec_span = mat_span[i_chan];
        // ===== 4. 沿用训练PC方向，与单位范数参考形状及其联合投影比较 =====
        auto* dir_chan = dir_plots->mkdir(channel_name.Data());
        TCanvas c_shapes("firstThreeShapes", channel_name.Data(), 1800, 650);
        c_shapes.Divide(3, 1);
        for (int i_pc = 0; i_pc < 3; ++i_pc) {
            c_shapes.cd(i_pc + 1);
            const TVectorD vec_direction(TMatrixDColumn_const(*mat_components, i_pc));
            const TVectorD vec_fitted(TMatrixDColumn_const(mat_fitted, i_pc));
            const TVectorD* p_vec_curves[4] = {&vec_direction, &vec_mean_shape, &vec_derivative, &vec_fitted};
            const char* k_curve_labels[4] = {"PC (positive peak)", "Mean shape", "Time derivative", "Two-template projection"};
            const int k_shape_colors[4] = {kBlack, kBlue + 1, kRed + 1, kGreen + 2};
            double extent = 0.;
            for (const auto* p_curve : p_vec_curves) {
                for (int i_t = 0; i_t < 27; ++i_t)
                    extent = std::max(extent, std::abs((*p_curve)[i_t]));
            }
            TLegend legend(.40, .66, .95, .88);
            for (int i_curve = 0; i_curve < 4; ++i_curve) {
                TGraph g_graph(27, vec_times.GetMatrixArray(), p_vec_curves[i_curve]->GetMatrixArray());
                g_graph.SetName(Form("shape_PC%d_curve%d", i_pc + 1, i_curve));
                g_graph.SetTitle(Form("%s PC%d;Time [ns];Shape amplitude (unit norm)", GarfieldStrip::kLabels[i_chan], i_pc + 1));
                g_graph.SetLineColor(k_shape_colors[i_curve]);
                g_graph.SetLineStyle(i_curve + 1);
                g_graph.SetLineWidth(2);
                g_graph.SetMinimum(-1.08 * extent);
                g_graph.SetMaximum(1.08 * extent);
                legend.AddEntry(g_graph.DrawClone(i_curve == 0 ? "AL" : "L SAME"), k_curve_labels[i_curve], "l");
            }
            legend.DrawClone();
            TPaveText pave_text(.40, .42, .95, .60, "NDC");
            pave_text.AddText(Form("|cos(PC, mean)| = %.4f", vec_cosine_means[i_pc]));
            pave_text.AddText(Form("|cos(PC, derivative)| = %.4f", vec_cosine_derivs[i_pc]));
            pave_text.AddText(Form("cos(mean, derivative) = %.4g", vec_mean_shape * vec_derivative));
            pave_text.DrawClone();
        }
        c_shapes.Modified();
        c_shapes.Update();
        dir_chan->cd();
        c_shapes.Write();
        TCanvas c_summary("shapeOverlap", channel_name.Data(), 1100, 750);
        TLegend legend(.47, .65, .94, .86);
        const double* vec_values[3] = {vec_cosine_means, vec_cosine_derivs, vec_span};
        const char* k_overlap_labels[3] = {"|cos(PC, mean)|", "|cos(PC, derivative)|", "Two-template squared projection"};
        for (int i_curve = 0; i_curve < 3; ++i_curve) {
            TGraph g_graph(27, vec_index, vec_values[i_curve]);
            g_graph.SetName(Form("shape_overlap_curve%d", i_curve));
            g_graph.SetTitle(Form("%s | PCA shape overlap;Principal component;Overlap", channel_name.Data()));
            g_graph.SetMinimum(0.);
            g_graph.SetMaximum(1.05);
            g_graph.SetLineColor(i_curve == 0 ? kBlue + 1 : i_curve == 1 ? kRed + 1 : kGreen + 2);
            g_graph.SetMarkerStyle(20 + i_curve);
            g_graph.SetLineStyle(i_curve + 1);
            legend.AddEntry(g_graph.DrawClone(i_curve == 0 ? "ALP" : "LP SAME"), k_overlap_labels[i_curve], "lp");
        }
        legend.DrawClone();
        c_summary.Modified();
        c_summary.Update();
        c_summary.Write();
    }
    // ===== 5. 分别叠加八条PC1、PC2；保留单位范数，只将绝对峰值方向调为正 =====
    // 【定义】pcRange为这两组单位范数PC的最大绝对幅度，两张汇总图共用对称纵轴。
    double pc_range = 0.;
    for (int i_pc = 0; i_pc < 2; ++i_pc)
        for (int i_strip = 0; i_strip < 8; ++i_strip) {
            const auto* mat_components = file_pca.Get<TMatrixD>(Form("data/channel%d/training_components", i_strip));
            const TVectorD vec_direction(TMatrixDColumn_const(*mat_components, i_pc)); // 独立复制本条已有训练PC，不改写输入。
            pc_range = std::max(pc_range, std::max(std::abs(vec_direction.Min()), std::abs(vec_direction.Max())));
        }
    auto* dir_comparison = dir_plots->mkdir("comparison");
    const char* k_group_labels[3] = {"X: center + neighbors", "X: two-strip readout", "Y: center + neighbors"};
    const int k_chan_colors[8] = {kBlue + 1, kBlue + 1, kBlue + 1, kOrange + 7, kOrange + 7, kGreen + 2, kGreen + 2, kGreen + 2};
    const int k_styles[8] = {1, 2, 7, 2, 7, 1, 2, 7}; // 模式用颜色区分，中心/左/右条用线型区分。
    for (int i_pc = 0; i_pc < 2; ++i_pc) {
        TCanvas c_pc(Form("PC%d", i_pc + 1), "Strip principal-component comparison", 2000, 800);
        c_pc.Divide(2, 1);
        c_pc.GetPad(1)->SetPad(0., 0., .60, 1.);
        c_pc.GetPad(2)->SetPad(.60, 0., 1., 1.);
        TGraph* p_graphs[8]{}; // 指向画布持有的曲线，供右侧图例直接引用。
        c_pc.cd(1);
        for (int i_strip = 0; i_strip < 8; ++i_strip) {
            const auto* mat_components = file_pca.Get<TMatrixD>(Form("data/channel%d/training_components", i_strip));
            TVectorD vec_direction(TMatrixDColumn_const(*mat_components, i_pc));
            if (std::abs(vec_direction.Min()) > std::abs(vec_direction.Max()))
                vec_direction *= -1.; // 仅翻转显示副本；不取绝对值，不重新缩放。
            TGraph g_graph(27, vec_times.GetMatrixArray(), vec_direction.GetMatrixArray());
            g_graph.SetName(Form("pc%d_channel%d", i_pc + 1, i_strip));
            g_graph.SetTitle(Form("Strip PC%d: covariance PCA;Time [ns];PC amplitude (unit norm)", i_pc + 1));
            g_graph.SetLineColor(k_chan_colors[i_strip]);
            g_graph.SetLineStyle(k_styles[i_strip]);
            g_graph.SetLineWidth(3);
            g_graph.SetMinimum(-1.12 * pc_range);
            g_graph.SetMaximum(1.12 * pc_range);
            p_graphs[i_strip] = static_cast<TGraph*>(g_graph.DrawClone(i_strip == 0 ? "AL" : "L SAME"));
        }
        c_pc.cd(2);
        TLegend legend(.02, .04, .98, .86);
        legend.SetHeader("Training share (%), M, D", "C");
        legend.SetBorderSize(0);
        legend.SetFillStyle(0);
        legend.SetTextFont(42);
        legend.SetTextSize(.03);
        legend.SetMargin(.15);
        const char* k_positions[3] = {"Left strip", "Center strip", "Right strip"};
        for (int i_group = 0; i_group < 3; ++i_group) {
            if (i_group > 0)
                legend.AddEntry(static_cast<TObject*>(nullptr), "", "");
            legend.AddEntry(static_cast<TObject*>(nullptr), k_group_labels[i_group], "")->SetTextFont(62);
            for (int i_col = 0; i_col < GarfieldStrip::kSizes[i_group]; ++i_col) {
                const int i_strip = GarfieldStrip::kChannels[i_group][i_col];
                const auto* vec_eigenvalues = file_pca.Get<TVectorD>(Form("data/channel%d/training_eigenvalues", i_strip));
                // 【定义】占比为本条该PC特征值除以本条全部27个特征值之和，不在条之间相加。
                const double variance_percent = 100. * (*vec_eigenvalues)[i_pc] / vec_eigenvalues->Sum();
                const auto* mat_components = file_pca.Get<TMatrixD>(Form("data/channel%d/training_components", i_strip));
                const TVectorD vec_direction(TMatrixDColumn_const(*mat_components, i_pc));
                const auto* vec_unit_mean = dir_shape_data->Get<TVectorD>(Form("channel%d/unit_mean_shape", i_strip));
                const auto* vec_unit_deriv = dir_shape_data->Get<TVectorD>(Form("channel%d/unit_derivative_shape", i_strip));
                // 【定义】M、D为PC与训练平均波形、时间导数的绝对余弦；三者均已单位范数化，不减时间均值。
                const double mean_similarity = std::abs(vec_direction * (*vec_unit_mean));
                const double deriv_similarity = std::abs(vec_direction * (*vec_unit_deriv));
                legend.AddEntry(p_graphs[i_strip], Form("%s (%.2f%%; M=%.3f; D=%.3f)", k_positions[GarfieldStrip::kSizes[i_group] == 2 ? 2 * i_col : i_col], variance_percent, mean_similarity, deriv_similarity), "l");
            }
        }
        legend.DrawClone();
        TPaveText note_similarity(.03, .89, .97, .99, "NDC");
        note_similarity.SetName("similarity_definition");
        note_similarity.SetBorderSize(0);
        note_similarity.SetFillStyle(0);
        note_similarity.SetTextFont(42);
        note_similarity.SetTextSize(.027);
        note_similarity.AddText("M = |cos(PC, training mean)|");
        note_similarity.AddText("D = |cos(PC, time derivative of training mean)|");
        note_similarity.DrawClone();
        c_pc.Modified();
        c_pc.Update();
        dir_comparison->cd();
        c_pc.Write();
    }
    file_out.cd();
    TNamed("pca_file", pca_file).Write();
    TNamed("shape_file", shape_file).Write();
}
