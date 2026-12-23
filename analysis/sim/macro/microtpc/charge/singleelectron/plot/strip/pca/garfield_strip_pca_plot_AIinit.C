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

namespace {
void draw_strip_pca(TDirectory& dir_plots, int i_chan, const char* channel_name, const char* title,
                                   Long64_t n_training, Long64_t n_validation, const TMatrixD& mat_upca,
                                   const double vec_training_fraction[27], const double mat_fractions[2][28],
                                   const TMatrixD& mat_var_validation, const std::array<TMatrixD, 4>& mat_display_validation,
                                   const TMatrixD& mat_mean_validation_after) {
    const char* k_removal_labels[4] = {"K=0: before PCA removal", "K=1: remove PC1", "K=2: remove PC1-2", "K=3: remove PC1-3"};
    double vec_time[27];
    double vec_component[27];
    double vec_removed[28];
    for (int i_t = 0; i_t < 27; ++i_t) {
        vec_time[i_t] = 25. * (i_t + 1);
        vec_component[i_t] = i_t + 1;
    }
    for (int i_pc = 0; i_pc <= 27; ++i_pc) {
        vec_removed[i_pc] = i_pc;
    }
    TCanvas c_pca(Form("pca_%s", channel_name), title, 1500, 1000);
    c_pca.Divide(2, 2);
    for (int i_panel = 1; i_panel <= 4; ++i_panel) {
        c_pca.GetPad(i_panel)->SetLeftMargin(.16);
        c_pca.GetPad(i_panel)->SetBottomMargin(.14);
        c_pca.GetPad(i_panel)->SetTopMargin(.14);
    }
    c_pca.cd(1);
    TGraph g_spectrum(27, vec_component, vec_training_fraction);
    g_spectrum.SetName("training_pc_variance_fraction");
    g_spectrum.SetTitle(Form("%s | TRAIN N=%lld;PC index p (descending variance);%s", title, n_training,
                           "#lambda_{p}/tr(V_{train})"));
    g_spectrum.SetLineWidth(2);
    g_spectrum.SetMarkerStyle(20);
    g_spectrum.DrawClone("ALP");
    c_pca.cd(2);
    TGraph g_training(28, vec_removed, mat_fractions[0]);
    g_training.SetName("training_remaining_total_variance_fraction");
    g_training.SetTitle(Form("%s | remaining total variance;Removed PCs K (K=0: before);tr(V_{K})/tr(V_{0})", title));
    g_training.SetLineColor(kBlack);
    g_training.SetMarkerColor(kBlack);
    g_training.SetMarkerStyle(20);
    g_training.SetLineStyle(2);
    g_training.SetLineWidth(2);
    g_training.SetMinimum(0.);
    double max_remaining = 1.;
    for (int sample_kind = 0; sample_kind < 2; ++sample_kind)
        for (int i_pc = 0; i_pc <= 27; ++i_pc)
            max_remaining = std::max(max_remaining, mat_fractions[sample_kind][i_pc]);
    g_training.SetMaximum(1.05 * max_remaining);
    auto* p_drawn_train = g_training.DrawClone("ALP");
    TGraph g_validation(28, vec_removed, mat_fractions[1]);
    g_validation.SetName("validation_remaining_total_variance_fraction");
    g_validation.SetLineColor(kRed + 1);
    g_validation.SetMarkerColor(kRed + 1);
    g_validation.SetMarkerStyle(24);
    g_validation.SetLineWidth(2);
    auto* p_drawn_validation = g_validation.DrawClone("LP SAME");
    TLegend legend_var(.40, .67, .93, .87);
    legend_var.SetBorderSize(0);
    legend_var.SetFillStyle(0);
    legend_var.AddEntry(p_drawn_train, Form("Training (even), N=%lld", n_training), "lp");
    legend_var.AddEntry(p_drawn_validation, Form("Validation (odd), N=%lld", n_validation), "lp");
    legend_var.DrawClone();
    c_pca.cd(3);
    const int k_colors[] = {kBlack, kBlue + 1, kGreen + 2, kRed + 1};
    double max_variance = 0.;
    for (int i_pc = 0; i_pc <= 3; ++i_pc) {
        for (int i_t = 0; i_t < 27; ++i_t)
            max_variance = std::max(max_variance, mat_var_validation(i_t, i_pc));
    }
    auto* frame = gPad->DrawFrame(25., 0., 675., 1.2 * max_variance);
    frame->SetTitle(Form("%s | VALIDATION time variance;t [ns];Var[r_{K}(t)] [signal^{2}]", title));
    TLegend legend_time(.35, .63, .94, .88);
    legend_time.SetHeader("Percent left = total variance trace ratio", "C");
    legend_time.SetBorderSize(0);
    legend_time.SetFillStyle(0);
    legend_time.SetTextSize(.027);
    for (int i_pc = 0; i_pc <= 3; ++i_pc) {
        const TVectorD vec_values(TMatrixDColumn_const(mat_var_validation, i_pc)); // 独立复制K对应的27点验证方差。
        TGraph g_curve(27, vec_time, vec_values.GetMatrixArray());
        g_curve.SetName(Form("validation_time_variance_K%d", i_pc));
        g_curve.SetLineColor(k_colors[i_pc]);
        g_curve.SetLineWidth(2);
        auto* p_drawn = g_curve.DrawClone("L SAME");
        legend_time.AddEntry(p_drawn, Form("%s (%.3g%% left)", k_removal_labels[i_pc], 100. * mat_fractions[1][i_pc]), "l");
    }
    legend_time.DrawClone();
    c_pca.cd(4);
    TLegend legend_comp(.60, .68, .91, .88);
    legend_comp.SetBorderSize(0);
    legend_comp.SetFillStyle(0);
    // 前三个PC共用对称纵轴，避免只按PC1定范围而截掉PC2/PC3的正负部分。
    double pc_extent = 0.;
    for (int i_pc = 0; i_pc < 3; ++i_pc) {
        for (int i_t = 0; i_t < 27; ++i_t)
            pc_extent = std::max(pc_extent, std::abs(mat_upca(i_t, i_pc)));
    }
    for (int i_pc = 0; i_pc < 3; ++i_pc) {
        const TVectorD vec_direction(TMatrixDColumn_const(mat_upca, i_pc)); // 独立复制训练PC，原Upca不变。
        TGraph g_curve(27, vec_time, vec_direction.GetMatrixArray());
        g_curve.SetName(Form("training_PC%d", i_pc + 1));
        g_curve.SetTitle(Form("%s | TRAIN PC shapes;t [ns];u_{p}(t), #sum_{j}u_{p,j}^{2}=1", title));
        g_curve.SetLineColor(k_colors[i_pc + 1]);
        g_curve.SetLineWidth(2);
        if (i_pc == 0) {
            g_curve.SetMinimum(-1.15 * pc_extent);
            g_curve.SetMaximum(1.15 * pc_extent);
        }
        auto* p_drawn = g_curve.DrawClone(i_pc == 0 ? "AL" : "L SAME");
        legend_comp.AddEntry(p_drawn, Form("PC%d: %.3g%% train variance", i_pc + 1, 100. * vec_training_fraction[i_pc]), "l");
    }
    legend_comp.DrawClone();
    dir_plots.cd();
    c_pca.Modified();
    c_pca.Update();
    c_pca.Write();
    TCanvas c_matrices(Form("covariance_%s", channel_name), title, 1400, 1000);
    c_matrices.Divide(2, 2);
    const double scale = max_variance;
    for (int i_pc = 0; i_pc <= 3; ++i_pc) {
        c_matrices.cd(i_pc + 1);
        gPad->SetRightMargin(.17);
        gPad->SetTopMargin(.20);
        TH2D h2_matrix(Form("V_K%d_%d", i_pc, i_chan), Form("%s | %s;t_{i} [ns];t_{j} [ns]", title, k_removal_labels[i_pc]), 27, 12.5, 687.5, 27, 12.5, 687.5);
        h2_matrix.SetDirectory(nullptr);
        h2_matrix.SetStats(false);
        for (int i_t = 0; i_t < 27; ++i_t) {
            for (int i_t2 = 0; i_t2 < 27; ++i_t2) {
                h2_matrix.SetBinContent(i_t + 1, i_t2 + 1, mat_display_validation[i_pc](i_t, i_t2));
            }
        }
        h2_matrix.SetMinimum(-scale);
        h2_matrix.SetMaximum(scale);
        h2_matrix.GetZaxis()->SetTitle("Cov[r_{K}(t_{i}),r_{K}(t_{j})] [signal^{2}]");
        h2_matrix.SetMarkerSize(.35);
        h2_matrix.DrawCopy("COLZ TEXT");
        TLatex text_sample;
        text_sample.SetNDC();
        text_sample.SetTextSize(.029);
        text_sample.DrawLatex(.15, .86, Form("VALIDATION N=%lld; total variance left %.4g%%; shared color scale", n_validation, 100. * mat_fractions[1][i_pc]));
    }
    dir_plots.cd();
    c_matrices.Modified();
    c_matrices.Update();
    c_matrices.Write();

    // 验证残差相关矩阵按各K自身方差归一化，统一色标，零方差时间点的相关系数记0。
    TCanvas c_correlations(Form("correlation_%s", channel_name), title, 1400, 1000);
    c_correlations.Divide(2, 2);
    for (int i_pc = 0; i_pc <= 3; ++i_pc) {
        c_correlations.cd(i_pc + 1);
        gPad->SetLeftMargin(.14);
        gPad->SetRightMargin(.18);
        gPad->SetBottomMargin(.14);
        gPad->SetTopMargin(.18);
        TH2D h2_correlation(Form("R_K%d_%d", i_pc, i_chan),
                         Form("%s | %s;t_{i} [ns];t_{j} [ns]", title, k_removal_labels[i_pc]),
                         27, 12.5, 687.5, 27, 12.5, 687.5);
        h2_correlation.SetDirectory(nullptr);
        h2_correlation.SetStats(false);
        const auto& mat_vwave = mat_display_validation[i_pc]; // 本K下27×27验证残差协方差，只读使用。
        for (int i_t = 0; i_t < 27; ++i_t) {
            for (int i_t2 = 0; i_t2 < 27; ++i_t2) {
                const double denominator = mat_vwave(i_t, i_t) > 0. && mat_vwave(i_t2, i_t2) > 0.
                                         ? std::sqrt(mat_vwave(i_t, i_t) * mat_vwave(i_t2, i_t2)) : 0.;
                h2_correlation.SetBinContent(i_t + 1, i_t2 + 1, denominator > 0. ? mat_vwave(i_t, i_t2) / denominator : 0.);
            }
        }
        h2_correlation.SetMinimum(-1.);
        h2_correlation.SetMaximum(1.);
        h2_correlation.GetZaxis()->SetTitle("Residual correlation");
        h2_correlation.SetMarkerSize(.35);
        h2_correlation.DrawCopy("COLZ TEXT");
        TLatex text_sample;
        text_sample.SetNDC();
        text_sample.SetTextSize(.029);
        text_sample.DrawLatex(.15, .87, Form("VALIDATION N=%lld; shared color scale [-1,1]", n_validation));
    }
    dir_plots.cd();
    c_correlations.Modified();
    c_correlations.Update();
    c_correlations.Write();

    // 平均残差及其事件SD来自同一投影验证样本；SD带围绕各K的真实均值，不强制均值为0。
    double residual_extent = 1.e-15;
    for (int i_pc = 0; i_pc <= 3; ++i_pc) {
        for (int i_t = 0; i_t < 27; ++i_t) {
            const double vec_sd = std::sqrt(std::max(0., mat_display_validation[i_pc](i_t, i_t)));
            residual_extent = std::max(residual_extent, std::abs(mat_mean_validation_after(i_t, i_pc)) + vec_sd);
        }
    }
    TCanvas c_residual_sd(Form("meanResidualSD_%s", channel_name), title, 1400, 1000);
    c_residual_sd.Divide(2, 2);
    double vec_zeros[27]{};
    for (int i_pc = 0; i_pc <= 3; ++i_pc) {
        c_residual_sd.cd(i_pc + 1);
        gPad->SetLeftMargin(.16);
        gPad->SetRightMargin(.05);
        gPad->SetBottomMargin(.14);
        gPad->SetTopMargin(.18);
        const TVectorD vec_mean(TMatrixDColumn_const(mat_mean_validation_after, i_pc)); // 独立复制本K的27点验证均值，原矩阵不变。
        double vec_sd[27]{};
        for (int i_t = 0; i_t < 27; ++i_t)
            vec_sd[i_t] = std::sqrt(std::max(0., mat_display_validation[i_pc](i_t, i_t)));
        TGraphErrors g_band(27, vec_time, vec_mean.GetMatrixArray(), vec_zeros, vec_sd);
        g_band.SetName(Form("residual_SD_K%d", i_pc));
        g_band.SetTitle(Form("%s | %s;t [ns];Mean residual [signal]", title, k_removal_labels[i_pc]));
        g_band.SetFillColor(kBlue - 7);
        g_band.SetFillStyle(1001);
        g_band.SetLineColor(kBlue + 1);
        g_band.SetMinimum(-1.15 * residual_extent);
        g_band.SetMaximum(1.15 * residual_extent);
        auto* frame = gPad->DrawFrame(25., -1.15 * residual_extent, 675., 1.15 * residual_extent);
        frame->SetTitle(g_band.GetTitle());
        auto* p_drawn_band = g_band.DrawClone("3 SAME");
        TLine zero(25., 0., 675., 0.);
        zero.SetLineColor(kGray + 2);
        zero.SetLineStyle(2);
        zero.DrawClone("SAME");
        TGraph g_mean(27, vec_time, vec_mean.GetMatrixArray());
        g_mean.SetName(Form("mean_residual_K%d", i_pc));
        g_mean.SetLineColor(kBlue + 1);
        g_mean.SetLineWidth(2);
        auto* p_drawn_mean = g_mean.DrawClone("L SAME");
        TLegend legend(.51, .68, .94, .84);
        legend.SetFillStyle(0);
        legend.SetBorderSize(0);
        legend.SetTextSize(.03);
        legend.AddEntry(p_drawn_mean, "Mean residual", "l");
        legend.AddEntry(p_drawn_band, "Residual #pm event SD", "f");
        legend.DrawClone();
        TLatex text_sample;
        text_sample.SetNDC();
        text_sample.SetTextSize(.029);
        text_sample.DrawLatex(.17, .87, Form("VALIDATION N=%lld; variance left %.4g%%", n_validation, 100. * mat_fractions[1][i_pc]));
    }
    dir_plots.cd();
    c_residual_sd.Modified();
    c_residual_sd.Update();
    c_residual_sd.Write();
}

} // namespace

// 读取逐条残差 PCA 的基底和 K=0–27 统计。图只使用已保存的训练与验证数值。
void garfield_strip_pca_plot_AIinit(const char* pca_file, const char* output_file) {
    TFile file_in(pca_file, "READ");
    auto* t_summary = file_in.Get<TTree>("data/variance_summary");
    if (file_in.IsZombie() || !t_summary)
        return;
    double mat_fractions[8][2][28]{};
    int i_chan = 0, sample_kind = 0, removed_components = 0;
    double fraction = 0.;
    t_summary->SetBranchAddress("channel", &i_chan);
    t_summary->SetBranchAddress("sample_kind", &sample_kind);
    t_summary->SetBranchAddress("removed_components", &removed_components);
    t_summary->SetBranchAddress("remaining_variance_fraction", &fraction);
    for (Long64_t i_entry = 0; i_entry < t_summary->GetEntries(); ++i_entry) {
        if (t_summary->GetEntry(i_entry) <= 0)
            return;
        mat_fractions[i_chan][sample_kind][removed_components] = fraction;
    }
    t_summary->ResetBranchAddresses();
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie())
        return;
    gStyle->SetPaintTextFormat(".2g");
    for (int i_entry = 0; i_entry < 8; ++i_entry) {
        const TString channel_name = Form("channel%d", i_entry);
        auto* dir_chan = file_in.GetDirectory("data/" + channel_name);
        if (!dir_chan)
            return;
        const auto* mat_u = dir_chan->Get<TMatrixD>("training_components");
        const auto* vec_eigenvalues = dir_chan->Get<TVectorD>("training_eigenvalues");
        const auto* mat_variance = dir_chan->Get<TMatrixD>("time_variance_validation_vs_K");
        const auto* mat_mean = dir_chan->Get<TMatrixD>("mean_residual_validation_vs_K");
        const auto* p_training = dir_chan->Get<TParameter<Long64_t>>("training_count");
        const auto* p_validation = dir_chan->Get<TParameter<Long64_t>>("validation_count");
        if (!mat_u || !vec_eigenvalues || !mat_variance || !mat_mean || !p_training || !p_validation)
            return;
        double vec_training_fraction[27]{};
        const double total = vec_eigenvalues->Sum();
        for (int i_t = 0; i_t < 27; ++i_t)
            vec_training_fraction[i_t] = total > 0. ? std::max(0., (*vec_eigenvalues)[i_t]) / total : 0.;
        std::array<TMatrixD, 4> arr_snapshots;
        for (int i_pc = 0; i_pc < 4; ++i_pc) {
            const auto* V = dir_chan->Get<TMatrixD>(i_pc == 0 ? "Vwave_validation_before" : Form("Vwave_validation_after_K%d", i_pc));
            if (!V)
                return;
            arr_snapshots[i_pc].ResizeTo(*V);
            arr_snapshots[i_pc] = *V;
        }
        draw_strip_pca(file_out, i_entry, channel_name, GarfieldStrip::kLabels[i_entry], p_training->GetVal(), p_validation->GetVal(),
                     *mat_u, vec_training_fraction, mat_fractions[i_entry], *mat_variance, arr_snapshots, *mat_mean);
    }
    file_out.cd();
    TNamed("pca_file", pca_file).Write();
}
