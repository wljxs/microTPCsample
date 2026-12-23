#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TMatrixD.h>
#include <TNamed.h>

#include <algorithm>
#include <cmath>
#include <iostream>

// 比较同一批事例的真值预测残差和 GLS 回代残差。两份协方差均为 28×28。
void garfield_total_gls_covariance_plot_AIinit(const char* residual_file, const char* reconstruction_file,
                                             const char* output_file) {
    TFile file_residual(residual_file, "READ"), file_gls(reconstruction_file, "READ");
    const auto* mat_vbefore = file_residual.Get<TMatrixD>("data/X_center/Vwave_validation");
    const auto* mat_vafter = file_gls.Get<TMatrixD>("data/X_center/Vwave_after_fit");
    if (!mat_vbefore || !mat_vafter) {
        std::cerr << "无法读取真值预测或 GLS 残差协方差。\n";
        return;
    }

    constexpr int kSamples = 28;
    const TMatrixD mat_difference = *mat_vafter - *mat_vbefore;
    const TMatrixD* mat_matrices[]{mat_vbefore, mat_vafter, &mat_difference};
    const char* kNames[]{"truth_residual_covariance", "gls_residual_covariance", "covariance_difference"};
    const char* kTitles[]{"Truth-prediction residual", "GLS fitted residual", "GLS minus truth-prediction"};
    double common_extent = 1.e-30, delta_extent = 1.e-30;
    for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
        for (int i_other = 0; i_other < kSamples; ++i_other) {
            common_extent = std::max({common_extent, std::abs((*mat_vbefore)(i_sample,i_other)), std::abs((*mat_vafter)(i_sample,i_other))});
            delta_extent = std::max(delta_extent, std::abs(mat_difference(i_sample,i_other)));
        }
    }

    TCanvas c_covariance("covariance_comparison", "X_{center} GLS covariance comparison", 1240, 900);
    c_covariance.Divide(2, 2);
    for (int i_panel = 0; i_panel < 3; ++i_panel) {
        c_covariance.cd(i_panel + 1)->SetRightMargin(.17);
        TH2D h2_map(kNames[i_panel], TString::Format("%s covariance;Time [ns];Time [ns];Sim. amplitude^{2}", kTitles[i_panel]),
                 kSamples, -12.5, 687.5, kSamples, -12.5, 687.5);
        h2_map.SetDirectory(nullptr);
        h2_map.SetStats(false);
        const double extent = i_panel == 2 ? delta_extent : common_extent;
        h2_map.SetMinimum(-extent);
        h2_map.SetMaximum(extent);
        for (int i_sample = 0; i_sample < kSamples; ++i_sample)
            for (int i_other = 0; i_other < kSamples; ++i_other)
                h2_map.SetBinContent(i_sample + 1, i_other + 1, (*mat_matrices[i_panel])(i_sample,i_other));
        h2_map.DrawCopy("COLZ");
    }

    c_covariance.cd(4);
    TLegend legend(.53, .70, .89, .88);
    legend.SetBorderSize(0);
    double sd_max = 1.e-15;
    for (int i_t = 0; i_t < kSamples; ++i_t)
        sd_max = std::max(sd_max, std::sqrt(std::max((*mat_vbefore)(i_t,i_t), (*mat_vafter)(i_t,i_t))));
    const char* kSdNames[]{"truth_residual_sd", "gls_residual_sd"};
    for (int i_scope = 0; i_scope < 2; ++i_scope) {
        TGraph g_sd(kSamples);
        g_sd.SetName(kSdNames[i_scope]);
        g_sd.SetTitle("Residual event SD;Time [ns];Sim. amplitude");
        g_sd.SetLineWidth(2);
        g_sd.SetLineColor(i_scope == 0 ? kBlack : kBlue + 1);
        g_sd.SetMinimum(0.);
        g_sd.SetMaximum(1.1 * sd_max);
        for (int i_t = 0; i_t < kSamples; ++i_t)
            g_sd.SetPoint(i_t, 25. * i_t, std::sqrt((*mat_matrices[i_scope])(i_t,i_t)));
        legend.AddEntry(g_sd.DrawClone(i_scope == 0 ? "AL" : "L SAME"), kTitles[i_scope], "l");
    }
    legend.DrawClone();
    c_covariance.Update();
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie() || c_covariance.Write() <= 0) {
        std::cerr << "无法保存 GLS 协方差对照画布：" << output_file << '\n';
        return;
    }
    TNamed("residual_file", residual_file).Write();
    TNamed("reconstruction_file", reconstruction_file).Write();
}
