#include "../../../../../../../pubilc/MatrixUtils.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <iostream>

// 读取 X_center 的 ne_total.root。波形与协方差使用 0–675 ns 的 28 点。
void garfield_total_waveform_plot_AIinit(const char* residual_file, const char* output_file,
                                       const char* prediction_label = "Prediction from ne") {
    // ===== 1. 读取验证均值和残差协方差 =====
    TFile file_in(residual_file, "READ");
    const auto* vec_mean_observed = file_in.Get<TVectorD>("data/X_center/mean_observed");
    const auto* vec_mean_predicted = file_in.Get<TVectorD>("data/X_center/mean_predicted");
    const auto* vec_mean_residual = file_in.Get<TVectorD>("data/X_center/mean_residual");
    const auto* mat_vwave = file_in.Get<TMatrixD>("data/X_center/Vwave_validation");
    auto* t_events = file_in.Get<TTree>("data/X_center/events");
    if (!vec_mean_observed || !vec_mean_predicted || !vec_mean_residual || !mat_vwave || !t_events || t_events->GetEntries() == 0) {
        std::cerr << "无法读取验证波形统计：" << residual_file << '\n';
        return;
    }

    // ===== 2. 整理逐采样点统计和逐事例残差分布 =====
    constexpr int kSamples = 28;
    double vec_time[kSamples]{}, vec_residual_sd[kSamples]{};
    TGraph g_relative_sd;
    g_relative_sd.SetName("residual_sd_percent");
    g_relative_sd.SetTitle("Relative residual SD;Time [ns];Residual SD / |mean observed| [%]");
    g_relative_sd.SetMarkerStyle(20);
    const TMatrixD mat_rwave = SimAnalysis::Correlation(*mat_vwave);
    TH2D h2_covariance("waveform_covariance", "Residual covariance;Time [ns];Time [ns];Sim. amplitude^{2}",
                    kSamples, -12.5, 687.5, kSamples, -12.5, 687.5);
    TH2D h2_correlation("waveform_correlation", "Residual correlation;Time [ns];Time [ns]",
                     kSamples, -12.5, 687.5, kSamples, -12.5, 687.5);
    h2_covariance.SetDirectory(nullptr);
    h2_covariance.SetStats(false);
    h2_correlation.SetDirectory(nullptr);
    h2_correlation.SetStats(false);
    h2_correlation.SetMinimum(-1.);
    h2_correlation.SetMaximum(1.);
    double min_amplitude = 0., max_amplitude = 0.;
    for (int i_t = 0; i_t < kSamples; ++i_t) {
        vec_time[i_t] = 25. * i_t;
        vec_residual_sd[i_t] = std::sqrt((*mat_vwave)(i_t, i_t));
        const double observed_amplitude = std::abs((*vec_mean_observed)[i_t]);
        if (observed_amplitude > 0.)
            g_relative_sd.AddPoint(vec_time[i_t], 100. * vec_residual_sd[i_t] / observed_amplitude);
        min_amplitude = std::min({min_amplitude, (*vec_mean_observed)[i_t], (*vec_mean_predicted)[i_t],
                                 (*vec_mean_residual)[i_t] - vec_residual_sd[i_t]});
        max_amplitude = std::max({max_amplitude, (*vec_mean_observed)[i_t], (*vec_mean_predicted)[i_t],
                                 (*vec_mean_residual)[i_t] + vec_residual_sd[i_t]});
        for (int i_other = 0; i_other < kSamples; ++i_other) {
            h2_covariance.SetBinContent(i_t + 1, i_other + 1, (*mat_vwave)(i_t, i_other));
            h2_correlation.SetBinContent(i_t + 1, i_other + 1, mat_rwave(i_t, i_other));
        }
    }

    double vec_residual[kSamples]{}, event_rms = 0.;
    double residual_extent = 1.e-15, rms_max = 1.e-15;
    t_events->SetBranchStatus("*", 0);
    t_events->SetBranchStatus("waveform_residual", 1);
    t_events->SetBranchStatus("waveform_residual_rms", 1);
    t_events->SetBranchAddress("waveform_residual", vec_residual);
    t_events->SetBranchAddress("waveform_residual_rms", &event_rms);
    for (Long64_t i_evt = 0; i_evt < t_events->GetEntries(); ++i_evt) {
        t_events->GetEntry(i_evt);
        rms_max = std::max(rms_max, event_rms);
        for (double amplitude : vec_residual)
            residual_extent = std::max(residual_extent, std::abs(amplitude));
    }
    TH2D h2_density("waveform_residual_density", "Waveform residual density;Time [ns];Residual [sim. amplitude]",
                 kSamples, -12.5, 687.5, 101, -1.05 * residual_extent, 1.05 * residual_extent);
    TH1D h_rms("waveform_residual_rms", "Residual RMS, 25-675 ns;RMS [sim. amplitude];Events",
             81, 0., 1.05 * rms_max);
    h2_density.SetDirectory(nullptr);
    h_rms.SetDirectory(nullptr);
    h2_density.SetStats(false);
    h_rms.SetStats(false);
    for (Long64_t i_evt = 0; i_evt < t_events->GetEntries(); ++i_evt) {
        t_events->GetEntry(i_evt);
        for (int i_t = 0; i_t < kSamples; ++i_t)
            h2_density.Fill(vec_time[i_t], vec_residual[i_t]);
        h_rms.Fill(event_rms);
    }

    // ===== 3. 画波形、残差分布和矩阵 =====
    TCanvas c_waveform("waveform", "X_{center} validation waveform", 1560, 950);
    c_waveform.Divide(3, 2);
    c_waveform.cd(1);
    TGraphErrors g_band(kSamples, vec_time, vec_mean_residual->GetMatrixArray(), nullptr, vec_residual_sd);
    g_band.SetName("residual_sd_band");
    g_band.SetTitle("Mean validation waveforms;Time [ns];Sim. amplitude");
    g_band.SetFillColor(kAzure - 9);
    const double padding = 0.10 * (max_amplitude - min_amplitude);
    g_band.SetMinimum(min_amplitude - padding);
    g_band.SetMaximum(max_amplitude + padding);
    TLegend legend(.58, .70, .88, .88);
    legend.SetBorderSize(0);
    legend.AddEntry(g_band.DrawClone("A3"), "Residual #pm event SD", "f");

    const TVectorD* vec_waveforms[]{vec_mean_observed, vec_mean_predicted, vec_mean_residual};
    const char* kNames[]{"mean_observed", "mean_predicted", "mean_residual"};
    const char* kLabels[]{"Observed", prediction_label, "Residual"};
    const int kColors[]{kBlack, kRed + 1, kBlue + 1};
    for (int i_curve = 0; i_curve < 3; ++i_curve) {
        TGraph g_graph(kSamples, vec_time, vec_waveforms[i_curve]->GetMatrixArray());
        g_graph.SetName(kNames[i_curve]);
        g_graph.SetLineColor(kColors[i_curve]);
        g_graph.SetLineWidth(2);
        if (i_curve == 1)
            g_graph.SetLineStyle(2);
        legend.AddEntry(g_graph.DrawClone("L SAME"), kLabels[i_curve], "l");
    }
    legend.DrawClone();
    c_waveform.cd(2);
    g_relative_sd.DrawClone("ALP");
    auto* p_density_pad = c_waveform.cd(3);
    p_density_pad->SetRightMargin(.17);
    p_density_pad->SetLogz();
    h2_density.DrawCopy("COLZ");
    c_waveform.cd(4);
    h_rms.DrawCopy("HIST");
    c_waveform.cd(5)->SetRightMargin(.17);
    h2_covariance.DrawCopy("COLZ");
    c_waveform.cd(6)->SetRightMargin(.17);
    h2_correlation.DrawCopy("COLZ");
    c_waveform.Update();

    // ===== 4. 保存总画布 =====
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie() || c_waveform.Write() <= 0) {
        std::cerr << "无法保存总波形画布：" << output_file << '\n';
        return;
    }
    TNamed("residual_file", residual_file).Write();
}
