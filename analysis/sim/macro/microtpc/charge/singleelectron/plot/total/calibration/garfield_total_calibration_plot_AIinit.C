#include "../../../../../../../pubilc/MatrixUtils.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TVectorD.h>

#include <cmath>
#include <iostream>

// 读取 X_center 的 calibration.root，展示单位电子响应及训练残差统计。
void garfield_total_calibration_plot_AIinit(const char* calibration_file, const char* output_file) {
    TFile file_in(calibration_file, "READ");
    const auto* vec_response = file_in.Get<TVectorD>("data/X_center/unit_ne_response");
    const auto* vec_mean_residual = file_in.Get<TVectorD>("data/X_center/training_mean_residual");
    const auto* mat_vwave = file_in.Get<TMatrixD>("data/X_center/Vwave_training");
    if (!vec_response || !vec_mean_residual || !mat_vwave) {
        std::cerr << "无法读取总波形标定：" << calibration_file << '\n';
        return;
    }
    constexpr int kSamples = 28;
    double time_ns[kSamples]{}, sample_sd[kSamples]{};
    for (int i_t = 0; i_t < kSamples; ++i_t) {
        time_ns[i_t] = 25. * i_t;
        sample_sd[i_t] = std::sqrt((*mat_vwave)(i_t, i_t));
    }

    TCanvas c_calibration("calibration", "X_{center} training calibration", 1240, 900);
    c_calibration.Divide(2, 2);
    c_calibration.cd(1);
    TGraph g_waveform(kSamples, time_ns, vec_response->GetMatrixArray());
    g_waveform.SetName("unit_ne_response");
    g_waveform.SetTitle("Training response per electron;Time [ns];Sim. amplitude / electron");
    g_waveform.SetLineWidth(2);
    g_waveform.DrawClone("AL");

    c_calibration.cd(2);
    TGraphErrors g_bias(kSamples, time_ns, vec_mean_residual->GetMatrixArray(), nullptr, sample_sd);
    g_bias.SetName("training_mean_residual");
    g_bias.SetTitle("Training mean residual #pm event SD;Time [ns];Sim. amplitude");
    g_bias.SetFillColor(kAzure - 9);
    g_bias.SetLineColor(kBlue + 1);
    g_bias.DrawClone("A3L");

    const TMatrixD mat_rwave = SimAnalysis::Correlation(*mat_vwave);
    const TMatrixD* mat_plot[]{mat_vwave, &mat_rwave};
    const char* kNames[]{"training_covariance", "training_correlation"};
    const char* kTitles[]{"Training residual covariance;Time [ns];Time [ns];Sim. amplitude^{2}",
                         "Training residual correlation;Time [ns];Time [ns]"};
    for (int i_panel = 0; i_panel < 2; ++i_panel) {
        c_calibration.cd(i_panel + 3)->SetRightMargin(.17);
        TH2D h2_map(kNames[i_panel], kTitles[i_panel], kSamples, -12.5, 687.5, kSamples, -12.5, 687.5);
        h2_map.SetDirectory(nullptr);
        h2_map.SetStats(false);
        for (int i_t = 0; i_t < kSamples; ++i_t)
            for (int i_other = 0; i_other < kSamples; ++i_other)
                h2_map.SetBinContent(i_t + 1, i_other + 1, (*mat_plot[i_panel])(i_t, i_other));
        if (i_panel == 1) {
            h2_map.SetMinimum(-1.);
            h2_map.SetMaximum(1.);
        }
        h2_map.DrawCopy("COLZ");
    }
    c_calibration.Update();
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie() || c_calibration.Write() <= 0) {
        std::cerr << "无法保存标定画布：" << output_file << '\n';
        return;
    }
    TNamed("calibration_file", calibration_file).Write();
}
