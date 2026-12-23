#include "../../../../../../../pubilc/RootPlotUtils.h"
#include "../../../data/strip/garfield_strip_channels_AIinit.h"

#include <TGraph.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TSystem.h>

#include <iostream>
#include <set>

namespace {
TObject* draw_waveform(const TVectorD& vec_waveform, const char* title, int color, const char* option) {
    double vec_time[28]{};
    for (int i_t = 0; i_t < 28; ++i_t)
        vec_time[i_t] = 25. * i_t;
    TGraph graph(28, vec_time, vec_waveform.GetMatrixArray());
    graph.SetTitle(title);
    graph.SetLineColor(color);
    graph.SetLineWidth(2);
    return graph.DrawClone(option);
}
}

// 读取逐条验证结果及同批标定。图只读取已保存的观测、预测、残差和统计量。
void garfield_strip_residual_plot_AIinit(const char* residual_file, const char* output_file) {
    TFile file_in(residual_file, "READ");
    const auto* named_cal_path = file_in.Get<TNamed>("data/calibration_file");
    if (file_in.IsZombie() || !named_cal_path)
        return;
    TFile file_cal(named_cal_path->GetTitle(), "READ");
    if (file_cal.IsZombie())
        return;
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie())
        return;
    const char* k_methods[] = {"ne", "mean"};
    TDirectory* dir_methods[]{file_out.mkdir("ne"), file_out.mkdir("mean")};
    gStyle->SetPaintTextFormat(".2g");
    double vec_time[28]{};
    for (int i_t = 0; i_t < 28; ++i_t)
        vec_time[i_t] = 25. * i_t;

    // ===== 1. 同一模式的各条和两种预测共用统计图范围 =====
    for (int i_mode = 0; i_mode < 3; ++i_mode) {
        const char* mode_name = GarfieldStrip::kModes[i_mode];
        const int n_strips = GarfieldStrip::kSizes[i_mode];
        TDirectory* dir_strips[2][3]{};
        double residual_extent = 1.e-15, max_rms = 1.e-15, covariance_extent = 1.e-30;
        double waveform_low = 0., waveform_high = 0.;
        Long64_t max_count = 1;
        for (int i_method = 0; i_method < 2; ++i_method) {
            for (int i_strip = 0; i_strip < n_strips; ++i_strip) {
                const int i_chan = GarfieldStrip::kChannels[i_mode][i_strip];
                auto* dir_strip = file_in.GetDirectory(Form("data/%s/strips/channel%d", k_methods[i_method], i_chan));
                if (!dir_strip)
                    return;
                dir_strips[i_method][i_strip] = dir_strip;
                for (const char* name : {"mean_observed", "mean_predicted"}) {
                    const auto* vec_mean = dir_strip->Get<TVectorD>(name);
                    waveform_low = std::min(waveform_low, vec_mean->Min());
                    waveform_high = std::max(waveform_high, vec_mean->Max());
                }
                const auto* vec_mean = dir_strip->Get<TVectorD>("mean_residual");
                const auto* mat_vwave = dir_strip->Get<TMatrixD>("Vwave_validation");
                covariance_extent = std::max({covariance_extent, std::abs(mat_vwave->Min()), std::abs(mat_vwave->Max())});
                for (int i_t = 0; i_t < 28; ++i_t) {
                    const double sd_wave = std::sqrt(std::max(0., (*mat_vwave)(i_t, i_t)));
                    waveform_low = std::min(waveform_low, (*vec_mean)[i_t] - sd_wave);
                    waveform_high = std::max(waveform_high, (*vec_mean)[i_t] + sd_wave);
                }
                auto* t_events = dir_strip->Get<TTree>("events");
                max_count = std::max(max_count, t_events->GetEntries());
                double vec_residual[28]{}, rms_event = 0.;
                t_events->SetBranchAddress("residual", vec_residual);
                t_events->SetBranchAddress("eventRMS", &rms_event);
                for (Long64_t i_entry = 0; i_entry < t_events->GetEntries(); ++i_entry) {
                    if (t_events->GetEntry(i_entry) <= 0)
                        return;
                    for (double value : vec_residual)
                        residual_extent = std::max(residual_extent, std::abs(value));
                    max_rms = std::max(max_rms, rms_event);
                }
                t_events->ResetBranchAddresses();
            }
        }

        // ===== 2. 画波形与 SD、残差分布和时间矩阵 =====
        for (int i_method = 0; i_method < 2; ++i_method) {
            TCanvas c_waveform(Form("waveform_%s", mode_name), mode_name, 600 * n_strips, 600);
            TCanvas c_sd_percent(Form("residualSDPercent_%s", mode_name), mode_name, 600 * n_strips, 600);
            TCanvas c_residual(Form("waveformResidual_%s", mode_name), mode_name, 600 * n_strips, 1000);
            TCanvas c_covariance(Form("covariance_%s", mode_name), mode_name, 600 * n_strips, 1000);
            c_waveform.Divide(n_strips, 1);
            c_sd_percent.Divide(n_strips, 1);
            c_residual.Divide(n_strips, 2);
            c_covariance.Divide(n_strips, 2);
            for (int i_strip = 0; i_strip < n_strips; ++i_strip) {
                const char* label = GarfieldStrip::kLabels[GarfieldStrip::kChannels[i_mode][i_strip]];
                auto* dir_strip = dir_strips[i_method][i_strip];
                const auto* vec_observed = dir_strip->Get<TVectorD>("mean_observed");
                const auto* vec_prediction = dir_strip->Get<TVectorD>("mean_predicted");
                const auto* vec_mean = dir_strip->Get<TVectorD>("mean_residual");
                const auto* mat_vwave = dir_strip->Get<TMatrixD>("Vwave_validation");
                const auto* mat_rwave = dir_strip->Get<TMatrixD>("Rwave_validation");
                double vec_sd[28]{};
                TGraph g_relative_sd;
                for (int i_t = 0; i_t < 28; ++i_t) {
                    vec_sd[i_t] = std::sqrt(std::max(0., (*mat_vwave)(i_t, i_t)));
                    if ((*vec_observed)[i_t] != 0.)
                        g_relative_sd.SetPoint(g_relative_sd.GetN(), vec_time[i_t], 100. * vec_sd[i_t] / std::abs((*vec_observed)[i_t]));
                }
                c_waveform.cd(i_strip + 1);
                gPad->DrawFrame(0., 1.1 * waveform_low, 675., 1.1 * waveform_high + 1.e-15,
                                Form("%s;Time [ns];Waveform [sim. amplitude]", label));
                TGraphErrors g_band(28, vec_time, vec_mean->GetMatrixArray(), nullptr, vec_sd);
                g_band.SetFillColor(kBlue - 9);
                TLegend legend(.50, .68, .89, .89);
                legend.AddEntry(g_band.DrawClone("3 SAME"), "Residual #pm 1 SD", "f");
                legend.AddEntry(draw_waveform(*vec_observed, label, kBlack, "L SAME"), "Observed", "l");
                legend.AddEntry(draw_waveform(*vec_prediction, label, kBlue + 1, "L SAME"), "Predicted", "l");
                legend.AddEntry(draw_waveform(*vec_mean, label, kRed + 1, "L SAME"), "Residual", "l");
                legend.DrawClone();
                c_sd_percent.cd(i_strip + 1);
                g_relative_sd.SetTitle(Form("%s;Time [ns];Residual SD / |mean observed| [%%]", label));
                g_relative_sd.SetMarkerStyle(20);
                g_relative_sd.DrawClone("ALP");

                TH2D h2_density("waveResidualDensity", Form("%s;Time [ns];Observed minus predicted", label),
                             28, -12.5, 687.5, 101, -1.05 * residual_extent, 1.05 * residual_extent);
                TH1D h_rms("waveResidualRMS", Form("%s;Waveform residual RMS (25–675 ns);Events", label),
                         81, 0., 1.05 * max_rms);
                h2_density.SetDirectory(nullptr);
                h_rms.SetDirectory(nullptr);
                auto* t_events = dir_strip->Get<TTree>("events");
                double vec_residual[28]{}, rms_event = 0.;
                t_events->SetBranchAddress("residual", vec_residual);
                t_events->SetBranchAddress("eventRMS", &rms_event);
                for (Long64_t i_entry = 0; i_entry < t_events->GetEntries(); ++i_entry) {
                    if (t_events->GetEntry(i_entry) <= 0)
                        return;
                    for (int i_t = 0; i_t < 28; ++i_t)
                        h2_density.Fill(vec_time[i_t], vec_residual[i_t]);
                    h_rms.Fill(rms_event);
                }
                t_events->ResetBranchAddresses();
                c_residual.cd(i_strip + 1)->SetLogz();
                h2_density.SetMinimum(.5);
                h2_density.SetMaximum(max_count);
                h2_density.DrawCopy("COLZ");
                c_residual.cd(n_strips + i_strip + 1);
                h_rms.DrawCopy("HIST");

                const TMatrixD* mat_list[]{mat_vwave, mat_rwave};
                const char* k_matrix_labels[]{"Covariance", "Correlation"};
                for (int i_panel = 0; i_panel < 2; ++i_panel) {
                    c_covariance.cd(i_panel * n_strips + i_strip + 1)->SetRightMargin(.16);
                    auto h2_matrix = SimAnalysis::MatrixHistogram(*mat_list[i_panel], k_matrix_labels[i_panel],
                                          Form("%s | %s;Time [ns];Time [ns]", label, k_matrix_labels[i_panel]));
                    h2_matrix.GetXaxis()->SetLimits(-12.5, 687.5);
                    h2_matrix.GetYaxis()->SetLimits(-12.5, 687.5);
                    h2_matrix.SetMarkerSize(.35);
                    const double extent = i_panel == 0 ? 1.05 * covariance_extent : 1.;
                    h2_matrix.SetMinimum(-extent);
                    h2_matrix.SetMaximum(extent);
                    h2_matrix.DrawCopy("COLZ TEXT");
                }
            }
            dir_methods[i_method]->cd();
            c_waveform.Write();
            c_sd_percent.Write();
            c_residual.Write();
            c_covariance.Write();
        }
    }

    // ===== 3. 叠加八条峰值归一的训练和验证均值，对比两种响应定义 =====
    auto* dir_comparison = file_out.mkdir("comparison");
    dir_comparison->cd();
    for (int i_sample = 0; i_sample < 2; ++i_sample) {
        TCanvas c_overlay(i_sample == 0 ? "normalizedTrainingMeanStripWaveforms" : "normalizedMeanStripWaveforms",
                        "Strip mean waveforms normalized to their absolute peaks", 1440, 780);
        TLegend legend(.61, .55, .90, .89);
        for (int i_chan = 0; i_chan < 8; ++i_chan) {
            const auto* vec_mean = i_sample == 0
                ? file_cal.Get<TVectorD>(Form("data/channel%d/training_mean_waveform", i_chan))
                : file_in.Get<TVectorD>(Form("data/ne/strips/channel%d/mean_observed", i_chan));
            TVectorD vec_peak_norm(*vec_mean);
            const double peak = std::max(std::abs(vec_mean->Min()), std::abs(vec_mean->Max()));
            if (peak > 0.)
                vec_peak_norm *= 1. / peak;
            if (i_chan == 0)
                c_overlay.DrawFrame(0., -1.1, 675., 1.1, "Strip mean waveforms;Time [ns];Peak-normalized amplitude");
            legend.AddEntry(draw_waveform(vec_peak_norm, GarfieldStrip::kLabels[i_chan], kBlue + i_chan, "L SAME"),
                            GarfieldStrip::kLabels[i_chan], "l");
        }
        legend.DrawClone();
        c_overlay.Write();
    }
    TCanvas c_response("unitNeResponseDefinitions", "Unit-electron response definitions", 1800, 1050);
    c_response.Divide(4, 2);
    for (int i_chan = 0; i_chan < 8; ++i_chan) {
        c_response.cd(i_chan + 1);
        const auto* vec_ratio = file_cal.Get<TVectorD>(Form("data/channel%d/unit_ne_response", i_chan));
        const auto* vec_mean_ratios = file_cal.Get<TVectorD>(Form("data/channel%d/mean_of_unit_ne_waveforms", i_chan));
        gPad->DrawFrame(0., 1.1 * std::min({0., vec_ratio->Min(), vec_mean_ratios->Min()}), 675.,
                        1.1 * std::max(vec_ratio->Max(), vec_mean_ratios->Max()) + 1.e-15,
                        Form("%s;Time [ns];Amplitude per electron", GarfieldStrip::kLabels[i_chan]));
        TLegend legend(.49, .73, .92, .89);
        legend.AddEntry(draw_waveform(*vec_ratio, "", kBlue + 1, "L SAME"), "Sum(signal) / sum(ne)", "l");
        legend.AddEntry(draw_waveform(*vec_mean_ratios, "", kRed + 1, "L SAME"), "Mean(signal / ne)", "l");
        legend.DrawClone();
    }
    c_response.Write();

    // ===== 4. 前 10 个验证事例的观测、预测和残差 =====
    std::set<int> set_event_ids;
    for (int i_chan = 0; i_chan < 8; ++i_chan) {
        auto* t_events = file_in.Get<TTree>(Form("data/ne/strips/channel%d/events", i_chan));
        int event = 0;
        t_events->SetBranchAddress("event", &event);
        for (Long64_t i_entry = 0; i_entry < std::min<Long64_t>(10, t_events->GetEntries()); ++i_entry) {
            t_events->GetEntry(i_entry);
            set_event_ids.insert(event);
        }
        t_events->ResetBranchAddresses();
    }
    int n_examples = 0;
    for (const int id : set_event_ids) {
        if (n_examples++ == 10)
            break;
        for (int i_mode = 0; i_mode < 3; ++i_mode) {
            const int n_strips = GarfieldStrip::kSizes[i_mode];
            const char* name = GarfieldStrip::kModes[i_mode];
            TCanvas c_example(Form("event_%03d_%s", id, name), name, 600 * n_strips, 950);
            c_example.Divide(n_strips, 2);
            for (int i_strip = 0; i_strip < n_strips; ++i_strip) {
                const int i_chan = GarfieldStrip::kChannels[i_mode][i_strip];
                const char* label = GarfieldStrip::kLabels[i_chan];
                auto* t_events = file_in.Get<TTree>(Form("data/ne/strips/channel%d/events", i_chan));
                int event = 0, ne = 0;
                TVectorD vec_observed(28), vec_prediction(28), vec_residual(28);
                t_events->SetBranchAddress("event", &event);
                t_events->SetBranchAddress("ne", &ne);
                t_events->SetBranchAddress("observed", vec_observed.GetMatrixArray());
                t_events->SetBranchAddress("prediction", vec_prediction.GetMatrixArray());
                t_events->SetBranchAddress("residual", vec_residual.GetMatrixArray());
                for (Long64_t i_entry = 0; i_entry < std::min<Long64_t>(10, t_events->GetEntries()); ++i_entry) {
                    t_events->GetEntry(i_entry);
                    if (event != id)
                        continue;
                    c_example.cd(i_strip + 1);
                    gPad->DrawFrame(0., 1.1 * std::min({0., vec_observed.Min(), vec_prediction.Min()}), 675.,
                                    1.1 * std::max(vec_observed.Max(), vec_prediction.Max()) + 1.e-15,
                                    Form("%s, ne=%d;Time [ns];Amplitude", label, ne));
                    TLegend legend(.57, .72, .92, .89);
                    legend.AddEntry(draw_waveform(vec_observed, "", kBlack, "L SAME"), "Observed", "l");
                    legend.AddEntry(draw_waveform(vec_prediction, "", kBlue + 1, "L SAME"), "Predicted", "l");
                    legend.DrawClone();
                    c_example.cd(n_strips + i_strip + 1);
                    draw_waveform(vec_residual, Form("%s;Time [ns];Residual", label), kRed + 1, "AL");
                    break;
                }
                t_events->ResetBranchAddresses();
            }
            c_example.Write();
        }
    }
    file_out.cd();
    TNamed("residual_file", residual_file).Write();
    TNamed("calibration_file", named_cal_path->GetTitle()).Write();
}
