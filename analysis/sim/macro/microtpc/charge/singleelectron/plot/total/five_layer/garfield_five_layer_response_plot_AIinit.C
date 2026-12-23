#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TString.h>
#include <TVectorD.h>

#include <algorithm>
#include <iostream>

// 读取已保存的五层训练均值和单位电子响应。矩阵为时间×层，列顺序为 tier0–4。
void garfield_five_layer_response_plot_AIinit(const char* response_file, const char* output_file) {
    TFile file_in(response_file, "READ");
    const auto* mat_mean = file_in.Get<TMatrixD>("data/X_center/training_mean_waveform");
    const auto* mat_a = file_in.Get<TMatrixD>("data/X_center/A");
    const auto* vec_times = file_in.Get<TVectorD>("data/sample_time_ns");
    if (!mat_mean || !mat_a || !vec_times) {
        std::cerr << "无法读取五层训练波形：" << response_file << '\n';
        return;
    }

    TCanvas c_response("five_layer_response", "X_center five-layer total waveform", 1320, 530);
    c_response.Divide(2, 1);
    const TMatrixD* mat_waves[]{mat_mean, mat_a};
    const char* kKeys[]{"training_mean", "unit_ne_response"};
    const char* kTitles[]{"Training mean total waveform;Time [ns];Sim. amplitude",
                         "Response per electron;Time [ns];Sim. amplitude / electron"};
    const int kColors[]{kBlue + 1, kOrange + 7, kGreen + 2, kMagenta + 1, kCyan + 2};
    for (int i_panel = 0; i_panel < 2; ++i_panel) {
        c_response.cd(i_panel + 1);
        TLegend legend(.65, .66, .89, .89);
        legend.SetBorderSize(0);
        const double low = std::min(0., mat_waves[i_panel]->Min());
        const double high = std::max(0., mat_waves[i_panel]->Max());
        const double padding = high > low ? .10 * (high - low) : 1.;
        for (int i_layer = 0; i_layer < 5; ++i_layer) {
            const TVectorD vec_waveform(TMatrixDColumn_const(*mat_waves[i_panel], i_layer));
            TGraph g_waveform(vec_times->GetNrows(), vec_times->GetMatrixArray(), vec_waveform.GetMatrixArray());
            g_waveform.SetName(TString::Format("%s_tier%d", kKeys[i_panel], i_layer));
            g_waveform.SetTitle(kTitles[i_panel]);
            g_waveform.SetLineColor(kColors[i_layer]);
            g_waveform.SetLineWidth(2);
            g_waveform.SetMinimum(low - padding);
            g_waveform.SetMaximum(high + 2. * padding);
            legend.AddEntry(g_waveform.DrawClone(i_layer == 0 ? "AL" : "L SAME"), TString::Format("tier%d", i_layer), "l");
        }
        legend.DrawClone();
    }
    c_response.Update();
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie() || c_response.Write() <= 0) {
        std::cerr << "无法保存五层响应画布：" << output_file << '\n';
        return;
    }
    TNamed("response_file", response_file).Write();
}
