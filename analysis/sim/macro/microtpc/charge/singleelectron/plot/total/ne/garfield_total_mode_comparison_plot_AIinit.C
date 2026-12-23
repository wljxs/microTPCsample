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

// 读取三个模式的总波形对照数值。每幅图叠加同一单位下的三条曲线。
void garfield_total_mode_comparison_plot_AIinit(const char* comparison_file, const char* output_file) {
    TFile file_in(comparison_file, "READ");
    constexpr int kPanels = 4;
    const char* kKeys[]{"mean_total_waveform", "mean_difference", "total_waveform_sd", "sd_difference"};
    const TMatrixD* mat_waves[kPanels]{};
    for (int i_panel = 0; i_panel < kPanels; ++i_panel) {
        mat_waves[i_panel] = file_in.Get<TMatrixD>(TString::Format("data/%s", kKeys[i_panel]));
        if (!mat_waves[i_panel]) {
            std::cerr << "无法读取模式对照波形：" << kKeys[i_panel] << '\n';
            return;
        }
    }

    const char* kTitles[]{"Mean total waveform;Time [ns];Sim. amplitude",
                         "Mean waveform differences;Time [ns];Sim. amplitude",
                         "Total waveform sample SD;Time [ns];Sim. amplitude",
                         "Sample SD differences;Time [ns];Sim. amplitude"};
    const char* kModes[]{"X center", "X between", "Y center"};
    const char* kDifferences[]{"X center - X between", "X center - Y center", "X between - Y center"};
    const int kColors[]{kBlue + 1, kOrange + 7, kGreen + 2};
    double time_ns[28]{};
    for (int i_t = 0; i_t < 28; ++i_t)
        time_ns[i_t] = 25. * i_t;
    TCanvas c_comparison("total_mode_comparison", "Three readout modes", 1280, 900);
    c_comparison.Divide(2, 2);
    for (int i_panel = 0; i_panel < kPanels; ++i_panel) {
        c_comparison.cd(i_panel + 1);
        TLegend legend(.54, .72, .89, .89);
        legend.SetBorderSize(0);
        const double low = std::min(0., mat_waves[i_panel]->Min());
        const double high = std::max(0., mat_waves[i_panel]->Max());
        const double margin = high > low ? .10 * (high - low) : 1.;
        for (int i_curve = 0; i_curve < 3; ++i_curve) {
            const TVectorD vec_values(TMatrixDRow_const(*mat_waves[i_panel], i_curve));
            TGraph g_curve(28, time_ns, vec_values.GetMatrixArray());
            g_curve.SetName(TString::Format("%s_%d", kKeys[i_panel], i_curve));
            g_curve.SetTitle(kTitles[i_panel]);
            g_curve.SetLineColor(kColors[i_curve]);
            g_curve.SetLineStyle(i_curve + 1);
            g_curve.SetLineWidth(2);
            g_curve.SetMinimum(low - margin);
            g_curve.SetMaximum(high + 2. * margin);
            legend.AddEntry(g_curve.DrawClone(i_curve == 0 ? "AL" : "L SAME"),
                            i_panel % 2 == 0 ? kModes[i_curve] : kDifferences[i_curve], "l");
        }
        legend.DrawClone();
    }
    c_comparison.Update();
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie() || c_comparison.Write() <= 0) {
        std::cerr << "无法保存模式总波形对照：" << output_file << '\n';
        return;
    }
    TNamed("comparison_file", comparison_file).Write();
}
