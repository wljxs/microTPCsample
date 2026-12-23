#include <TAxis.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TString.h>
#include <TTree.h>

#include <algorithm>
#include <iostream>

// 从 ne_total.root 画前 10 条独立验证事例的观测、真值预测和残差。
void garfield_total_waveform_examples_AIinit(const char* residual_file, const char* output_file) {
    TFile file_in(residual_file, "READ");
    auto* t_events = file_in.Get<TTree>("data/X_center/events");
    if (!t_events || t_events->GetEntries() == 0) {
        std::cerr << "无法读取总波形验证事例：" << residual_file << '\n';
        return;
    }
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建波形事例画布文件：" << output_file << '\n';
        return;
    }

    constexpr int kSamples = 28;
    double time_ns[kSamples]{}, observed[kSamples]{}, predicted[kSamples]{}, residual[kSamples]{};
    for (int i_t = 0; i_t < kSamples; ++i_t)
        time_ns[i_t] = 25. * i_t;
    int event = 0, ne = 0;
    t_events->SetBranchAddress("event", &event);
    t_events->SetBranchAddress("ne", &ne);
    t_events->SetBranchAddress("observed", observed);
    t_events->SetBranchAddress("prediction", predicted);
    t_events->SetBranchAddress("waveform_residual", residual);
    for (Long64_t i_evt = 0; i_evt < std::min<Long64_t>(10, t_events->GetEntries()); ++i_evt) {
        t_events->GetEntry(i_evt);
        TCanvas c_event(TString::Format("event_%d", event), "X_{center} validation event", 950, 760);
        c_event.Divide(1, 2);
        c_event.cd(1);
        TGraph g_waveform(kSamples, time_ns, observed), g_prediction(kSamples, time_ns, predicted);
        g_waveform.SetName("observed");
        g_prediction.SetName("prediction");
        g_waveform.SetTitle(TString::Format("Event %d, ne = %d;Time [ns];Sim. amplitude", event, ne));
        g_waveform.SetMinimum(std::min(g_waveform.GetYaxis()->GetXmin(), g_prediction.GetYaxis()->GetXmin()));
        g_waveform.SetMaximum(std::max(g_waveform.GetYaxis()->GetXmax(), g_prediction.GetYaxis()->GetXmax()));
        g_waveform.SetLineWidth(2);
        g_prediction.SetLineWidth(2);
        g_prediction.SetLineStyle(2);
        g_prediction.SetLineColor(kRed + 1);
        TLegend legend(.64, .7, .89, .88);
        legend.SetBorderSize(0);
        legend.AddEntry(g_waveform.DrawClone("AL"), "Observed", "l");
        legend.AddEntry(g_prediction.DrawClone("L SAME"), "Prediction from ne", "l");
        legend.DrawClone();
        c_event.cd(2);
        TGraph g_difference(kSamples, time_ns, residual);
        g_difference.SetName("waveform_residual");
        g_difference.SetTitle("Observed minus prediction;Time [ns];Sim. amplitude");
        g_difference.SetLineColor(kBlue + 1);
        g_difference.SetLineWidth(2);
        g_difference.DrawClone("AL");
        c_event.Update();
        if (c_event.Write() <= 0) {
            std::cerr << "无法保存事例画布：" << event << '\n';
            return;
        }
    }
    TNamed("residual_file", residual_file).Write();
}
