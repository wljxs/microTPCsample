#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TPaveText.h>
#include <TTree.h>

#include <algorithm>
#include <iostream>

// 从 gain.root 读取增益分箱和已保存的 Polya 拟合。
void garfield_gain_plot_AIinit(const char* gain_file, const char* output_file) {
    TFile file_in(gain_file, "READ");
    auto* h_spectrum = file_in.Get<TH1D>("data/gain_spectrum");
    auto* h_positive = file_in.Get<TH1D>("data/positive_gain_spectrum");
    auto* t_statistics = file_in.Get<TTree>("data/gain_statistics");
    const auto* p_fit_status = file_in.Get<TParameter<int>>("data/polya_fit_status");
    auto* f_polya = file_in.Get<TF1>("data/polya");
    if (!h_spectrum || !h_positive || !t_statistics || !p_fit_status) {
        std::cerr << "无法读取增益统计：" << gain_file << '\n';
        return;
    }
    Long64_t count = 0, n_positive = 0, n_zero = 0;
    double mean_gain = 0., mean_positive = 0.;
    t_statistics->SetBranchAddress("events", &count);
    t_statistics->SetBranchAddress("positive_events", &n_positive);
    t_statistics->SetBranchAddress("zero_events", &n_zero);
    t_statistics->SetBranchAddress("mean_gain", &mean_gain);
    t_statistics->SetBranchAddress("mean_positive_gain", &mean_positive);
    t_statistics->GetEntry(0);

    TCanvas c_gain_spectrum("gainSpectrum", "Single-electron avalanche gain", 1000, 700);
    h_spectrum->SetStats(false);
    h_spectrum->SetLineColor(kGray + 2);
    h_spectrum->SetMinimum(0.);
    h_spectrum->SetMaximum(std::max(1., 1.30 * h_spectrum->GetMaximum()));
    h_positive->SetStats(false);
    h_positive->SetLineColor(kBlue + 1);
    TLegend legend(.55, .73, .89, .88);
    legend.SetBorderSize(0);
    legend.AddEntry(h_spectrum->DrawCopy("HIST"), "Input events", "l");
    legend.AddEntry(h_positive->DrawCopy("HIST SAME"), "Positive gain", "l");
    TPaveText labels(.55, .40, .89, .71, "NDC");
    labels.SetFillStyle(0);
    labels.SetBorderSize(0);
    labels.SetTextFont(42);
    labels.AddText(TString::Format("N = %lld, positive: %lld, zero: %lld", count, n_positive, n_zero));
    labels.AddText(TString::Format("Mean gain: %.2f, positive: %.2f", mean_gain, mean_positive));
    if (f_polya) {
        f_polya->SetLineColor(kRed + 1);
        f_polya->SetLineWidth(2);
        f_polya->SetNpx(1000);
        legend.AddEntry(f_polya->DrawClone("SAME"), "Polya fit to positive gain", "l");
        labels.AddText(TString::Format("Polya mean: %.2f #pm %.2f", f_polya->GetParameter(1),
                                       f_polya->GetParError(1)));
        labels.AddText(TString::Format("#theta: %.3f #pm %.3f", f_polya->GetParameter(2),
                                       f_polya->GetParError(2)));
    } else {
        labels.AddText(TString::Format("Fit status: %d", p_fit_status->GetVal()));
    }
    legend.DrawClone();
    labels.DrawClone();
    c_gain_spectrum.Update();

    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie() || c_gain_spectrum.Write() <= 0) {
        std::cerr << "无法保存增益画布：" << output_file << '\n';
        return;
    }
    TNamed("gain_file", gain_file).Write();
}
