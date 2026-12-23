#include <Math/DistFunc.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <iostream>

// 读取 GLS 回代统计。参考曲线是同一自由度下的理论卡方分布，未对验证分布拟合。
void garfield_total_gls_chi_square_plot_AIinit(const char* waveform_file, const char* output_file) {
    TFile file_in(waveform_file, "READ");
    auto* t_events = file_in.Get<TTree>("data/X_center/events");
    const auto* ndf_param = file_in.Get<TParameter<int>>("data/X_center/degrees_of_freedom");
    if (!t_events || !ndf_param || ndf_param->GetVal() <= 0) {
        std::cerr << "无法读取 GLS 卡方统计：" << waveform_file << '\n';
        return;
    }
    const int degrees = ndf_param->GetVal();
    TH1D h_observed("observed_chi_square", "GLS validation;Waveform #chi^{2};Events / bin",
                  2 * degrees, 0., 4. * degrees);
    TH1D h_expected("expected_chi_square", "", 2 * degrees, 0., 4. * degrees);
    h_observed.SetDirectory(nullptr);
    h_expected.SetDirectory(nullptr);
    h_observed.SetStats(false);
    h_expected.SetStats(false);
    double chi_square = 0.;
    t_events->SetBranchStatus("*", 0);
    t_events->SetBranchStatus("chi_square", 1);
    t_events->SetBranchAddress("chi_square", &chi_square);
    for (Long64_t i_evt = 0; i_evt < t_events->GetEntries(); ++i_evt) {
        t_events->GetEntry(i_evt);
        h_observed.Fill(chi_square);
    }
    for (int i_bin = 1; i_bin <= h_expected.GetNbinsX(); ++i_bin) {
        const double low = h_expected.GetXaxis()->GetBinLowEdge(i_bin);
        const double high = h_expected.GetXaxis()->GetBinUpEdge(i_bin);
        const double probability = ROOT::Math::chisquared_cdf_c(low, degrees)
                                 - ROOT::Math::chisquared_cdf_c(high, degrees);
        h_expected.SetBinContent(i_bin, t_events->GetEntries() * probability);
    }
    h_expected.SetBinContent(h_expected.GetNbinsX() + 1,
                           t_events->GetEntries() * ROOT::Math::chisquared_cdf_c(4. * degrees, degrees));

    TCanvas c_chi_square("chi_square", "X_{center} GLS chi-square", 950, 660);
    h_observed.SetLineColor(kBlue + 1);
    h_observed.SetLineWidth(2);
    h_observed.SetMaximum(1.15 * std::max(h_observed.GetMaximum(), h_expected.GetMaximum()));
    h_expected.SetLineColor(kRed + 1);
    h_expected.SetLineWidth(2);
    h_expected.SetLineStyle(2);
    TLegend legend(.58, .70, .89, .88);
    legend.SetBorderSize(0);
    legend.AddEntry(h_observed.DrawCopy("HIST"), "Validation", "l");
    legend.AddEntry(h_expected.DrawCopy("HIST SAME"), TString::Format("Theory, %d dof", degrees), "l");
    legend.AddEntry(static_cast<TObject*>(nullptr), TString::Format("Overflow: %.0f", h_observed.GetBinContent(h_observed.GetNbinsX() + 1)), "");
    legend.DrawClone();
    c_chi_square.Update();
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie() || c_chi_square.Write() <= 0) {
        std::cerr << "无法保存 GLS 卡方画布：" << output_file << '\n';
        return;
    }
    TNamed("waveform_file", waveform_file).Write();
}
