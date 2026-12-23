#include <TCanvas.h>
#include <TFile.h>
#include <TLegend.h>
#include <TMultiGraph.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <stdexcept>
#include <TSystem.h>

// 绘图只读取分档统计，均值为 Q - Q_MC，横轴是发射点 Y 在一条距内的相位。
void garfield_charge_tier0_phase_plot_AIinit(const char* data_file, const char* output_file) {
    TFile data(data_file, "READ");
    auto* summary = data.Get<TTree>("summary");
    if (!summary)
        throw std::runtime_error("Cannot read tier 0 phase summary");
    const auto* method_count = data.Get<TParameter<int>>("method_count");
    const int n_methods = method_count ? method_count->GetVal() : 2;
    if (n_methods < 2 || n_methods > 4)
        throw std::runtime_error("Unexpected number of phase response curves");
    const int colors[]{kGray + 2, kBlue + 1, kRed + 1, kGreen + 2};
    const char* labels[]{"Fixed response", "Binned tier0 response", "Five shifted responses", "Five simulated layers"};
    for (int fit = 0; fit < n_methods; ++fit) {
        const auto* label = data.Get<TNamed>(Form("method_label_%d", fit));
        if (label)
            labels[fit] = label->GetTitle();
    }
    int direction = 0, method = 0, bin = 0, layer = 0, count = 0;
    double bias = 0.;
    summary->SetBranchAddress("direction", &direction);
    summary->SetBranchAddress("method", &method);
    summary->SetBranchAddress("bin", &bin);
    summary->SetBranchAddress("layer", &layer);
    summary->SetBranchAddress("count", &count);
    summary->SetBranchAddress("bias_ne", &bias);

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "NEW");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create tier 0 phase plots");
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        TCanvas c_canvas(Form("charge_bias_by_y_%c", 'X' + i_axis), "Charge bias by Y phase", 1320, 780);
        c_canvas.Divide(3, 2);
        for (int i_panel = 0; i_panel < 6; ++i_panel) {
            c_canvas.cd(i_panel + 1);
            auto* curves = new TMultiGraph();
            curves->SetBit(kCanDelete);
            const TString title = i_panel == 5 ? "Total charge" : Form("tier%d", i_panel);
            curves->SetTitle(title + ";Injection Y phase (mm);Mean charge residual (electrons)");
            TGraph* g_graphs[4]{};
            for (int i_method = 0; i_method < n_methods; ++i_method)
                g_graphs[i_method] = new TGraph();
            for (Long64_t i_entry = 0; i_entry < summary->GetEntries(); ++i_entry) {
                summary->GetEntry(i_entry);
                if (direction == i_axis && layer == i_panel && bin >= 0 && count > 0)
                    g_graphs[method]->AddPoint((bin + 0.5) * 0.04, bias);
            }
            for (int i_method = 0; i_method < n_methods; ++i_method) {
                g_graphs[i_method]->SetLineColor(colors[i_method]);
                g_graphs[i_method]->SetMarkerColor(g_graphs[i_method]->GetLineColor());
                g_graphs[i_method]->SetMarkerStyle(20 + i_method);
                curves->Add(g_graphs[i_method], "LP");
            }
            curves->Draw("A");
            if (i_panel == 5) {
                auto* legend = new TLegend(.40, .69, .88, .88);
                legend->SetBit(kCanDelete);
                for (int i_method = 0; i_method < n_methods; ++i_method)
                    legend->AddEntry(g_graphs[i_method], labels[i_method], "lp");
                legend->Draw();
            }
        }
        c_canvas.Write();
    }
}
