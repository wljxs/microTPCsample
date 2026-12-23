#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>

// 读取 X_center GLS 的 reconstruction.root。ne 为真值，charge 为重建电荷。
void garfield_total_gls_plot_AIinit(const char* reconstruction_file, const char* output_file) {
    // ===== 1. 确定全部验证事例的显示范围 =====
    TFile file_in(reconstruction_file, "READ");
    auto* t_events = file_in.Get<TTree>("data/X_center/events");
    if (!t_events || t_events->GetEntries() == 0) {
        std::cerr << "无法读取 GLS 验证结果：" << reconstruction_file << '\n';
        return;
    }
    const double charge_low = std::min(0., t_events->GetMinimum("charge")) - 1.;
    const double charge_high = std::max(t_events->GetMaximum("charge"), t_events->GetMaximum("ne")) + 1.;
    const double residual_extent = std::max(std::abs(t_events->GetMinimum("charge_residual")),
                                           std::abs(t_events->GetMaximum("charge_residual"))) + 1.;
    TH1D h_residual("charge_residual", "GLS charge residual;Q - ne [electrons];Events",
                  161, -residual_extent, residual_extent);
    TH2D h2_residual_vs_ne("residual_vs_ne", "Residual vs truth;ne [electrons];Q - ne [electrons]",
                     80, 0., charge_high, 161, -residual_extent, residual_extent);
    TH2D h2_charge_vs_ne("charge_vs_ne", "Reconstructed charge vs truth;ne [electrons];Q [electrons]",
                   80, 0., charge_high, 80, charge_low, charge_high);
    TH2D h2_residual_vs_charge("residual_vs_charge", "Residual vs reconstructed charge;Q [electrons];Q - ne [electrons]",
                         80, charge_low, charge_high, 161, -residual_extent, residual_extent);
    TH1* h_histograms[]{&h_residual, &h2_residual_vs_ne, &h2_charge_vs_ne, &h2_residual_vs_charge};
    for (auto* h_histogram : h_histograms) {
        h_histogram->SetDirectory(nullptr);
        h_histogram->SetStats(false);
    }

    // ===== 2. 用已保存的逐事例电荷填图 =====
    int ne = 0;
    double charge = 0., charge_residual = 0.;
    t_events->SetBranchStatus("*", 0);
    t_events->SetBranchStatus("ne", 1);
    t_events->SetBranchStatus("charge", 1);
    t_events->SetBranchStatus("charge_residual", 1);
    t_events->SetBranchAddress("ne", &ne);
    t_events->SetBranchAddress("charge", &charge);
    t_events->SetBranchAddress("charge_residual", &charge_residual);
    for (Long64_t i_evt = 0; i_evt < t_events->GetEntries(); ++i_evt) {
        t_events->GetEntry(i_evt);
        h_residual.Fill(charge_residual);
        h2_residual_vs_ne.Fill(ne, charge_residual);
        h2_charge_vs_ne.Fill(ne, charge);
        h2_residual_vs_charge.Fill(charge, charge_residual);
    }

    // ===== 3. 保存四幅电荷诊断图组成的画布 =====
    TCanvas c_diagnostics("charge_diagnostics", "X_{center} GLS charge diagnostics", 1240, 900);
    c_diagnostics.Divide(2, 2);
    c_diagnostics.cd(1);
    h_residual.SetLineColor(kBlue + 1);
    h_residual.SetLineWidth(2);
    h_residual.DrawCopy("HIST");
    for (int i_panel = 1; i_panel < 4; ++i_panel) {
        auto* p_pad = c_diagnostics.cd(i_panel + 1);
        p_pad->SetRightMargin(.15);
        p_pad->SetLogz();
        h_histograms[i_panel]->DrawCopy("COLZ");
    }
    c_diagnostics.Update();
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie() || c_diagnostics.Write() <= 0) {
        std::cerr << "无法保存 GLS 画布：" << output_file << '\n';
        return;
    }
    TNamed("reconstruction_file", reconstruction_file).Write();
}
