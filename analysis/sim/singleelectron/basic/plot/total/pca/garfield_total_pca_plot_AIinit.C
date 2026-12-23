#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TString.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <iostream>

// 方法目录保存同一样本的 basis.root、scores.root 和 variance.root。
// 协方差 PCA 得分是原波形单位，相关矩阵 PCA 得分无量纲。
void garfield_total_pca_plot_AIinit(const char* pca_directory, const char* output_file) {
    // ===== 1. 读取训练主成分和训练、验证的剩余方差 =====
    TFile file_basis(TString::Format("%s/basis.root", pca_directory), "READ");
    TFile file_scores(TString::Format("%s/scores.root", pca_directory), "READ");
    TFile file_variance(TString::Format("%s/variance.root", pca_directory), "READ");
    const auto* mat_upca = file_basis.Get<TMatrixD>("data/X_center/training_components");
    auto* t_scores = file_scores.Get<TTree>("data/X_center/validation_scores");
    auto* t_variance = file_variance.Get<TTree>("data/X_center/variance_summary");
    if (!mat_upca || !t_scores || t_scores->GetEntries() == 0 || !t_variance) {
        std::cerr << "无法读取 PCA 基底、验证得分或方差统计：" << pca_directory << '\n';
        return;
    }
    const bool is_standardized = file_basis.Get<TVectorD>("data/X_center/training_time_SD") != nullptr;
    const char* method_name = is_standardized ? "Correlation PCA" : "Covariance PCA";
    const char* score_unit = is_standardized ? "standardized" : "sim. amplitude";
    TGraph g_remaining[2];
    int sample_kind = 0, removed_components = 0;
    double remaining_fraction = 0.;
    t_variance->SetBranchAddress("sample_kind", &sample_kind);
    t_variance->SetBranchAddress("removed_components", &removed_components);
    t_variance->SetBranchAddress("remaining_variance_fraction", &remaining_fraction);
    for (Long64_t i_evt = 0; i_evt < t_variance->GetEntries(); ++i_evt) {
        t_variance->GetEntry(i_evt);
        g_remaining[sample_kind].SetPoint(removed_components, removed_components, 100. * remaining_fraction);
    }

    // ===== 2. 填充前三个得分对 ne 的分布及 PC1、PC2 联合分布 =====
    constexpr int kSamples = 27;
    int ne = 0, ne_max = 0;
    double vec_score[kSamples]{}, vec_score_extent[3]{};
    t_scores->SetBranchStatus("*", 0);
    t_scores->SetBranchStatus("ne", 1);
    t_scores->SetBranchStatus("score", 1);
    t_scores->SetBranchAddress("ne", &ne);
    t_scores->SetBranchAddress("score", vec_score);
    for (Long64_t i_evt = 0; i_evt < t_scores->GetEntries(); ++i_evt) {
        t_scores->GetEntry(i_evt);
        ne_max = std::max(ne_max, ne);
        for (int i_pc = 0; i_pc < 3; ++i_pc)
            vec_score_extent[i_pc] = std::max(vec_score_extent[i_pc], std::abs(vec_score[i_pc]));
    }
    TH2D h2_scores[3];
    for (int i_pc = 0; i_pc < 3; ++i_pc) {
        vec_score_extent[i_pc] = vec_score_extent[i_pc] > 0. ? 1.01 * vec_score_extent[i_pc] : 1.;
        auto& h2_score = h2_scores[i_pc];
        h2_score.SetName(TString::Format("pc%d_score_vs_ne", i_pc + 1));
        h2_score.SetTitle(TString::Format("Validation PC%d score;ne [electrons];Score [%s]", i_pc + 1, score_unit));
        h2_score.SetBins(80, 0., ne_max + 1., 100, -vec_score_extent[i_pc], vec_score_extent[i_pc]);
        h2_score.SetStats(false);
    }
    TH2D h2_joint_scores("pc1_vs_pc2_score",
                    TString::Format("Validation score correlation;PC1 [%s];PC2 [%s]", score_unit, score_unit),
                    100, -vec_score_extent[0], vec_score_extent[0], 100, -vec_score_extent[1], vec_score_extent[1]);
    h2_joint_scores.SetDirectory(nullptr);
    h2_joint_scores.SetStats(false);
    for (Long64_t i_evt = 0; i_evt < t_scores->GetEntries(); ++i_evt) {
        t_scores->GetEntry(i_evt);
        for (int i_pc = 0; i_pc < 3; ++i_pc)
            h2_scores[i_pc].Fill(ne, vec_score[i_pc]);
        h2_joint_scores.Fill(vec_score[0], vec_score[1]);
    }

    // ===== 3. 画前三个训练主成分、剩余方差和验证得分 =====
    TCanvas c_pca("pca_diagnostics", TString::Format("X_{center} %s", method_name), 1560, 950);
    c_pca.Divide(3, 2);
    c_pca.cd(1);
    TLegend legend_component(.73, .72, .89, .89);
    legend_component.SetBorderSize(0);
    const int kColors[]{kBlue + 1, kRed + 1, kGreen + 2};
    double component_extent = 0.;
    for (int i_t = 0; i_t < kSamples; ++i_t)
        for (int i_pc = 0; i_pc < 3; ++i_pc)
            component_extent = std::max(component_extent, std::abs((*mat_upca)(i_t, i_pc)));
    for (int i_pc = 0; i_pc < 3; ++i_pc) {
        TGraph g_component(kSamples);
        g_component.SetName(TString::Format("training_pc%d", i_pc + 1));
        g_component.SetTitle(TString::Format("%s training components;Time [ns];Component", method_name));
        g_component.SetLineColor(kColors[i_pc]);
        g_component.SetLineWidth(2);
        g_component.SetMinimum(-1.1 * component_extent);
        g_component.SetMaximum(1.1 * component_extent);
        for (int i_t = 0; i_t < kSamples; ++i_t)
            g_component.SetPoint(i_t, 25. * (i_t + 1), (*mat_upca)(i_t, i_pc));
        legend_component.AddEntry(g_component.DrawClone(i_pc == 0 ? "AL" : "L SAME"),
                                 TString::Format("PC%d", i_pc + 1), "l");
    }
    legend_component.DrawClone();

    c_pca.cd(2);
    TLegend legend_variance(.62, .69, .89, .87);
    legend_variance.SetBorderSize(0);
    const char* kSampleLabels[]{"Training", "Validation"};
    const char* kGraphNames[]{"training_remaining_variance", "validation_remaining_variance"};
    for (int i_kind = 0; i_kind < 2; ++i_kind) {
        auto& g_remaining_curve = g_remaining[i_kind];
        g_remaining_curve.SetName(kGraphNames[i_kind]);
        g_remaining_curve.SetTitle("Remaining waveform variance;Removed components K;Remaining variance [%]");
        g_remaining_curve.SetMinimum(0.);
        g_remaining_curve.SetMaximum(105.);
        g_remaining_curve.SetMarkerStyle(20 + i_kind);
        g_remaining_curve.SetMarkerColor(kColors[i_kind]);
        g_remaining_curve.SetLineColor(kColors[i_kind]);
        legend_variance.AddEntry(g_remaining_curve.DrawClone(i_kind == 0 ? "ALP" : "LP SAME"), kSampleLabels[i_kind], "lp");
    }
    legend_variance.DrawClone();
    auto* p_joint_pad = c_pca.cd(3);
    p_joint_pad->SetRightMargin(.15);
    p_joint_pad->SetLogz();
    h2_joint_scores.DrawCopy("COLZ");
    for (int i_pc = 0; i_pc < 3; ++i_pc) {
        auto* p_pad = c_pca.cd(i_pc + 4);
        p_pad->SetRightMargin(.15);
        p_pad->SetLogz();
        h2_scores[i_pc].DrawCopy("COLZ");
    }
    c_pca.Update();

    // ===== 4. 保存总画布 =====
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie() || c_pca.Write() <= 0) {
        std::cerr << "无法保存 PCA 画布：" << output_file << '\n';
        return;
    }
    TNamed("pca_directory", pca_directory).Write();
}
