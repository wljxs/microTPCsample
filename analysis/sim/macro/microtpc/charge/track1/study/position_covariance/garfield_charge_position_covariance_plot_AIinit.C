#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TPad.h>
#include <TTree.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <TSystem.h>

// 读取位置条件 GLS 输出。散点为成功验证事例，分箱均值直接取数值汇总。
void garfield_charge_position_covariance_plot_AIinit(const char* data_file, const char* output_file) {
    TFile data(data_file, "READ");
    auto* validation = data.Get<TTree>("validation");
    auto* summary = data.Get<TTree>("summary");
    const auto* origin = data.Get<TParameter<double>>("phase_origin_mm");
    const auto* pitch = data.Get<TParameter<double>>("pitch_mm");
    if (!validation || !summary || !origin || !pitch)
        throw std::runtime_error("Missing position study data for plotting");

    constexpr int kPanels = 4;
    const auto* study_type = data.Get<TNamed>("study_type");
    const bool is_nnls = study_type && std::string(study_type->GetTitle()) == "sharing_nnls_comparison";
    const auto* use_subtract_mean = data.Get<TParameter<int>>("subtract_sharing_mean");
    const bool use_no_mean = is_nnls && use_subtract_mean && use_subtract_mean->GetVal() == 0;
    const auto* groups = data.Get<TParameter<int>>("position_groups");
    const int n_groups = groups ? groups->GetVal() : 4;
    const auto* no_mean_gls = data.Get<TParameter<int>>("includes_no_mean_gls");
    int methods[kPanels]{0, is_nnls ? 1 : 3, is_nnls ? 2 : 4, is_nnls ? 3 : 7};
    const auto* covariance_source = data.Get<TNamed>("covariance_source");
    const bool is_marginal = covariance_source && std::string(covariance_source->GetTitle()) == "observed_waveform_marginal";
    const char* labels[kPanels]{
        is_nnls ? "Original NNLS" : "Fixed GLS",
        is_nnls ? "Sharing mean NNLS" : (is_marginal ? "Y marginal covariance" : "Y covariance"),
        is_nnls ? "Sharing mean marginal GLS" : (is_marginal ? "Y mean + marginal cov." : "Y mean + covariance"),
        is_nnls ? "Sharing mean marginal NNLS" : (is_marginal ? "Sharing mean + marginal cov." : "Sharing mean + covariance")};
    if (use_no_mean) {
        labels[1] = "No mean NNLS";
        labels[2] = "No mean marginal GLS";
        labels[3] = "No mean marginal NNLS";
    }
    if (!is_nnls && no_mean_gls && no_mean_gls->GetVal() == 1) {
        methods[0] = 8;
        methods[1] = 9;
        methods[2] = 10;
        methods[3] = 5;
        labels[0] = "Global cov., no mean";
        labels[1] = "Y-bin cov., no mean";
        labels[2] = "Sharing-bin cov., no mean";
        labels[3] = "Sharing mean + global cov.";
    }
    const int colors[kPanels]{kGray + 2, kAzure + 2, kOrange + 7, kGreen + 2};
    int direction = 0, method = 0, status = 0;
    double y_mm = 0., residual[6]{};
    if (validation->SetBranchAddress("direction", &direction) < 0 ||
        validation->SetBranchAddress("method", &method) < 0 ||
        validation->SetBranchAddress("status", &status) < 0 ||
        validation->SetBranchAddress("track_mid_y_mm", &y_mm) < 0 ||
        validation->SetBranchAddress("residual_ne", residual) < 0)
        throw std::runtime_error("Missing validation branches");
    TGraph g_total[2][kPanels], g_mean[2][6][kPanels];
    double range[2]{};
    for (Long64_t i = 0; i < validation->GetEntries(); ++i) {
        if (validation->GetEntry(i) <= 0 || direction < 0 || direction > 1)
            throw std::runtime_error("Cannot read charge residual row");
        const int panel = std::find(methods, methods + kPanels, method) - methods;
        if (status == 0 && panel < kPanels) {
            auto& graph = g_total[direction][panel];
            graph.SetPoint(graph.GetN(), y_mm, residual[5]);
            range[direction] = std::max(range[direction], std::abs(residual[5]));
        }
    }

    int phase = 0, layer = 0;
    double bias = 0.;
    if (summary->SetBranchAddress("method", &method) < 0 ||
        summary->SetBranchAddress("direction", &direction) < 0 ||
        summary->SetBranchAddress("phase_group", &phase) < 0 ||
        summary->SetBranchAddress("layer", &layer) < 0 ||
        summary->SetBranchAddress("bias_ne", &bias) < 0)
        throw std::runtime_error("Missing summary branches");
    const double start = origin->GetVal();
    const double end = start + pitch->GetVal();
    for (Long64_t i = 0; i < summary->GetEntries(); ++i) {
        if (summary->GetEntry(i) <= 0 || direction < 0 || direction > 1 ||
            layer < -1 || layer >= 5 || phase < -1 || phase >= n_groups)
            throw std::runtime_error("Cannot read validated phase summary");
        const int panel = std::find(methods, methods + kPanels, method) - methods;
        if (phase >= 0 && panel < kPanels && std::isfinite(bias)) {
            auto& graph = g_mean[direction][layer < 0 ? 5 : layer][panel];
            graph.SetPoint(graph.GetN(), start + (phase + 0.5) * pitch->GetVal() / n_groups, bias);
        }
    }

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "NEW");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create position covariance plot file");
    TNamed("data_file", data_file).Write();
    TCanvas c_scatter("total_charge_residual_vs_y", "Total charge residual vs truth midpoint Y", 1600, 820);
    c_scatter.Divide(kPanels, 2);
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        for (int i_panel = 0; i_panel < kPanels; ++i_panel) {
            c_scatter.cd(i_dir * kPanels + i_panel + 1);
            gPad->SetLeftMargin(0.16);
            const double extent = std::max(1., 1.05 * range[i_dir]);
            auto* frame = gPad->DrawFrame(start, -extent, end, extent);
            frame->SetTitle(Form("%c  %s;True midpoint y [mm];Q_{reco} - Q_{MC} [e^{-}]", 'X' + i_dir, labels[i_panel]));
            TLine zero(start, 0., end, 0.);
            zero.SetLineStyle(2);
            zero.DrawClone();
            auto& graph = g_total[i_dir][i_panel];
            graph.SetName(Form("scatter_%c_%d", 'X' + i_dir, methods[i_panel]));
            graph.SetMarkerStyle(7);
            graph.SetMarkerColor(colors[i_panel]);
            graph.Draw("P SAME");
        }
    }
    c_scatter.Write();

    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        TCanvas c_profiles(Form("charge_bias_by_y_%c", 'X' + i_dir), "Mean charge residual by truth Y", 1470, 860);
        c_profiles.Divide(3, 2);
        for (int i_layer = 0; i_layer < 6; ++i_layer) {
            c_profiles.cd(i_layer + 1);
            gPad->SetLeftMargin(0.15);
            double extent = 1.;
            for (const auto& graph : g_mean[i_dir][i_layer])
                for (int point = 0; point < graph.GetN(); ++point)
                    extent = std::max(extent, 1.12 * std::abs(graph.GetPointY(point)));
            auto* frame = gPad->DrawFrame(start, -extent, end, extent);
            const std::string title = i_layer < 5 ? "Layer " + std::to_string(i_layer) : "Total charge";
            frame->SetTitle(Form("%c  %s;True midpoint y [mm];Mean residual [e^{-}]", 'X' + i_dir, title.c_str()));
            TLine zero(start, 0., end, 0.);
            zero.SetLineStyle(2);
            zero.DrawClone();
            TLegend legend(0.33, 0.67, 0.88, 0.88);
            legend.SetTextSize(0.035);
            legend.SetBorderSize(0);
            legend.SetFillStyle(0);
            for (int i_panel = 0; i_panel < kPanels; ++i_panel) {
                auto& graph = g_mean[i_dir][i_layer][i_panel];
                graph.SetName(Form("bias_%c_%d_%d", 'X' + i_dir, i_layer, methods[i_panel]));
                graph.SetMarkerStyle(20 + i_panel);
                graph.SetMarkerColor(colors[i_panel]);
                graph.SetLineColor(colors[i_panel]);
                graph.Draw("LP SAME");
                legend.AddEntry(&graph, labels[i_panel], "lp");
            }
            if (i_layer == 0)
                legend.DrawClone();
        }
        c_profiles.Write();
    }
}
