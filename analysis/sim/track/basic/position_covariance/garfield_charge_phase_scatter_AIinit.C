#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1.h>
#include <TLine.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <TSystem.h>

// 读取位置响应验证树，横轴为模拟径迹中点 Y，纵轴为各层或总电荷的 Q_reco - Q_MC。
// 可另传协方差对照结果，只画指定响应方案，两个文件的散点共用坐标。
void garfield_charge_phase_scatter_AIinit(const char* data_file, const char* output_file,
                                         const char* comparison_file = nullptr, int compared_method = 3) {
    constexpr int kLayers = 5, kMaxMethods = 4;
    const int colors[]{kGray + 2, kBlue + 1, kRed + 1, kGreen + 2};
    const char* input_files[]{data_file, comparison_file};
    const int n_inputs = comparison_file ? 2 : 1;
    int n_panels = n_inputs;
    std::string labels[kMaxMethods];
    TGraph g_points[kLayers + 1][2][kMaxMethods];
    double largest_residual[kLayers + 1]{};
    double min_y = std::numeric_limits<double>::infinity(), max_y = -min_y;
    for (int i_input = 0; i_input < n_inputs; ++i_input) {
        TFile data(input_files[i_input], "READ");
        auto* validation = data.Get<TTree>("validation");
        const auto* method_count = data.Get<TParameter<int>>("method_count");
        if (!validation || !method_count || method_count->GetVal() < 1 || method_count->GetVal() > kMaxMethods)
            throw std::runtime_error("Cannot read phase validation rows or methods");
        const int n_methods = method_count->GetVal();
        if (comparison_file) {
            if (compared_method < 0 || compared_method >= n_methods)
                throw std::runtime_error("Missing method for covariance scatter comparison");
            labels[i_input] = i_input == 0 ? "Global waveform covariance" : "Original GLS residual covariance";
        } else {
            n_panels = n_methods;
            for (int i_method = 0; i_method < n_methods; ++i_method) {
                const auto* label = data.Get<TNamed>(Form("method_label_%d", i_method));
                if (!label)
                    throw std::runtime_error("Missing phase validation method label");
                labels[i_method] = label->GetTitle();
            }
        }

        int direction = 0, method = 0;
        bool is_success = false;
        double y_mm = 0., residual[kLayers + 1]{};
        if (validation->SetBranchAddress("direction", &direction) < 0 ||
            validation->SetBranchAddress("method", &method) < 0 ||
            validation->SetBranchAddress("success", &is_success) < 0 ||
            validation->SetBranchAddress("y_mm", &y_mm) < 0 ||
            validation->SetBranchAddress("residual_ne", residual) < 0)
            throw std::runtime_error("Missing phase validation branches");

        for (Long64_t i_entry = 0; i_entry < validation->GetEntries(); ++i_entry) {
            if (validation->GetEntry(i_entry) <= 0 || direction < 0 || direction >= 2 ||
                method < 0 || method >= n_methods || !std::isfinite(y_mm))
                throw std::runtime_error("Invalid phase validation row");
            if (!is_success || (comparison_file && method != compared_method))
                continue;
            const int i_panel = comparison_file ? i_input : method;
            min_y = std::min(min_y, y_mm);
            max_y = std::max(max_y, y_mm);
            for (int i_layer = 0; i_layer <= kLayers; ++i_layer) {
                if (!std::isfinite(residual[i_layer]))
                    throw std::runtime_error("Nonfinite charge residual");
                g_points[i_layer][direction][i_panel].AddPoint(y_mm, residual[i_layer]);
                largest_residual[i_layer] = std::max(largest_residual[i_layer], std::abs(residual[i_layer]));
            }
        }
    }
    if (min_y >= max_y)
        throw std::runtime_error("Missing range of validation Y positions");
    const double margin_y = 0.02 * (max_y - min_y);
    min_y -= margin_y;
    max_y += margin_y;

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "NEW");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create phase scatter ROOT");
    TNamed("data_file", data_file).Write();
    if (comparison_file) {
        TNamed("comparison_file", comparison_file).Write();
        TParameter<int>("compared_method", compared_method).Write();
    }
    for (int i_layer = 0; i_layer <= kLayers; ++i_layer) {
        const TString name = i_layer == kLayers ? "total_charge_residual_vs_y"
                                              : Form("tier%d_charge_residual_vs_y", i_layer);
        TCanvas c_canvas(name, "Charge residual vs true midpoint Y", comparison_file ? 1200 : 1650, 850);
        c_canvas.Divide(n_panels, 2);
        const double extent = std::max(1., 1.06 * largest_residual[i_layer]);
        for (int i_dir = 0; i_dir < 2; ++i_dir)
            for (int i_method = 0; i_method < n_panels; ++i_method) {
                c_canvas.cd(i_dir * n_panels + i_method + 1);
                gPad->SetLeftMargin(0.17);
                gPad->SetBottomMargin(0.14);
                auto* frame = gPad->DrawFrame(min_y, -extent, max_y, extent);
                frame->SetTitle(Form("%c  %s;True midpoint Y [mm];Q_{reco} - Q_{MC} [e^{-}]",
                                     'X' + i_dir, labels[i_method].c_str()));
                TLine zero(min_y, 0., max_y, 0.);
                zero.SetLineStyle(2);
                zero.DrawClone();
                auto& graph = g_points[i_layer][i_dir][i_method];
                graph.SetName(Form("scatter_%c_%d", 'X' + i_dir, i_method));
                graph.SetMarkerStyle(7);
                graph.SetMarkerColor(colors[i_method]);
                graph.Draw("P SAME");
            }
        c_canvas.Write();
    }
}
