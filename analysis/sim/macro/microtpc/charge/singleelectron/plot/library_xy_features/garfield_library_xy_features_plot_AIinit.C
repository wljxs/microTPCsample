#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TMultiGraph.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <array>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr int kModes = 3;

struct ScanRow {
    int mode = 0;
    int bin_index = 0;
    double coord = 0.;
    double amp_rel = 0.;
    double shape_diff = 0.;
    double svd_c[3]{};
    double p_over_i = 0.;
    double t_mean = 0.;
    double early_frac = 0.;
    double asym_i = 0.;
    double sharing_i = 0.;
    double eta_i = 0.;
    double strip_unit_i[3]{};
    double ratio_xbet = 0.;
    double ratio_ycen = 0.;
};

std::array<std::vector<ScanRow>, kModes> read_scan_tree(TTree* tree) {
    std::array<std::vector<ScanRow>, kModes> arr_rows;
    ScanRow row;
    tree->SetBranchAddress("mode", &row.mode);
    tree->SetBranchAddress("bin", &row.bin_index);
    tree->SetBranchAddress("coord_center_mm", &row.coord);
    tree->SetBranchAddress("amp_rel", &row.amp_rel);
    tree->SetBranchAddress("shape_diff", &row.shape_diff);
    tree->SetBranchAddress("svd_c", row.svd_c);
    tree->SetBranchAddress("p_over_i_mean", &row.p_over_i);
    tree->SetBranchAddress("t_mean_mean", &row.t_mean);
    tree->SetBranchAddress("early_frac_mean", &row.early_frac);
    tree->SetBranchAddress("asym_i_mean", &row.asym_i);
    tree->SetBranchAddress("sharing_i_mean", &row.sharing_i);
    tree->SetBranchAddress("eta_i_mean", &row.eta_i);
    tree->SetBranchAddress("strip_unit_i_mean", row.strip_unit_i);
    tree->SetBranchAddress("ratio_xbet_xcen_i_mean", &row.ratio_xbet);
    tree->SetBranchAddress("ratio_ycen_xcen_i_mean", &row.ratio_ycen);
    for (Long64_t i_entry = 0; i_entry < tree->GetEntries(); ++i_entry) {
        if (tree->GetEntry(i_entry) <= 0)
            throw std::runtime_error("读取扫描树失败");
        if (row.mode >= 0 && row.mode < kModes)
            arr_rows[row.mode].push_back(row);
    }
    tree->ResetBranchAddresses();
    return arr_rows;
}

TGraph* make_graph(const std::vector<ScanRow>& vec_rows, std::function<double(const ScanRow&)> getter,
                   int color, int style = 1) {
    auto* p_graph = new TGraph(static_cast<int>(vec_rows.size()));
    for (int i_point = 0; i_point < static_cast<int>(vec_rows.size()); ++i_point)
        p_graph->SetPoint(i_point, vec_rows[i_point].coord, getter(vec_rows[i_point]));
    p_graph->SetLineColor(color);
    p_graph->SetMarkerColor(color);
    p_graph->SetLineStyle(style);
    p_graph->SetLineWidth(2);
    return p_graph;
}

void draw_three_mode_panel(TVirtualPad* pad, const std::array<std::vector<ScanRow>, kModes>& arr_rows,
                           std::function<double(const ScanRow&)> getter,
                           const char* title, const char* x_title, const char* y_title) {
    pad->cd();
    pad->SetGrid();
    const int k_colors[kModes] = {kBlue + 1, kRed + 1, kGreen + 2};
    const char* k_names[kModes] = {"X_center", "X_between", "Y_center"};
    auto* p_multigraph = new TMultiGraph();
    p_multigraph->SetTitle(Form("%s;%s;%s", title, x_title, y_title));
    auto* p_legend = new TLegend(0.62, 0.72, 0.88, 0.88);
    p_legend->SetBorderSize(0);
    p_legend->SetFillStyle(0);
    for (int i_mode = 0; i_mode < kModes; ++i_mode) {
        auto* p_graph = make_graph(arr_rows[i_mode], getter, k_colors[i_mode]);
        p_multigraph->Add(p_graph, "L");
        p_legend->AddEntry(p_graph, k_names[i_mode], "l");
    }
    p_multigraph->Draw("A");
    p_legend->Draw();
}

}  // namespace

// 读取 xy_100bin_summary.root，生成 100 档幅值、比值、形状、SVD 系数及 10x10 二维总画布。
void garfield_library_xy_features_plot_AIinit(
    const char* summary_file = "result/sim/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/xy_features/xy_100bin_summary.root",
    const char* output_file = "result/sim/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/xy_features/xy_100bin_plots.root") {
    gStyle->SetOptStat(0);

    TFile file_in(summary_file, "READ");
    if (file_in.IsZombie())
        throw std::runtime_error(std::string("无法打开汇总文件：") + summary_file);
    const auto* named_status = file_in.Get<TNamed>("data/solve_status");
    auto* t_scan_x = file_in.Get<TTree>("data/scan_x");
    auto* t_scan_y = file_in.Get<TTree>("data/scan_y");
    auto* t_grid = file_in.Get<TTree>("data/grid_2d");
    const auto* p_xmin = file_in.Get<TParameter<double>>("data/xmin_mm");
    const auto* p_xmax = file_in.Get<TParameter<double>>("data/xmax_mm");
    const auto* p_ymin = file_in.Get<TParameter<double>>("data/ymin_mm");
    const auto* p_ymax = file_in.Get<TParameter<double>>("data/ymax_mm");
    if (!named_status || TString(named_status->GetTitle()) != "success" || !t_scan_x || !t_scan_y || !t_grid ||
        !p_xmin || !p_xmax || !p_ymin || !p_ymax)
        throw std::runtime_error("汇总文件缺少必要数据树或 solve_status");

    const auto arr_scan_x = read_scan_tree(t_scan_x);
    const auto arr_scan_y = read_scan_tree(t_scan_y);

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie())
        throw std::runtime_error(std::string("无法创建绘图输出文件：") + output_file);
    auto* dir_plots = file_out.mkdir("plots");
    dir_plots->cd();

    // 1. 幅值与逐条份额画布
    {
        TCanvas c_amp_vs_xy("c_amp_vs_xy", "Amplitude vs x0 and y0 (100 bins)", 1200, 900);
        c_amp_vs_xy.Divide(2, 2);
        draw_three_mode_panel(c_amp_vs_xy.cd(1), arr_scan_x, [](const ScanRow& row) { return 100. * row.amp_rel; },
                              "Relative Total Amplitude vs x_{0}", "x_{0} [mm]", "(I/n_{e}) / global - 1 [%]");
        draw_three_mode_panel(c_amp_vs_xy.cd(2), arr_scan_y, [](const ScanRow& row) { return 100. * row.amp_rel; },
                              "Relative Total Amplitude vs y_{0}", "y_{0} [mm]", "(I/n_{e}) / global - 1 [%]");

        // 左下：X_center 逐条单位电子积分 vs x0
        auto* p_pad_strip_x = c_amp_vs_xy.cd(3);
        p_pad_strip_x->SetGrid();
        auto* p_mg_strip_x = new TMultiGraph();
        p_mg_strip_x->SetTitle("X_center Strip Unit-ne Integral vs x_{0};x_{0} [mm];Strip I / n_{e}");
        auto* p_leg_strip_x = new TLegend(0.65, 0.72, 0.88, 0.88);
        p_leg_strip_x->SetBorderSize(0);
        p_leg_strip_x->SetFillStyle(0);
        const int k_strip_colors[3] = {kBlue + 1, kBlack, kRed + 1};
        const char* k_strip_labels[3] = {"Left", "Center", "Right"};
        for (int i_strip = 0; i_strip < 3; ++i_strip) {
            auto* p_graph = make_graph(arr_scan_x[0], [i_strip](const ScanRow& row) { return row.strip_unit_i[i_strip]; }, k_strip_colors[i_strip]);
            p_mg_strip_x->Add(p_graph, "L");
            p_leg_strip_x->AddEntry(p_graph, k_strip_labels[i_strip], "l");
        }
        p_mg_strip_x->Draw("A");
        p_leg_strip_x->Draw();

        // 右下：Y_center 逐条单位电子积分 vs y0
        auto* p_pad_strip_y = c_amp_vs_xy.cd(4);
        p_pad_strip_y->SetGrid();
        auto* p_mg_strip_y = new TMultiGraph();
        p_mg_strip_y->SetTitle("Y_center Strip Unit-ne Integral vs y_{0};y_{0} [mm];Strip I / n_{e}");
        auto* p_leg_strip_y = new TLegend(0.65, 0.72, 0.88, 0.88);
        p_leg_strip_y->SetBorderSize(0);
        p_leg_strip_y->SetFillStyle(0);
        for (int i_strip = 0; i_strip < 3; ++i_strip) {
            auto* p_graph = make_graph(arr_scan_y[2], [i_strip](const ScanRow& row) { return row.strip_unit_i[i_strip]; }, k_strip_colors[i_strip]);
            p_mg_strip_y->Add(p_graph, "L");
            p_leg_strip_y->AddEntry(p_graph, k_strip_labels[i_strip], "l");
        }
        p_mg_strip_y->Draw("A");
        p_leg_strip_y->Draw();

        dir_plots->cd();
        c_amp_vs_xy.Write();
    }

    // 2. 比值与共享画布
    {
        TCanvas c_ratio_vs_xy("c_ratio_vs_xy", "Strip Sharing & Mode Ratios vs x0 and y0", 1500, 900);
        c_ratio_vs_xy.Divide(3, 2);
        draw_three_mode_panel(c_ratio_vs_xy.cd(1), arr_scan_x, [](const ScanRow& row) { return row.sharing_i; },
                              "Strip Sharing s_{I} vs x_{0}", "x_{0} [mm]", "Sharing s_{I}");
        draw_three_mode_panel(c_ratio_vs_xy.cd(2), arr_scan_x, [](const ScanRow& row) { return row.asym_i; },
                              "Left-Right Asymmetry vs x_{0}", "x_{0} [mm]", "(I_{R}^{+}-I_{L}^{+}) / #Sigma I^{+}");
        {
            auto* p_pad_ratio_x = c_ratio_vs_xy.cd(3);
            p_pad_ratio_x->SetGrid();
            auto* p_mg_ratio_x = new TMultiGraph();
            p_mg_ratio_x->SetTitle("Cross-Mode Integral Ratios vs x_{0};x_{0} [mm];Total Integral Ratio");
            auto* p_graph_xbet_x = make_graph(arr_scan_x[0], [](const ScanRow& row) { return row.ratio_xbet; }, kRed + 1);
            auto* p_graph_ycen_x = make_graph(arr_scan_x[0], [](const ScanRow& row) { return row.ratio_ycen; }, kGreen + 2);
            p_mg_ratio_x->Add(p_graph_xbet_x, "L");
            p_mg_ratio_x->Add(p_graph_ycen_x, "L");
            p_mg_ratio_x->Draw("A");
            auto* p_leg_ratio_x = new TLegend(0.55, 0.75, 0.88, 0.88);
            p_leg_ratio_x->SetBorderSize(0);
            p_leg_ratio_x->SetFillStyle(0);
            p_leg_ratio_x->AddEntry(p_graph_xbet_x, "X_between / X_center", "l");
            p_leg_ratio_x->AddEntry(p_graph_ycen_x, "Y_center / X_center", "l");
            p_leg_ratio_x->Draw();
        }
        draw_three_mode_panel(c_ratio_vs_xy.cd(4), arr_scan_y, [](const ScanRow& row) { return row.sharing_i; },
                              "Strip Sharing s_{I} vs y_{0}", "y_{0} [mm]", "Sharing s_{I}");
        draw_three_mode_panel(c_ratio_vs_xy.cd(5), arr_scan_y, [](const ScanRow& row) { return row.asym_i; },
                              "Left-Right Asymmetry vs y_{0}", "y_{0} [mm]", "(I_{R}^{+}-I_{L}^{+}) / #Sigma I^{+}");
        {
            auto* p_pad_ratio_y = c_ratio_vs_xy.cd(6);
            p_pad_ratio_y->SetGrid();
            auto* p_mg_ratio_y = new TMultiGraph();
            p_mg_ratio_y->SetTitle("Cross-Mode Integral Ratios vs y_{0};y_{0} [mm];Total Integral Ratio");
            auto* p_graph_xbet_y = make_graph(arr_scan_y[0], [](const ScanRow& row) { return row.ratio_xbet; }, kRed + 1);
            auto* p_graph_ycen_y = make_graph(arr_scan_y[0], [](const ScanRow& row) { return row.ratio_ycen; }, kGreen + 2);
            p_mg_ratio_y->Add(p_graph_xbet_y, "L");
            p_mg_ratio_y->Add(p_graph_ycen_y, "L");
            p_mg_ratio_y->Draw("A");
            auto* p_leg_ratio_y = new TLegend(0.55, 0.75, 0.88, 0.88);
            p_leg_ratio_y->SetBorderSize(0);
            p_leg_ratio_y->SetFillStyle(0);
            p_leg_ratio_y->AddEntry(p_graph_xbet_y, "X_between / X_center", "l");
            p_leg_ratio_y->AddEntry(p_graph_ycen_y, "Y_center / X_center", "l");
            p_leg_ratio_y->Draw();
        }
        dir_plots->cd();
        c_ratio_vs_xy.Write();
    }

    // 3. 波形形状画布
    {
        TCanvas c_shape_vs_xy("c_shape_vs_xy", "Waveform Shape Features vs x0 and y0", 1500, 900);
        c_shape_vs_xy.Divide(3, 2);
        draw_three_mode_panel(c_shape_vs_xy.cd(1), arr_scan_x, [](const ScanRow& row) { return 100. * row.shape_diff; },
                              "Pure Shape Diff vs x_{0}", "x_{0} [mm]", "||#hat{a}(x) - #hat{a}_{global}|| / ||#hat{a}_{global}|| [%]");
        draw_three_mode_panel(c_shape_vs_xy.cd(2), arr_scan_x, [](const ScanRow& row) { return row.p_over_i; },
                              "Peak / Integral vs x_{0}", "x_{0} [mm]", "P / I [ns^{-1}]");
        draw_three_mode_panel(c_shape_vs_xy.cd(3), arr_scan_x, [](const ScanRow& row) { return row.t_mean; },
                              "Waveform Mean Time vs x_{0}", "x_{0} [mm]", "<t> [ns]");
        draw_three_mode_panel(c_shape_vs_xy.cd(4), arr_scan_y, [](const ScanRow& row) { return 100. * row.shape_diff; },
                              "Pure Shape Diff vs y_{0}", "y_{0} [mm]", "||#hat{a}(y) - #hat{a}_{global}|| / ||#hat{a}_{global}|| [%]");
        draw_three_mode_panel(c_shape_vs_xy.cd(5), arr_scan_y, [](const ScanRow& row) { return row.p_over_i; },
                              "Peak / Integral vs y_{0}", "y_{0} [mm]", "P / I [ns^{-1}]");
        draw_three_mode_panel(c_shape_vs_xy.cd(6), arr_scan_y, [](const ScanRow& row) { return row.t_mean; },
                              "Waveform Mean Time vs y_{0}", "y_{0} [mm]", "<t> [ns]");
        dir_plots->cd();
        c_shape_vs_xy.Write();
    }

    // 4. 模板 SVD 系数画布
    {
        TCanvas c_svd_vs_xy("c_svd_vs_xy", "Template SVD Coefficients vs x0 and y0", 1500, 900);
        c_svd_vs_xy.Divide(3, 2);
        const char* k_mode_names[kModes] = {"X_center", "X_between", "Y_center"};
        const int k_component_colors[3] = {kBlue + 1, kRed + 1, kGreen + 2};
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            auto* p_pad_x = c_svd_vs_xy.cd(i_mode + 1);
            p_pad_x->SetGrid();
            auto* p_mg_x = new TMultiGraph();
            p_mg_x->SetTitle(Form("%s SVD Coeffs vs x_{0};x_{0} [mm];Template SVD coeff", k_mode_names[i_mode]));
            auto* p_leg_x = new TLegend(0.72, 0.72, 0.88, 0.88);
            p_leg_x->SetBorderSize(0);
            p_leg_x->SetFillStyle(0);
            for (int i_comp = 0; i_comp < 3; ++i_comp) {
                auto* p_graph = make_graph(arr_scan_x[i_mode], [i_comp](const ScanRow& row) { return row.svd_c[i_comp]; }, k_component_colors[i_comp]);
                p_mg_x->Add(p_graph, "L");
                p_leg_x->AddEntry(p_graph, Form("c_{%d}", i_comp + 1), "l");
            }
            p_mg_x->Draw("A");
            p_leg_x->Draw();

            auto* p_pad_y = c_svd_vs_xy.cd(i_mode + 4);
            p_pad_y->SetGrid();
            auto* p_mg_y = new TMultiGraph();
            p_mg_y->SetTitle(Form("%s SVD Coeffs vs y_{0};y_{0} [mm];Template SVD coeff", k_mode_names[i_mode]));
            auto* p_leg_y = new TLegend(0.72, 0.72, 0.88, 0.88);
            p_leg_y->SetBorderSize(0);
            p_leg_y->SetFillStyle(0);
            for (int i_comp = 0; i_comp < 3; ++i_comp) {
                auto* p_graph = make_graph(arr_scan_y[i_mode], [i_comp](const ScanRow& row) { return row.svd_c[i_comp]; }, k_component_colors[i_comp]);
                p_mg_y->Add(p_graph, "L");
                p_leg_y->AddEntry(p_graph, Form("c_{%d}", i_comp + 1), "l");
            }
            p_mg_y->Draw("A");
            p_leg_y->Draw();
        }
        dir_plots->cd();
        c_svd_vs_xy.Write();
    }

    // 5. 10x10 二维幅值与形状图
    {
        const double xmin = p_xmin->GetVal(), xmax = p_xmax->GetVal();
        const double ymin = p_ymin->GetVal(), ymax = p_ymax->GetVal();
        const char* k_mode_names[kModes] = {"X_center", "X_between", "Y_center"};
        std::array<TH2D*, kModes> arr_h_amp{}, arr_h_shape{};
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            arr_h_amp[i_mode] = new TH2D(Form("h2_amp_m%d", i_mode),
                                         Form("%s Relative Amplitude [%%];x_{0} [mm];y_{0} [mm]", k_mode_names[i_mode]),
                                         10, xmin, xmax, 10, ymin, ymax);
            arr_h_shape[i_mode] = new TH2D(Form("h2_shape_m%d", i_mode),
                                           Form("%s Pure Shape Diff [%%];x_{0} [mm];y_{0} [mm]", k_mode_names[i_mode]),
                                           10, xmin, xmax, 10, ymin, ymax);
        }
        int grid_mode = 0, region_x = 0, region_y = 0;
        double amp_rel = 0., shape_diff = 0.;
        t_grid->SetBranchAddress("mode", &grid_mode);
        t_grid->SetBranchAddress("ix", &region_x);
        t_grid->SetBranchAddress("iy", &region_y);
        t_grid->SetBranchAddress("amp_rel", &amp_rel);
        t_grid->SetBranchAddress("shape_diff", &shape_diff);
        for (Long64_t i_entry = 0; i_entry < t_grid->GetEntries(); ++i_entry) {
            if (t_grid->GetEntry(i_entry) <= 0)
                throw std::runtime_error("读取 grid_2d 失败");
            if (grid_mode >= 0 && grid_mode < kModes) {
                arr_h_amp[grid_mode]->SetBinContent(region_x + 1, region_y + 1, 100. * amp_rel);
                arr_h_shape[grid_mode]->SetBinContent(region_x + 1, region_y + 1, 100. * shape_diff);
            }
        }
        t_grid->ResetBranchAddresses();

        TCanvas c_grid_2d_amp_shape("c_grid_2d_amp_shape", "2D 10x10 Amplitude & Pure Shape Diff", 1500, 900);
        c_grid_2d_amp_shape.Divide(3, 2);
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            auto* p_pad_amp = c_grid_2d_amp_shape.cd(i_mode + 1);
            p_pad_amp->SetRightMargin(0.14);
            arr_h_amp[i_mode]->Draw("COLZ");
            auto* p_pad_shape = c_grid_2d_amp_shape.cd(i_mode + 4);
            p_pad_shape->SetRightMargin(0.14);
            arr_h_shape[i_mode]->Draw("COLZ");
        }
        dir_plots->cd();
        c_grid_2d_amp_shape.Write();
    }

    file_out.cd();
    TNamed("solve_status", "success").Write();
    TNamed("summary_file", summary_file).Write();
    file_out.Close();
    std::cout << "[library_xy_plot] wrote canvases to " << output_file << "\n";
}
