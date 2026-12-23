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

constexpr int kChannels = 8;
constexpr int kModes = 3;
constexpr const char* kChannelNames[kChannels] = {
    "X_cen L", "X_cen C", "X_cen R",
    "X_bet L", "X_bet R",
    "Y_cen L", "Y_cen C", "Y_cen R"
};
constexpr const char* kModeNames[kModes] = {"X_center", "X_between", "Y_center"};
constexpr int kModeFirst[kModes] = {0, 3, 5};
constexpr int kModeCount[kModes] = {3, 2, 3};

struct StripScanRow {
    int channel = 0;
    double coord = 0.;
    double tpl_i = 0.;
    double tpl_p = 0.;
    double tpl_min = 0.;
    double tpl_bipolar = 0.;
    double shape_diff = 0.;
    double cos_center = 0.;
    double frac_mode_i = 0.;
    double ratio_to_center_i = 0.;
    double t_mean = 0.;
};

std::array<std::vector<StripScanRow>, kChannels> read_strip_scan(TTree* tree) {
    std::array<std::vector<StripScanRow>, kChannels> arr_rows;
    StripScanRow row;
    tree->SetBranchAddress("channel", &row.channel);
    tree->SetBranchAddress("coord_center_mm", &row.coord);
    tree->SetBranchAddress("tpl_unit_i", &row.tpl_i);
    tree->SetBranchAddress("tpl_unit_p", &row.tpl_p);
    tree->SetBranchAddress("tpl_unit_min", &row.tpl_min);
    tree->SetBranchAddress("tpl_bipolar", &row.tpl_bipolar);
    tree->SetBranchAddress("shape_diff_l2", &row.shape_diff);
    tree->SetBranchAddress("cos_to_center_strip", &row.cos_center);
    tree->SetBranchAddress("frac_mode_i_mean", &row.frac_mode_i);
    tree->SetBranchAddress("ratio_to_center_i_mean", &row.ratio_to_center_i);
    tree->SetBranchAddress("tpl_t_mean", &row.t_mean);
    for (Long64_t i_entry = 0; i_entry < tree->GetEntries(); ++i_entry) {
        if (tree->GetEntry(i_entry) <= 0)
            throw std::runtime_error("读取单条扫描树失败");
        if (row.channel >= 0 && row.channel < kChannels)
            arr_rows[row.channel].push_back(row);
    }
    tree->ResetBranchAddresses();
    return arr_rows;
}

void draw_mode_strips(TVirtualPad* pad, const std::array<std::vector<StripScanRow>, kChannels>& arr_rows,
                      int i_mode, std::function<double(const StripScanRow&)> getter,
                      const char* title, const char* x_title, const char* y_title) {
    pad->cd();
    pad->SetGrid();
    const int k_colors[3] = {kBlue + 1, kBlack, kRed + 1};
    auto* p_multigraph = new TMultiGraph();
    p_multigraph->SetTitle(Form("%s;%s;%s", title, x_title, y_title));
    auto* p_legend = new TLegend(0.66, 0.72, 0.89, 0.89);
    p_legend->SetBorderSize(0);
    p_legend->SetFillStyle(0);
    const int first_channel = kModeFirst[i_mode];
    const int n_strips = kModeCount[i_mode];
    for (int i_strip = 0; i_strip < n_strips; ++i_strip) {
        const int channel = first_channel + i_strip;
        const auto& vec_rows = arr_rows[channel];
        auto* p_graph = new TGraph(static_cast<int>(vec_rows.size()));
        for (int i_point = 0; i_point < static_cast<int>(vec_rows.size()); ++i_point)
            p_graph->SetPoint(i_point, vec_rows[i_point].coord, getter(vec_rows[i_point]));
        const int color = (n_strips == 2) ? (i_strip == 0 ? kBlue + 1 : kRed + 1) : k_colors[i_strip];
        p_graph->SetLineColor(color);
        p_graph->SetLineWidth(2);
        p_multigraph->Add(p_graph, "L");
        p_legend->AddEntry(p_graph, kChannelNames[channel], "l");
    }
    p_multigraph->Draw("A");
    p_legend->Draw();
}

}  // namespace

// 读取 strip_xy_100bin_summary.root，生成 8 路单条幅值、比值、双极性、形状及 10x10 二维总画布。
void garfield_library_strip_xy_plot_AIinit(
    const char* summary_file = "result/sim/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/xy_features/strip_xy_100bin_summary.root",
    const char* output_file = "result/sim/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/xy_features/strip_xy_100bin_plots.root") {
    gStyle->SetOptStat(0);

    TFile file_in(summary_file, "READ");
    if (file_in.IsZombie())
        throw std::runtime_error(std::string("无法打开汇总文件：") + summary_file);
    const auto* named_status = file_in.Get<TNamed>("data/solve_status");
    auto* t_scan_x = file_in.Get<TTree>("data/strip_scan_x");
    auto* t_scan_y = file_in.Get<TTree>("data/strip_scan_y");
    auto* t_grid = file_in.Get<TTree>("data/strip_grid_2d");
    const auto* p_xmin = file_in.Get<TParameter<double>>("data/xmin_mm");
    const auto* p_xmax = file_in.Get<TParameter<double>>("data/xmax_mm");
    const auto* p_ymin = file_in.Get<TParameter<double>>("data/ymin_mm");
    const auto* p_ymax = file_in.Get<TParameter<double>>("data/ymax_mm");
    if (!named_status || TString(named_status->GetTitle()) != "success" || !t_scan_x || !t_scan_y || !t_grid ||
        !p_xmin || !p_xmax || !p_ymin || !p_ymax)
        throw std::runtime_error("汇总文件缺少必要数据树或 solve_status");

    const auto arr_scan_x = read_strip_scan(t_scan_x);
    const auto arr_scan_y = read_strip_scan(t_scan_y);

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie())
        throw std::runtime_error(std::string("无法创建输出文件：") + output_file);
    auto* dir_plots = file_out.mkdir("plots");
    dir_plots->cd();

    // 1. 8 路单条单位电子积分 vs x0 / y0
    {
        TCanvas c_amp_vs_xy("c_strip_amp_vs_xy", "Per-Strip Unit-ne Integral vs x0 and y0", 1500, 900);
        c_amp_vs_xy.Divide(3, 2);
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            draw_mode_strips(c_amp_vs_xy.cd(i_mode + 1), arr_scan_x, i_mode, [](const StripScanRow& row) { return row.tpl_i; },
                             Form("%s Strip I/n_{e} vs x_{0}", kModeNames[i_mode]), "x_{0} [mm]", "Strip I / n_{e}");
            draw_mode_strips(c_amp_vs_xy.cd(i_mode + 4), arr_scan_y, i_mode, [](const StripScanRow& row) { return row.tpl_i; },
                             Form("%s Strip I/n_{e} vs y_{0}", kModeNames[i_mode]), "y_{0} [mm]", "Strip I / n_{e}");
        }
        dir_plots->cd();
        c_amp_vs_xy.Write();
    }

    // 2. 8 路单条占模式总积分份额 vs x0 / y0
    {
        TCanvas c_ratio_vs_xy("c_strip_ratio_vs_xy", "Per-Strip Mode Integral Fraction vs x0 and y0", 1500, 900);
        c_ratio_vs_xy.Divide(3, 2);
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            draw_mode_strips(c_ratio_vs_xy.cd(i_mode + 1), arr_scan_x, i_mode, [](const StripScanRow& row) { return row.frac_mode_i; },
                             Form("%s I_{strip}/I_{mode} vs x_{0}", kModeNames[i_mode]), "x_{0} [mm]", "I_{strip} / I_{mode}");
            draw_mode_strips(c_ratio_vs_xy.cd(i_mode + 4), arr_scan_y, i_mode, [](const StripScanRow& row) { return row.frac_mode_i; },
                             Form("%s I_{strip}/I_{mode} vs y_{0}", kModeNames[i_mode]), "y_{0} [mm]", "I_{strip} / I_{mode}");
        }
        dir_plots->cd();
        c_ratio_vs_xy.Write();
    }

    // 3. 8 路单条纯形状差 (L2) vs x0 / y0
    {
        TCanvas c_shape_vs_xy("c_strip_shape_vs_xy", "Per-Strip Pure Shape Diff (L2) vs x0 and y0", 1500, 900);
        c_shape_vs_xy.Divide(3, 2);
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            draw_mode_strips(c_shape_vs_xy.cd(i_mode + 1), arr_scan_x, i_mode, [](const StripScanRow& row) { return row.shape_diff; },
                             Form("%s Strip Pure Shape Diff vs x_{0}", kModeNames[i_mode]), "x_{0} [mm]", "||#hat{a}_{c}(x)-#hat{a}_{c,glob}||_{2}");
            draw_mode_strips(c_shape_vs_xy.cd(i_mode + 4), arr_scan_y, i_mode, [](const StripScanRow& row) { return row.shape_diff; },
                             Form("%s Strip Pure Shape Diff vs y_{0}", kModeNames[i_mode]), "y_{0} [mm]", "||#hat{a}_{c}(y)-#hat{a}_{c,glob}||_{2}");
        }
        dir_plots->cd();
        c_shape_vs_xy.Write();
    }

    // 4. 8 路单条与中心条形状余弦 & 双极性下冲比 vs x0 / y0
    {
        TCanvas c_cos_bipolar_vs_xy("c_strip_cos_bipolar_vs_xy", "Per-Strip Cosine to Center Strip & Bipolar Ratio vs y0", 1500, 900);
        c_cos_bipolar_vs_xy.Divide(3, 2);
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            draw_mode_strips(c_cos_bipolar_vs_xy.cd(i_mode + 1), arr_scan_y, i_mode, [](const StripScanRow& row) { return row.cos_center; },
                             Form("%s Cos(#hat{a}_{strip}, #hat{a}_{center}) vs y_{0}", kModeNames[i_mode]), "y_{0} [mm]", "Cosine");
            draw_mode_strips(c_cos_bipolar_vs_xy.cd(i_mode + 4), arr_scan_y, i_mode, [](const StripScanRow& row) { return row.tpl_bipolar; },
                             Form("%s Bipolar |min|/max vs y_{0}", kModeNames[i_mode]), "y_{0} [mm]", "|min| / max");
        }
        dir_plots->cd();
        c_cos_bipolar_vs_xy.Write();
    }

    // 5. 8 路单条 10x10 二维幅值与纯形状差图
    {
        const double xmin = p_xmin->GetVal(), xmax = p_xmax->GetVal();
        const double ymin = p_ymin->GetVal(), ymax = p_ymax->GetVal();
        std::array<TH2D*, kChannels> arr_h_integral{}, arr_h_shape{};
        for (int channel = 0; channel < kChannels; ++channel) {
            arr_h_integral[channel] = new TH2D(Form("h2_strip_i_c%d", channel),
                                               Form("%s Unit-ne Integral;x_{0} [mm];y_{0} [mm]", kChannelNames[channel]),
                                               10, xmin, xmax, 10, ymin, ymax);
            arr_h_shape[channel] = new TH2D(Form("h2_strip_shape_c%d", channel),
                                            Form("%s Pure Shape Diff (L2);x_{0} [mm];y_{0} [mm]", kChannelNames[channel]),
                                            10, xmin, xmax, 10, ymin, ymax);
        }
        int grid_channel = 0, region_x = 0, region_y = 0;
        double integral = 0., shape_diff = 0.;
        t_grid->SetBranchAddress("channel", &grid_channel);
        t_grid->SetBranchAddress("ix", &region_x);
        t_grid->SetBranchAddress("iy", &region_y);
        t_grid->SetBranchAddress("tpl_unit_i", &integral);
        t_grid->SetBranchAddress("shape_diff_l2", &shape_diff);
        for (Long64_t i_entry = 0; i_entry < t_grid->GetEntries(); ++i_entry) {
            if (t_grid->GetEntry(i_entry) <= 0)
                throw std::runtime_error("读取 strip_grid_2d 失败");
            if (grid_channel >= 0 && grid_channel < kChannels) {
                arr_h_integral[grid_channel]->SetBinContent(region_x + 1, region_y + 1, integral);
                arr_h_shape[grid_channel]->SetBinContent(region_x + 1, region_y + 1, shape_diff);
            }
        }
        t_grid->ResetBranchAddresses();

        TCanvas c_strip_grid2d_amp("c_strip_grid2d_amp", "8 Strips 10x10 Unit-ne Integral", 1600, 800);
        c_strip_grid2d_amp.Divide(4, 2);
        for (int channel = 0; channel < kChannels; ++channel) {
            auto* pad = c_strip_grid2d_amp.cd(channel + 1);
            pad->SetRightMargin(0.15);
            arr_h_integral[channel]->Draw("COLZ");
        }
        dir_plots->cd();
        c_strip_grid2d_amp.Write();

        TCanvas c_strip_grid2d_shape("c_strip_grid2d_shape", "8 Strips 10x10 Pure Shape Diff (L2)", 1600, 800);
        c_strip_grid2d_shape.Divide(4, 2);
        for (int channel = 0; channel < kChannels; ++channel) {
            auto* pad = c_strip_grid2d_shape.cd(channel + 1);
            pad->SetRightMargin(0.15);
            arr_h_shape[channel]->Draw("COLZ");
        }
        dir_plots->cd();
        c_strip_grid2d_shape.Write();
    }

    file_out.cd();
    TNamed("solve_status", "success").Write();
    TNamed("summary_file", summary_file).Write();
    file_out.Close();
    std::cout << "[library_strip_xy_plot] wrote canvases to " << output_file << "\n";
}
