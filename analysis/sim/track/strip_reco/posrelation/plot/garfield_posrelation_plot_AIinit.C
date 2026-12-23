// 位置相关逐条重建统一绘图入口：读取 comparison.root，绘制各方法跨角度的位置与电荷分辨对比图，
// 输出 plots.root 及 PDF/PNG。
//
// 运行：
//   root -l -b -q 'analysis/sim/track/strip_reco/posrelation/plot/garfield_posrelation_plot_AIinit.C+("result/sim/microtpc/posrelation/comparison.root")'

#include "../data/PosRelationUtils_AIinit.h"

#include <TAxis.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TMultiGraph.h>

void garfield_posrelation_plot_AIinit(
    const char* comparison_file = "result/sim/microtpc/posrelation/comparison.root",
    const char* output_dir = "") {
    using namespace PosRelation;

    apply_plot_style();
    TFile file_in(comparison_file, "READ");
    auto* t_metrics = file_in.Get<TTree>("metrics");
    if (file_in.IsZombie() || !t_metrics)
        throw std::runtime_error(std::string("Invalid comparison file: ") + comparison_file);

    std::string* name_method = nullptr;
    std::string* name_quantity = nullptr;
    int angle = 0, axis = 0;
    double bias = 0, sd = 0, rmse = 0, core_sigma = 0, core_se = 0;
    t_metrics->SetBranchAddress("method", &name_method);
    t_metrics->SetBranchAddress("quantity", &name_quantity);
    t_metrics->SetBranchAddress("angle_deg", &angle);
    t_metrics->SetBranchAddress("axis", &axis);
    t_metrics->SetBranchAddress("bias", &bias);
    t_metrics->SetBranchAddress("sd", &sd);
    t_metrics->SetBranchAddress("rmse", &rmse);
    t_metrics->SetBranchAddress("core_sigma", &core_sigma);
    t_metrics->SetBranchAddress("core_se", &core_se);

    struct Point {
        int angle;
        double bias, sd, rmse, core_sigma, core_se;
    };
    // key: (quantity, axis, method) -> points
    std::map<std::tuple<std::string, int, std::string>, std::vector<Point>> map_series;
    for (Long64_t i_entry = 0; i_entry < t_metrics->GetEntries(); ++i_entry) {
        t_metrics->GetEntry(i_entry);
        map_series[{*name_quantity, axis, *name_method}].push_back({angle, bias, sd, rmse, core_sigma, core_se});
    }

    const TString out_dir = (output_dir && *output_dir)
                                ? TString(output_dir)
                                : TString(gSystem->DirName(comparison_file));
    gSystem->mkdir(out_dir.Data(), true);
    TFile file_out(TString::Format("%s/plots.root", out_dir.Data()), "RECREATE");

    const int colors[] = {kBlue + 1, kRed + 1, kGreen + 2, kOrange + 7, kMagenta + 1, kBlack};
    const int markers[] = {20, 21, 22, 23, 24, 25};

    for (const std::string& quantity : {"pos_um", "charge_rel_pct"}) {
        TCanvas c_quantity(("c_" + quantity).c_str(), quantity.c_str(), 1200, 520);
        c_quantity.Divide(2, 1);
        for (int i_axis = 0; i_axis < kAxes; ++i_axis) {
            c_quantity.cd(i_axis + 1);
            gPad->SetLeftMargin(0.14);
            gPad->SetRightMargin(0.05);
            auto* g_multi = new TMultiGraph();
            auto* legend = new TLegend(0.55, 0.70, 0.92, 0.89);
            size_t i_series = 0;
            for (auto& kv : map_series) {
                if (std::get<0>(kv.first) != quantity || std::get<1>(kv.first) != i_axis) continue;
                auto vec_points = kv.second;
                std::sort(vec_points.begin(), vec_points.end(),
                          [](const Point& p_a, const Point& p_b) { return p_a.angle < p_b.angle; });
                auto* g_series = new TGraphErrors(static_cast<int>(vec_points.size()));
                for (size_t i_point = 0; i_point < vec_points.size(); ++i_point) {
                    const double y_val =
                        (quantity == "pos_um" && vec_points[i_point].core_sigma > 0.0) ? vec_points[i_point].core_sigma
                                                                                       : vec_points[i_point].sd;
                    const double y_err =
                        (quantity == "pos_um" && vec_points[i_point].core_sigma > 0.0) ? vec_points[i_point].core_se
                                                                                       : 0.0;
                    g_series->SetPoint(static_cast<int>(i_point), vec_points[i_point].angle, y_val);
                    g_series->SetPointError(static_cast<int>(i_point), 0.0, y_err);
                }
                g_series->SetLineColor(colors[i_series % 6]);
                g_series->SetMarkerColor(colors[i_series % 6]);
                g_series->SetMarkerStyle(markers[i_series % 6]);
                g_series->SetLineWidth(2);
                g_multi->Add(g_series, "LP");
                legend->AddEntry(g_series, std::get<2>(kv.first).c_str(), "lp");
                ++i_series;
            }
            const std::string y_title = (quantity == "pos_um") ? "Core #sigma (#mum)" : "Charge rel. residual SD (%)";
            g_multi->SetTitle(Form("%c axis;Y incident angle (#circ);%s", i_axis == 0 ? 'X' : 'Y', y_title.c_str()));
            g_multi->Draw("A");
            legend->Draw();
        }
        c_quantity.Write();
        c_quantity.SaveAs(TString::Format("%s/summary_%s.pdf", out_dir.Data(), quantity.c_str()));
        c_quantity.SaveAs(TString::Format("%s/summary_%s.png", out_dir.Data(), quantity.c_str()));
    }

    file_out.Close();
    std::cout << "[garfield_posrelation_plot_AIinit] wrote plots to " << out_dir.Data() << std::endl;
}
