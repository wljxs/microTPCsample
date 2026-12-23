#include "../../../analysis/sim/public/RootPlotUtils.h"
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TMultiGraph.h>
#include <TSystem.h>
#include <TString.h>
#include <TNamed.h>
#include <map>

namespace {
struct ChargeIncidencePoint {
    int direction = 0, method = 0, layer = 0, i_correction = 0, i_incidence = 0, gaussian_status = -1;
    double sample_dt = 0., tau = 0.;
    double values[5]{}, errors[5]{}; // bias、SD、RMSE、Gaussian mean/sigma，单位电子数。
};
} // namespace

// 研究目的：固定成形时间，按采样间隔比较两种入射及训练均值扣除前后的独立验证结果。
// 输入为garfield_charge_mean_comparison的summary，只含normal和inclined_x20_y20两种入射。
// 每个条件使用前半训练、后半独立验证；模板、ADC噪声和种子相同，仅比较入射条件和扣均值开关。
// 固定tau和重建方法，以实际采样间隔为横轴；不重建电荷、不重新高斯拟合。
void garfield_comparison_test(const char* paired_file, const char* output_file) {
    // ===== 1. 读取两种入射的成对绝对残差统计 =====
    TFile file_input(paired_file, "READ");
    auto* t_summary = file_input.Get<TTree>("summary");
    if (file_input.IsZombie() || !t_summary)
        throw std::runtime_error("Cannot read paired charge summary");
    ChargeIncidencePoint point;
    std::string* source_input_file = nullptr;
    t_summary->SetBranchAddress("input_file", &source_input_file);
    t_summary->SetBranchAddress("direction", &point.direction);
    t_summary->SetBranchAddress("method", &point.method);
    t_summary->SetBranchAddress("layer", &point.layer);
    t_summary->SetBranchAddress("correction", &point.i_correction);
    t_summary->SetBranchAddress("sample_dt_ns", &point.sample_dt);
    t_summary->SetBranchAddress("tau_ns", &point.tau);
    t_summary->SetBranchAddress("bias_ne", &point.values[0]);
    t_summary->SetBranchAddress("std_ne", &point.values[1]);
    t_summary->SetBranchAddress("rmse_ne", &point.values[2]);
    t_summary->SetBranchAddress("gaussian_mean_ne", &point.values[3]);
    t_summary->SetBranchAddress("gaussian_sigma_ne", &point.values[4]);
    t_summary->SetBranchAddress("gaussian_mean_error_ne", &point.errors[3]);
    t_summary->SetBranchAddress("gaussian_sigma_error_ne", &point.errors[4]);
    t_summary->SetBranchAddress("gaussian_status", &point.gaussian_status);
    std::map<double, std::vector<ChargeIncidencePoint>> groups_by_tau;
    for (Long64_t i_row = 0; i_row < t_summary->GetEntries(); ++i_row) {
        t_summary->GetEntry(i_row);
        const std::string path_parent = gSystem->DirName(source_input_file->c_str());
        point.i_incidence = std::string(gSystem->BaseName(path_parent.c_str())) == "normal" ? 0 : 1;
        groups_by_tau[point.tau].push_back(point);
    }
    t_summary->ResetBranchAddresses();
    delete source_input_file;

    // ===== 2. 每种方法独立成图，叠加两种入射和扣均值前后 =====
    TFile file_output(output_file, "RECREATE");
    if (file_output.IsZombie())
        throw std::runtime_error("Cannot create incidence comparison output");
    const char* methods[]{"GLS_signed", "GLS_clipped", "NNLS"};
    const char* metrics[]{"bias", "std", "rmse", "gaussian_mean", "gaussian_sigma"};
    const char* incidences[]{"Normal", "X20/Y20 deg"};
    const int colors[]{kBlack, kBlue + 1};
    for (auto& tau_group : groups_by_tau) {
        auto& vec_points = tau_group.second;
        std::stable_sort(vec_points.begin(), vec_points.end(), [](const ChargeIncidencePoint& saved_a, const ChargeIncidencePoint& saved_b) {
            return saved_a.sample_dt < saved_b.sample_dt;
        });
        auto* dir_tau = file_output.mkdir(Form("tau%gns", tau_group.first));
        dir_tau->cd();
        for (int i_dir = 0; i_dir < 2; ++i_dir)
            for (int i_method = 0; i_method < 3; ++i_method)
                for (int i_metric = 0; i_metric < 5; ++i_metric) {
                    TCanvas c_comparison(Form("%s_%s_%c", methods[i_method], metrics[i_metric], 'X' + i_dir),
                                   Form("Central-strip response, tau=%g ns, %s", tau_group.first, methods[i_method]), 1500, 850);
                    c_comparison.Divide(3, 2);
                    double value_low = std::numeric_limits<double>::infinity(), value_high = -value_low;
                    for (const auto& saved_point : vec_points) {
                        if (saved_point.direction != i_dir || saved_point.method != i_method || saved_point.layer < 0 ||
                            (i_metric >= 3 && saved_point.gaussian_status != 0) || !std::isfinite(saved_point.values[i_metric])) continue;
                        value_low = std::min(value_low, saved_point.values[i_metric] - saved_point.errors[i_metric]);
                        value_high = std::max(value_high, saved_point.values[i_metric] + saved_point.errors[i_metric]);
                    }
                    for (int i_panel = 0; i_panel < 6; ++i_panel) {
                        c_comparison.cd(i_panel + 1);
                        auto* g_multi = new TMultiGraph;
                        auto* legend_curves = new TLegend(.42, .7, .9, .9);
                        legend_curves->SetBorderSize(0);
                        legend_curves->SetFillStyle(0);
                        legend_curves->SetTextSize(.029);
                        for (int i_incidence = 0; i_incidence < 2; ++i_incidence)
                            for (int i_correction = 0; i_correction < 2; ++i_correction) {
                                auto* g_curve = new TGraphErrors;
                                g_curve->SetName(Form("incidence%d_correction%d", i_incidence, i_correction));
                                g_curve->SetLineColor(colors[i_incidence]);
                                g_curve->SetMarkerColor(colors[i_incidence]);
                                g_curve->SetLineStyle(i_correction ? 1 : 2);
                                g_curve->SetMarkerStyle(i_correction ? 20 : 24);
                                for (const auto& saved_point : vec_points) {
                                    if (saved_point.direction != i_dir || saved_point.method != i_method || saved_point.layer != (i_panel == 5 ? -1 : i_panel) ||
                                        saved_point.i_incidence != i_incidence || saved_point.i_correction != i_correction) continue;
                                    if (i_metric >= 3 && saved_point.gaussian_status != 0)
                                        continue;
                                    if (!std::isfinite(saved_point.values[i_metric]))
                                        continue;
                                    const int i_point = g_curve->GetN();
                                    g_curve->SetPoint(i_point, saved_point.sample_dt, saved_point.values[i_metric]);
                                    g_curve->SetPointError(i_point, 0., saved_point.errors[i_metric]);
                                }
                                if (!g_curve->GetN()) {
                                    delete g_curve;
                                    continue;
                                }
                                g_multi->Add(g_curve, "LP");
                                legend_curves->AddEntry(g_curve, Form("%s / %s", incidences[i_incidence], i_correction ? "corrected" : "original"), "lp");
                            }
                        const std::string layer_label = i_panel == 5 ? "total" : "layer " + std::to_string(i_panel);
                        g_multi->SetTitle(Form("%c %s: %s;Sampling interval [ns];%s [electrons]", 'X' + i_dir,
                                             layer_label.c_str(), metrics[i_metric], metrics[i_metric]));
                        if (g_multi->GetListOfGraphs() && g_multi->GetListOfGraphs()->GetSize()) {
                            g_multi->Draw("A");
                            // 五个物理层共用纵轴，总电荷单独取范围。
                            if (i_panel < 5 && std::isfinite(value_low) && std::isfinite(value_high)) {
                                const double value_span = std::max(value_high - value_low, std::max(.01, .2 * std::abs(value_high)));
                                g_multi->SetMinimum(i_metric == 1 || i_metric == 2 || i_metric == 4 ? std::max(0., value_low - .15 * value_span) : value_low - .15 * value_span);
                                g_multi->SetMaximum(value_high + .65 * value_span);
                            }
                            legend_curves->Draw();
                        } else {
                            delete g_multi;
                            delete legend_curves;
                        }
                    }
                    c_comparison.Write();
                }
    }
    file_output.cd();
    TNamed("source_file", paired_file).Write();
    TNamed("definition", "Stored strip waveforms reconstructed separately using central-strip unit response, then summed; same electronics/noise seeds; black normal, blue X20/Y20; dashed original, solid training mean subtracted; five layers plus total; source summary stores statistics").Write();
    file_output.Close();
}
