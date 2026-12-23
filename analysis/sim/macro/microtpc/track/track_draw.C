#include <Rtypes.h>
// clang-format off
R__LOAD_LIBRARY(analysis/sim/beamlib/build/libBeamAnalysisLib.so)
// clang-format on
// 读取层位置和径迹；只做残差统计与绘图，不重新求电荷或拟合径迹。
#include "../../../pubilc/RootPlotUtils.h"
#include "../../../beamlib/include/Event/DataModel.h"
#include <TF1.h>
#include "TrackResolution_AIinit.h"
#include <TH1D.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TString.h>
#include <limits>
#include <vector>

namespace {
constexpr double kMmToUm = 1000.; // mm 转为 μm。

using track_plot::measure_resolution;
using track_plot::Resolution;
} // namespace

void track_draw(const char* analysis_file) {
    // ===== 1. 读取分析结果和方法定义 =====
    TFile file_in(analysis_file, "READ");
    auto* t_clusters = file_in.Get<TTree>("clusters");
    auto* t_tracks = file_in.Get<TTree>("tracks");
    auto* vec_layer_z = file_in.Get<TVectorD>("layer_z_mm");
    if (file_in.IsZombie() || !t_clusters || !t_tracks || !vec_layer_z)
        throw std::runtime_error("Missing simple microTPC analysis data");
    const char* method_keys[]{"GLS_signed", "GLS_clipped", "NNLS", "avalanche_centroid"};
    auto* param_method_count = file_in.Get<TParameter<int>>("n_methods");
    const int n_methods = param_method_count ? param_method_count->GetVal() : 3;
    const char* method_labels[]{"GLS signed", "GLS clipped", "NNLS", "Avalanche centroid"};
    bool is_avalanche_skipped[2]{};
    for (int i_dir = 0; i_dir < 2; ++i_dir)
        if (auto* skipped = file_in.Get<TParameter<int>>(Form("avalanche_centroid_skipped_%d", i_dir)))
            is_avalanche_skipped[i_dir] = skipped->GetVal();
    const char* fit_labels[]{"GLS", "L/Q"};
    const int colors[]{kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 2};
    // vec_layer_res：[方向][电荷方法][层]，单位 um。
    // vec_track_res：[方向][电荷方法][拟合方法][位置/角度]，单位分别为 um/deg。
    std::vector<double> vec_layer_res[2][4][5], vec_track_res[2][4][2][2];
    int direction = 0, method = 0, fit = 0, quantity = 0;

    // ===== 2. 收集验证事件的层残差和径迹残差 =====
    // 层残差扣除训练偏差；训练事件不参与绘图统计。
    ClusterResidual* cluster_result = nullptr;
    t_clusters->SetBranchAddress("method", &method);
    t_clusters->SetBranchAddress("result", &cluster_result);
    for (Long64_t i_evt = 0; i_evt < t_clusters->GetEntries(); ++i_evt) {
        t_clusters->GetEntry(i_evt);
        if (cluster_result->calibration)
            continue;
        auto* vec_bias = file_in.Get<TVectorD>(Form("position_bias_%d_%d", cluster_result->type, method));
        for (int i_layer = 0; i_layer < vec_layer_z->GetNrows(); ++i_layer)
            if (std::isfinite(cluster_result->residual[i_layer]) && std::isfinite((*vec_bias)(i_layer)))
                vec_layer_res[cluster_result->type][method][i_layer].push_back((cluster_result->residual[i_layer] - (*vec_bias)(i_layer)) * kMmToUm);
    }
    t_clusters->ResetBranchAddresses();
    delete cluster_result;

    // 径迹残差已在分析阶段计算，这里只读取和转换单位。
    double microtpc_pos_res = 0., angle_res = 0.;
    t_tracks->SetBranchAddress("direction", &direction);
    t_tracks->SetBranchAddress("method", &method);
    t_tracks->SetBranchAddress("fit", &fit);
    t_tracks->SetBranchAddress("microTPC_posRes_mm", &microtpc_pos_res);
    t_tracks->SetBranchAddress("angleRes_deg", &angle_res);
    for (Long64_t i_evt = 0; i_evt < t_tracks->GetEntries(); ++i_evt) {
        t_tracks->GetEntry(i_evt);
        vec_track_res[direction][method][fit][0].push_back(microtpc_pos_res * kMmToUm);
        vec_track_res[direction][method][fit][1].push_back(angle_res);
    }
    t_tracks->ResetBranchAddresses();

    // ===== 3. 创建输出文件，绘制位置协方差和相关矩阵 =====
    TString output_name(gSystem->BaseName(analysis_file));
    const int extension_pos = output_name.Last('.');
    if (extension_pos > 0)
        output_name.Remove(extension_pos);
    output_name = TString::Format("%s/%s_draw.root", gSystem->DirName(analysis_file), output_name.Data());
    TFile file_out(output_name.Data(), "RECREATE");
    if (file_out.IsZombie())
        throw std::runtime_error("Cannot create drawing output");
    for (int i_method = 0; i_method < n_methods; ++i_method) {
        TCanvas c_matrices(Form("matrices_%s", method_keys[i_method]), method_keys[i_method], 1200, 1000);
        c_matrices.Divide(2, 2);
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            auto* mat_v_pos = file_in.Get<TMatrixD>(Form("position_covariance_%d_%d", i_dir, i_method));
            c_matrices.cd(2 * i_dir + 1);
            SimAnalysis::DrawMatrix(*mat_v_pos, Form("cov_%d_%d", i_dir, i_method),
                                    Form("%c covariance;Layer;Layer", 'X' + i_dir));
            c_matrices.cd(2 * i_dir + 2);
            SimAnalysis::DrawMatrix(SimAnalysis::Correlation(*mat_v_pos), Form("corr_%d_%d", i_dir, i_method),
                                    Form("%c correlation;Layer;Layer", 'X' + i_dir), ".3f", true);
        }
        c_matrices.Write();
    }

    // ===== 4. 绘制五层位置残差 =====
    // 每个方向一张总画布，各层叠加层位置方法；分箱相同，计数包含 under/overflow。
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        TCanvas c_layer_residuals(Form("layer_residuals_%c", 'X' + i_dir), "Layer residuals", 1400, 1000);
        c_layer_residuals.Divide(3, 2);
        for (int i_layer = 0; i_layer < vec_layer_z->GetNrows(); ++i_layer) {
            c_layer_residuals.cd(i_layer + 1);
            double maximum = 0.;
            for (int i_method = 0; i_method < n_methods; ++i_method) {
                TH1D h_layer(Form("layer_%d_%d_%d", i_dir, i_method, i_layer),
                       Form("%c layer %d;Position residual [um];Events", 'X' + i_dir, i_layer), 160, -400., 400.);
                h_layer.SetDirectory(nullptr);
                for (double value : vec_layer_res[i_dir][i_method][i_layer])
                    h_layer.Fill(value);
                maximum = std::max(maximum, h_layer.GetMaximum());
            }
            TLegend legend(.52, .67, .89, .89);
            legend.SetBorderSize(0);
            legend.SetFillStyle(0);
            legend.SetTextFont(42);
            legend.SetTextSize(.032);
            legend.SetMargin(.15);
            for (int i_method = 0; i_method < n_methods; ++i_method) {
                TH1D h_layer(Form("layer_%d_%d_%d", i_dir, i_method, i_layer), "", 160, -400., 400.);
                h_layer.SetDirectory(nullptr);
                h_layer.SetTitle(Form("%c layer %d;Position residual [um];Events", 'X' + i_dir, i_layer));
                h_layer.SetStats(false);
                h_layer.SetLineColor(colors[i_method]);
                h_layer.SetLineWidth(2);
                h_layer.SetMaximum(1.5 * maximum + 1.); // 上方留出图例空间。
                for (double value : vec_layer_res[i_dir][i_method][i_layer])
                    h_layer.Fill(value);
                auto* drawn = h_layer.DrawCopy(i_method ? "HIST SAME" : "HIST");
                legend.AddEntry(drawn, Form("%s (N=%zu)", method_labels[i_method], vec_layer_res[i_dir][i_method][i_layer].size()), "l");
            }
            legend.DrawClone();
        }
        c_layer_residuals.Write();
    }

    // ===== 5. 统计各方法径迹分辨率，绘制位置和角度残差 =====
    // summary 保存 bias、SD、RMSE 和 Gaussian mean/sigma；位置单位 um，角度 deg。
    TTree t_summary("summary", "Validation residual metrics; position um, angle deg");
    Resolution stats;
    t_summary.Branch("direction", &direction);
    t_summary.Branch("method", &method);
    t_summary.Branch("fit", &fit);
    t_summary.Branch("quantity", &quantity);
    t_summary.Branch("events", &stats.events);
    t_summary.Branch("bias", &stats.bias);
    t_summary.Branch("std", &stats.standard_deviation);
    t_summary.Branch("rmse", &stats.rmse);
    t_summary.Branch("gaussian_mean", &stats.gaussian_mean);
    t_summary.Branch("gaussian_mean_error", &stats.gaussian_mean_error);
    t_summary.Branch("gaussian_sigma", &stats.gaussian_sigma);
    t_summary.Branch("gaussian_sigma_error", &stats.gaussian_sigma_error);
    t_summary.Branch("gaussian_status", &stats.gaussian_status);
    t_summary.Branch("gaussian_chi2", &stats.gaussian_chi2);
    t_summary.Branch("gaussian_ndf", &stats.gaussian_ndf);
    TCanvas c_track_residuals("track_residuals", "Layer position methods x two fits", 1600, 1200);
    c_track_residuals.Divide(2, 2);
    TCanvas c_gls_nnls("gls_nnls_track_residuals", "Clipped GLS and NNLS: Gaussian fits", 1600, 1200);
    c_gls_nnls.Divide(2, 2);
    for (quantity = 0; quantity < 2; ++quantity)
        for (direction = 0; direction < 2; ++direction) {
            c_track_residuals.cd(2 * quantity + direction + 1);
            const double range = quantity ? 10. : 300.;
            double maximum = 0., comparison_maximum = 0.;
            for (int i_method = 0; i_method < n_methods; ++i_method)
                for (int i_fit = 0; i_fit < 2; ++i_fit) {
                    TH1D h_range("range", "", 180, -range, range);
                    h_range.SetDirectory(nullptr);
                    for (double value : vec_track_res[direction][i_method][i_fit][quantity])
                        h_range.Fill(value);
                    maximum = std::max(maximum, h_range.GetMaximum());
                    if (i_method == 1 || i_method == 2)
                        comparison_maximum = std::max(comparison_maximum, h_range.GetMaximum());
                }
            // 每行一种电荷方法，两列分别为 GLS 和 L/Q；固定字号，缩短线条示例。
            TLegend legend(.14, .66, .89, .89);
            legend.SetNColumns(2);
            legend.SetBorderSize(0);
            legend.SetFillStyle(0);
            legend.SetTextFont(42);
            legend.SetTextSize(.027);
            legend.SetMargin(.14);
            legend.SetColumnSeparation(.04);
            // 新画布每行一种电荷方法，两列分别对应完整协方差和 L/Q 拟合。
            TLegend gaussian_legend(.13, .66, .89, .89);
            gaussian_legend.SetNColumns(2);
            gaussian_legend.SetBorderSize(0);
            gaussian_legend.SetFillStyle(0);
            gaussian_legend.SetTextFont(42);
            gaussian_legend.SetTextSize(.025);
            gaussian_legend.SetMargin(.12);
            gaussian_legend.SetColumnSeparation(.04);
            for (method = 0; method < n_methods; ++method)
                for (fit = 0; fit < 2; ++fit) {
                    const auto& vec_track_values = vec_track_res[direction][method][fit][quantity];
                    const std::string hist_name = Form("track_%d_%d_%d_%d", direction, method, fit, quantity);
                    TF1 f_gaussian(Form("%s_gaussian", hist_name.c_str()), "gaus", -range, range);
                    if (method == 3 && is_avalanche_skipped[direction]) {
                        stats = Resolution{};
                        stats.gaussian_mean = stats.gaussian_sigma = 0.;
                        stats.gaussian_mean_error = stats.gaussian_sigma_error = 0.;
                        stats.gaussian_status = -3; // 按直入射层RMS规则跳过，零值为约定占位，不是Gaussian拟合。
                    } else {
                        stats = measure_resolution(vec_track_values, hist_name.c_str(), f_gaussian);
                    }
                    t_summary.Fill();
                    TH1D h_track(hist_name.c_str(), Form("%c;Residual [%s];Events", 'X' + direction, quantity ? "deg" : "um"),
                           180, -range, range);
                    h_track.SetDirectory(nullptr);
                    h_track.SetStats(false);
                    h_track.SetLineColor(colors[method]);
                    h_track.SetLineStyle(fit + 1);
                    h_track.SetLineWidth(2);
                    h_track.SetMaximum(1.5 * maximum + 1.); // 图例放在峰值上方。
                    for (double value : vec_track_values)
                        h_track.Fill(value);
                    c_track_residuals.cd(2 * quantity + direction + 1);
                    auto* drawn = h_track.DrawCopy(method || fit ? "HIST SAME" : "HIST");
                    legend.AddEntry(drawn, stats.gaussian_status == -3
                        ? Form("%s / %s: skipped, mean=0, #sigma=0", method_labels[method], fit_labels[fit])
                        : Form("%s / %s (N=%d)", method_labels[method], fit_labels[fit], stats.events), "l");

                    if (method == 0 || method == 3)
                        continue;
                    c_gls_nnls.cd(2 * quantity + direction + 1);
                    h_track.SetTitle(Form("%c %s;Residual [%s];Events", 'X' + direction,
                                    quantity ? "angle" : "microTPC position", quantity ? "deg" : "#mum"));
                    h_track.SetMaximum(1.7 * comparison_maximum + 1.); // 顶部留出两行拟合统计图例。
                    auto* comparison = h_track.DrawCopy(method == 1 && fit == 0 ? "HIST" : "HIST SAME");
                    std::string label = Form("%s / %s (N=%d)", method_labels[method], fit_labels[fit], stats.events);
                    if (stats.gaussian_status == 0) {
                        // 拟合函数来自同一次核心拟合，绘制时按展示直方图的 bin 宽缩放峰高。
                        // 拟合用 180 bins 覆盖 median±5*scale，函数范围为 median±2*scale。
                        const double fit_bin_width = 2.5 * (f_gaussian.GetXmax() - f_gaussian.GetXmin()) / 180.;
                        f_gaussian.SetParameter(0, f_gaussian.GetParameter(0) * h_track.GetBinWidth(1) / fit_bin_width);
                        f_gaussian.SetLineColor(colors[method]);
                        f_gaussian.SetLineStyle(fit + 1);
                        f_gaussian.SetLineWidth(3);
                        f_gaussian.DrawCopy("SAME");
                        label = Form("#splitline{%s}{mean=%.2f, #sigma=%.2f %s}", label.c_str(),
                                     stats.gaussian_mean, stats.gaussian_sigma, quantity ? "deg" : "#mum");
                    } else {
                        label = Form("#splitline{%s}{Gaussian fit failed (%d)}", label.c_str(), stats.gaussian_status);
                    }
                    gaussian_legend.AddEntry(comparison, label.c_str(), "l");
                }
            c_track_residuals.cd(2 * quantity + direction + 1);
            legend.DrawClone();
            c_gls_nnls.cd(2 * quantity + direction + 1);
            gaussian_legend.DrawClone();
        }

    // ===== 6. 保存总画布和数值统计 =====
    c_track_residuals.Write();
    c_gls_nnls.Write();
    t_summary.Write();
    if (auto* param_delta = file_in.Get<TParameter<int>>("delta_electron_transport"))
        param_delta->Write("delta_electron_transport");
    TNamed("gaussian_status_definition", "0=successful Gaussian fit; -3=method 3 straight direction skipped by zero layer RMS, mean/sigma=0 placeholders; other values=failure or insufficient samples").Write();
    file_out.Close();
}
