#include "../../../../../../analysis/sim/public/RootPlotUtils.h"

#include <TF1.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TH1D.h>
#include <TPaveText.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TNamed.h>

#include <iostream>

// 从单层异方差 GLS 训练模型读协方差和档统计，从独立验证读取 Q−ne。
void garfield_total_gls_heteroscedastic_plot_AIinit(const char* model_file, const char* validation_file,
                                                    const char* output_file) {
    TFile file_model(model_file, "READ");
    const auto* status_named = file_model.Get<TNamed>("data/X_center/solve_status");
    const auto* mat_v0 = file_model.Get<TMatrixD>("data/X_center/V0_residual");
    const auto* mat_v2 = file_model.Get<TMatrixD>("data/X_center/V2_residual");
    auto* t_bins = file_model.Get<TTree>("data/X_center/charge_bins");
    if (!status_named || TString(status_named->GetTitle()) != "success" || !mat_v0 || !mat_v2 || !t_bins) {
        std::cerr << "无法读取单层异方差 GLS 训练模型：" << model_file << '\n';
        return;
    }
    double charge_center = 0., variance_trace = 0., variance_trace_error = 0.;
    t_bins->SetBranchAddress("charge_center", &charge_center);
    t_bins->SetBranchAddress("waveform_variance_trace", &variance_trace);
    t_bins->SetBranchAddress("waveform_variance_trace_error", &variance_trace_error);
    TGraphErrors g_points;
    for (Long64_t i_evt = 0; i_evt < t_bins->GetEntries(); ++i_evt) {
        if (t_bins->GetEntry(i_evt) <= 0) {
            std::cerr << "无法读取训练档，条目 " << i_evt << '\n';
            return;
        }
        g_points.AddPoint(charge_center, variance_trace);
        g_points.SetPointError(i_evt, 0., variance_trace_error);
    }
    t_bins->ResetBranchAddresses();
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建协方差诊断画布：" << output_file << '\n';
        return;
    }

    // ===== 1. 训练真值残差的两个波形协方差系数 =====
    TCanvas c_coefficients("covariance_coefficients", "Waveform covariance coefficients", 1480, 690);
    c_coefficients.Divide(2, 1);
    c_coefficients.cd(1)->SetRightMargin(.17);
    SimAnalysis::DrawMatrix(*mat_v0, "V0", "V_{0} [sim. amplitude^{2}];Sample index;Sample index", ".2g")->SetMarkerSize(.4);
    c_coefficients.cd(2)->SetRightMargin(.17);
    SimAnalysis::DrawMatrix(*mat_v2, "V2",
                            "V_{2} [sim. amplitude^{2}/electron^{2}];Sample index;Sample index", ".2g")->SetMarkerSize(.4);

    // ===== 2. 对照各训练档的实测迹和联合拟合的迹 =====
    TCanvas c_dependence("covariance_charge_dependence", "Training covariance trace", 880, 640);
    g_points.SetMarkerStyle(20);
    g_points.SetTitle("Training truth-charge bins;Bin center [electrons];Covariance trace [sim. amplitude^{2}]");
    g_points.Draw("AP");
    TF1 f_fitted("fitted_trace", "[0]+[1]*x*x", g_points.GetPointX(0), g_points.GetPointX(g_points.GetN() - 1));
    f_fitted.SetParameters(TVectorD(TMatrixDDiag_const(*mat_v0)).Sum(), TVectorD(TMatrixDDiag_const(*mat_v2)).Sum());
    f_fitted.Draw("SAME");
    TLegend legend(.15, .71, .58, .88);
    legend.AddEntry(&g_points, "Measured trace #pm standard error", "pe");
    legend.AddEntry(&f_fitted, "tr(V_{0}) + Q^{2} tr(V_{2})", "l");
    legend.Draw();
    file_out.cd();
    c_coefficients.Write();
    c_dependence.Write();
    TNamed("model_file", model_file).Write();

    // ===== 3. 画独立验证残差，失败文件保留已收敛事例数 =====
    TFile file_validation(validation_file, "READ");
    const auto* validation_status = file_validation.Get<TNamed>("data/X_center/solve_status");
    auto* t_events = file_validation.Get<TTree>("data/X_center/events");
    if (!validation_status || !t_events || t_events->GetEntries() == 0) {
        std::cerr << "验证文件没有可画的残差：" << validation_file << '\n';
        return;
    }
    const bool is_completed = TString(validation_status->GetTitle()) == "success";
    double charge_residual_value = 0.;
    t_events->SetBranchAddress("charge_residual", &charge_residual_value);
    std::vector<double> vec_residuals;
    double residual_extent = 1., residual_sum = 0., residual_squares = 0.;
    for (Long64_t i_evt = 0; i_evt < t_events->GetEntries(); ++i_evt) {
        if (t_events->GetEntry(i_evt) <= 0) {
            std::cerr << "无法读取验证残差，条目 " << i_evt << '\n';
            return;
        }
        residual_extent = std::max(residual_extent, std::abs(charge_residual_value));
        vec_residuals.push_back(charge_residual_value);
        residual_sum += charge_residual_value;
        residual_squares += charge_residual_value * charge_residual_value;
    }
    t_events->ResetBranchAddresses();
    const auto event_count = t_events->GetEntries();
    const double residual_bias = residual_sum / event_count;
    const double residual_sd = event_count > 1 ? std::sqrt(std::max(0., (residual_squares - event_count * residual_bias * residual_bias) / (event_count - 1))) : 0.;
    residual_extent *= 1.05;
    TH1D h_distribution("validation_charge_residual", "X_center validation;Q - ne [electrons];Events / bin",
                       101, -residual_extent, residual_extent);
    h_distribution.SetDirectory(nullptr);
    h_distribution.SetStats(false);
    for (double value : vec_residuals)
        h_distribution.Fill(value);
    TCanvas c_charge("charge_residual", "Validation charge residual", 940, 670);
    h_distribution.SetLineColor(kBlue + 1);
    h_distribution.SetLineWidth(2);
    h_distribution.Draw("HIST");
    TPaveText p_summary(.57, .70, .90, .88, "NDC");
    p_summary.SetFillStyle(0);
    p_summary.SetBorderSize(0);
    p_summary.AddText(is_completed ? Form("Validation N = %lld", event_count) : Form("Converged prefix N = %lld", event_count));
    p_summary.AddText(Form("Bias %.3f, SD %.3f", residual_bias, residual_sd));
    p_summary.AddText(Form("RMSE %.3f electrons", std::sqrt(residual_squares / event_count)));
    p_summary.Draw();
    file_out.cd();
    c_charge.Write();
    TNamed("validation_file", validation_file).Write();
    TNamed("validation_status", validation_status->GetTitle()).Write();
}
