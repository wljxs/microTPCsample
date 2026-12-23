#include "../../../../../../../pubilc/RootPlotUtils.h"

#include <TF1.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TNamed.h>

#include <iostream>

// 输入五层异方差 GLS 的训练模型及其真值电荷档统计，输出 ROOT 画布。
void garfield_five_layer_gls_heteroscedastic_covariance_plot_AIinit(const char* model_file, const char* output_file) {
    TFile file_in(model_file, "READ");
    const auto* status_named = file_in.Get<TNamed>("data/X_center/solve_status");
    const auto* mat_v0 = file_in.Get<TMatrixD>("data/X_center/V0_residual");
    const auto* mat_v2 = file_in.Get<TMatrixD>("data/X_center/V2_residual");
    auto* t_bins = file_in.Get<TTree>("data/X_center/charge_bins");
    if (!status_named || TString(status_named->GetTitle()) != "success" || !mat_v0 || !mat_v2 || !t_bins) {
        std::cerr << "无法读取五层异方差 GLS 训练模型：" << model_file << '\n';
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
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建协方差诊断画布：" << output_file << '\n';
        return;
    }

    // ===== 1. 五层训练真值残差的两个波形协方差系数 =====
    TCanvas c_coefficients("covariance_coefficients", "Waveform covariance coefficients", 1480, 690);
    c_coefficients.Divide(2, 1);
    c_coefficients.cd(1)->SetRightMargin(.17);
    auto h2_intercept = SimAnalysis::MatrixHistogram(*mat_v0, "V0", "V_{0} [sim. amplitude^{2}];Sample index;Sample index");
    h2_intercept.DrawCopy("COLZ");
    c_coefficients.cd(2)->SetRightMargin(.17);
    auto h2_slope = SimAnalysis::MatrixHistogram(*mat_v2, "V2",
                                              "V_{2} [sim. amplitude^{2}/electron^{2}];Sample index;Sample index");
    h2_slope.DrawCopy("COLZ");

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
}
