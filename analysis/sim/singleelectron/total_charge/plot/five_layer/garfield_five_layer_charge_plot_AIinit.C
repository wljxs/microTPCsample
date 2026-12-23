#include <Math/DistFunc.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TKey.h>
#include <TLegend.h>
#include <TMath.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TPaveText.h>
#include <TString.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

// 读取 data/X_center 下各方法的数值目录，分别显示逐层、总电荷与残差矩阵。
void garfield_five_layer_charge_plot_AIinit(const char* reconstruction_file, const char* output_file) {
    TFile file_in(reconstruction_file, "READ");
    const auto* true_layer_param = file_in.Get<TParameter<int>>("data/true_layer");
    const auto* covariance_source = file_in.Get<TNamed>("data/covariance_source");
    const auto* status_named = file_in.Get<TNamed>("data/solve_status");
    auto* mode_directory = file_in.GetDirectory("data/X_center");
    if (!true_layer_param || !covariance_source || !status_named || !mode_directory || TString(status_named->GetTitle()) != "success") {
        std::cerr << "无法读取成功的五层重建结果：" << reconstruction_file << '\n';
        return;
    }
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建五层重建画布：" << output_file << '\n';
        return;
    }

    constexpr int kLayers = 5, kTotal = 5;
    for (auto* object : *mode_directory->GetListOfKeys()) {
        const auto* key = static_cast<TKey*>(object);
        if (TString(key->GetClassName()) != "TDirectoryFile")
            continue;
        const char* method_name = key->GetName();
        auto* method_directory = mode_directory->GetDirectory(method_name);
        auto* t_events = method_directory->Get<TTree>("events");
        const auto* total_variance_param = method_directory->Get<TParameter<double>>("total_charge_model_variance");
        const auto* vec_sample_sd = method_directory->Get<TVectorD>("charge_residual_sd");
        const TMatrixD* mat_matrices[]{method_directory->Get<TMatrixD>("Vcharge_model"), method_directory->Get<TMatrixD>("Vcharge_residual"),
                                   method_directory->Get<TMatrixD>("Rcharge_model"), method_directory->Get<TMatrixD>("Rcharge_residual")};
        if (!t_events || !total_variance_param || !vec_sample_sd || !mat_matrices[0] || !mat_matrices[1] || !mat_matrices[2] || !mat_matrices[3]) {
            std::cerr << "缺少 " << method_name << " 的五层验证统计。\n";
            return;
        }

        // ===== 1. 读实际范围，绘图时五层共用分箱，总电荷单独定范围 =====
        int ne = 0;
        double charge_values[kLayers]{}, residual_values[kLayers]{}, total_charge_value = 0., total_residual_value = 0.;
        t_events->SetBranchStatus("*", 0);
        const char* kFields[]{"ne", "charge", "charge_residual", "total_charge", "total_charge_residual"};
        for (const char* field_name : kFields)
            t_events->SetBranchStatus(field_name, 1);
        t_events->SetBranchAddress("ne", &ne);
        t_events->SetBranchAddress("charge", charge_values);
        t_events->SetBranchAddress("charge_residual", residual_values);
        t_events->SetBranchAddress("total_charge", &total_charge_value);
        t_events->SetBranchAddress("total_charge_residual", &total_residual_value);
        double charge_min[2]{}, charge_max[2]{}, residual_max[6]{};
        const Long64_t count = t_events->GetEntries();
        for (Long64_t i_evt = 0; i_evt < count; ++i_evt) {
            t_events->GetEntry(i_evt);
            for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                charge_min[0] = std::min(charge_min[0], charge_values[i_layer]);
                charge_max[0] = std::max({charge_max[0], charge_values[i_layer], double(ne)});
                residual_max[i_layer] = std::max(residual_max[i_layer], std::abs(residual_values[i_layer]));
            }
            charge_min[1] = std::min(charge_min[1], total_charge_value);
            charge_max[1] = std::max({charge_max[1], total_charge_value, double(ne)});
            residual_max[kTotal] = std::max(residual_max[kTotal], std::abs(total_residual_value));
        }
        // 前五层共用范围，总电荷单独定范围，包含实测残差及模型的 ±5 SD。
        double model_variance[6]{}, layer_extent = 0.;
        for (int i_quantity = 0; i_quantity <= kTotal; ++i_quantity) {
            model_variance[i_quantity] = i_quantity == kTotal ? total_variance_param->GetVal() : (*mat_matrices[0])(i_quantity, i_quantity);
            if (i_quantity < kTotal)
                layer_extent = std::max({layer_extent, residual_max[i_quantity], 5. * std::sqrt(std::max(0., model_variance[i_quantity]))});
        }
        const double total_extent = std::max(residual_max[kTotal], 5. * std::sqrt(std::max(0., model_variance[kTotal])));
        TH1D h_truth[6], h_reconstructed[6], h_errors[6], h_fine_errors[6];
        bool fine_fit[6]{};
        for (int i_quantity = 0; i_quantity <= kTotal; ++i_quantity) {
            const bool is_total = i_quantity == kTotal;
            const double extent = 1.01 * (is_total ? total_extent : layer_extent);
            const TString label = i_quantity == kTotal ? TString("Total charge") : TString::Format("tier%d", i_quantity);
            const char* kNames[]{"truth", "reconstructed", "residual"};
            TH1D* h_histograms[]{&h_truth[i_quantity], &h_reconstructed[i_quantity], &h_errors[i_quantity]};
            for (int i_type = 0; i_type < 3; ++i_type) {
                auto* h_histogram = h_histograms[i_type];
                h_histogram->SetName(TString::Format("%s_%d", kNames[i_type], i_quantity));
                h_histogram->SetTitle(TString::Format("%s;%s [electrons];Events",
                                    label.Data(), i_type == 2 ? "Reconstructed minus truth" : "Charge"));
                if (i_type == 2) {
                    const double display_extent = extent > 0. ? extent : 1.;
                    h_histogram->SetBins(101, -display_extent, display_extent);
                } else
                    h_histogram->SetBins(100, charge_min[is_total] - 1., charge_max[is_total] + 1.);
                h_histogram->SetDirectory(nullptr);
                h_histogram->SetStats(false);
            }
            fine_fit[i_quantity] = i_quantity != kTotal && (*vec_sample_sd)[i_quantity] > 0. && (*vec_sample_sd)[i_quantity] < .5 * h_errors[i_quantity].GetBinWidth(1);
            if (fine_fit[i_quantity]) {
                // 展示分箱无法分辨窄分布时，用该层自身残差范围内的细分箱拟合。
                const double fine_extent = 1.01 * residual_max[i_quantity];
                h_fine_errors[i_quantity].SetName(Form("fine_residual_%d", i_quantity));
                h_fine_errors[i_quantity].SetBins(101, -fine_extent, fine_extent);
                h_fine_errors[i_quantity].SetDirectory(nullptr);
            }
        }
        for (Long64_t i_evt = 0; i_evt < count; ++i_evt) {
            t_events->GetEntry(i_evt);
            for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                h_truth[i_layer].Fill(i_layer == true_layer_param->GetVal() ? ne : 0.);
                h_reconstructed[i_layer].Fill(charge_values[i_layer]);
                h_errors[i_layer].Fill(residual_values[i_layer]);
                if (fine_fit[i_layer])
                    h_fine_errors[i_layer].Fill(residual_values[i_layer]);
            }
            h_truth[kTotal].Fill(ne);
            h_reconstructed[kTotal].Fill(total_charge_value);
            h_errors[kTotal].Fill(total_residual_value);
        }

        // ===== 2. 画五层和总电荷分布、验证残差及模型参考 =====
        const TString title = TString::Format("%s | %s | tier%d", method_name, covariance_source->GetTitle(), true_layer_param->GetVal());
        TCanvas c_charges(TString::Format("%s_charge_distributions", method_name), title, 1500, 970);
        TCanvas c_residuals(TString::Format("%s_charge_residuals", method_name), title, 1500, 970);
        c_charges.Divide(3, 2);
        c_residuals.Divide(3, 2);
        int quantity = 0, fit_status = -1, occupied_bins = 0, ndf = 0;
        bool fit_valid = false, fine_binning = false;
        double mean = 0., fit_sigma = 0., mean_error = 0., sigma_error = 0., chi_square = 0.;
        TTree t_fit_summary(TString::Format("%s_gaussian_fit", method_name), "电荷残差高斯拟合，quantity=5 为总电荷");
        t_fit_summary.SetDirectory(nullptr);
        t_fit_summary.Branch("quantity", &quantity);
        t_fit_summary.Branch("fit_status", &fit_status); // ROOT 状态码；-1 表示箱数或宽度不足。
        t_fit_summary.Branch("fit_valid", &fit_valid);
        t_fit_summary.Branch("fine_binning", &fine_binning);
        t_fit_summary.Branch("populated_bins", &occupied_bins);
        t_fit_summary.Branch("mean", &mean); // 电子。
        t_fit_summary.Branch("mean_error", &mean_error);
        t_fit_summary.Branch("sigma", &fit_sigma);
        t_fit_summary.Branch("sigma_error", &sigma_error);
        t_fit_summary.Branch("chi_square", &chi_square);
        t_fit_summary.Branch("ndf", &ndf);
        for (int i_quantity = 0; i_quantity <= kTotal; ++i_quantity) {
            c_charges.cd(i_quantity + 1);
            h_truth[i_quantity].SetLineColor(kBlack);
            h_reconstructed[i_quantity].SetLineColor(kBlue + 1);
            h_truth[i_quantity].SetMaximum(1.2 * std::max(h_truth[i_quantity].GetMaximum(), h_reconstructed[i_quantity].GetMaximum()));
            auto* h_shown_truth = h_truth[i_quantity].DrawCopy("HIST");
            auto* h_shown_reconstruction = h_reconstructed[i_quantity].DrawCopy("HIST SAME");
            TLegend legend_charge(.56, .72, .89, .89);
            legend_charge.SetBorderSize(0);
            legend_charge.AddEntry(h_shown_truth, "Truth", "l");
            legend_charge.AddEntry(h_shown_reconstruction, method_name, "l");
            legend_charge.DrawClone();

            c_residuals.cd(i_quantity + 1);
            quantity = i_quantity;
            fine_binning = fine_fit[i_quantity];
            TH1D& h_fit_histogram = fine_binning ? h_fine_errors[i_quantity] : h_errors[i_quantity];
            const double low_edge = h_fit_histogram.GetXaxis()->GetXmin();
            const double high_edge = h_fit_histogram.GetXaxis()->GetXmax();
            const double width = h_fit_histogram.GetStdDev();
            fit_status = -1;
            fit_valid = false;
            occupied_bins = 0;
            ndf = 0;
            mean = fit_sigma = mean_error = sigma_error = chi_square = std::numeric_limits<double>::quiet_NaN();
            for (int i_bin = 1; i_bin <= h_fit_histogram.GetNbinsX(); ++i_bin)
                occupied_bins += h_fit_histogram.GetBinContent(i_bin) > 0.;
            TF1 f_fit(Form("gaussian_residual_%d", i_quantity), "gaus", low_edge, high_edge);
            f_fit.AddToGlobalList(false);
            if (width > 1.e-12 && occupied_bins >= 4) {
                // 沿用旧图的 ROOT 卡方拟合，范围为整张拟合直方图。
                f_fit.SetParameters(h_fit_histogram.GetMaximum(), h_fit_histogram.GetMean(), width);
                f_fit.SetParLimits(0, 0., 10. * h_fit_histogram.GetEntries());
                f_fit.SetParLimits(1, low_edge, high_edge);
                f_fit.SetParLimits(2, .1 * h_fit_histogram.GetBinWidth(1), high_edge - low_edge);
                const TFitResultPtr fit_result = h_fit_histogram.Fit(&f_fit, "QSR0N");
                fit_status = fit_result;
                fit_valid = fit_status == 0 && fit_result.Get() && fit_result->IsValid() && fit_result->Ndf() > 0 &&
                           std::isfinite(f_fit.GetParameter(1)) && std::isfinite(f_fit.GetParameter(2)) &&
                           std::isfinite(f_fit.GetParError(1)) && std::isfinite(f_fit.GetParError(2)) &&
                           f_fit.GetParameter(2) > 0.;
                if (fit_valid) {
                    mean = f_fit.GetParameter(1);
                    fit_sigma = f_fit.GetParameter(2);
                    mean_error = f_fit.GetParError(1);
                    sigma_error = f_fit.GetParError(2);
                    chi_square = f_fit.GetChisquare();
                    ndf = f_fit.GetNDF();
                }
            }
            t_fit_summary.Fill();

            // 细分箱拟合曲线积分到展示箱宽，纵轴仍是每箱事例数。
            TF1 f_display_fit(Form("display_gaussian_fit_%d", i_quantity),
                           fine_binning ? ".5*[0]*(TMath::Erf((x+.5*[3]-[1])/(sqrt(2)*[2]))"
                                         "-TMath::Erf((x-.5*[3]-[1])/(sqrt(2)*[2])))" : "gaus",
                           h_errors[i_quantity].GetXaxis()->GetXmin(), h_errors[i_quantity].GetXaxis()->GetXmax());
            f_display_fit.AddToGlobalList(false);
            double fit_peak = 0.;
            if (fit_valid) {
                double normalization = f_fit.GetParameter(0);
                if (fine_binning)
                    normalization *= fit_sigma * std::sqrt(2. * TMath::Pi()) / h_fit_histogram.GetBinWidth(1);
                f_display_fit.SetParameters(normalization, mean, fit_sigma);
                if (fine_binning)
                    f_display_fit.SetParameter(3, h_errors[i_quantity].GetBinWidth(1));
                f_display_fit.SetParError(1, mean_error);
                f_display_fit.SetParError(2, sigma_error);
                f_display_fit.SetLineColor(kOrange + 7);
                f_display_fit.SetLineWidth(2);
                f_display_fit.SetNpx(1000);
                fit_peak = f_display_fit.Eval(mean);
            }
            // 模型分布按零均值和保存的模型方差积分到同一验证残差分箱。
            TH1D h_expected(h_errors[i_quantity]);
            h_expected.SetName(TString::Format("model_residual_%d", i_quantity));
            h_expected.Reset();
            const double variance_value = model_variance[i_quantity];
            if (variance_value > 0.) {
                const double sd = std::sqrt(variance_value);
                const auto* axis_ptr = h_expected.GetXaxis();
                for (int i_bin = 1; i_bin <= h_expected.GetNbinsX(); ++i_bin) {
                    const double probability = ROOT::Math::normal_cdf(axis_ptr->GetBinUpEdge(i_bin), sd)
                                             - ROOT::Math::normal_cdf(axis_ptr->GetBinLowEdge(i_bin), sd);
                    h_expected.SetBinContent(i_bin, count * probability);
                }
            } else
                h_expected.SetBinContent(h_expected.FindBin(0.), count);
            h_errors[i_quantity].SetLineColor(kBlue + 1);
            h_errors[i_quantity].SetMaximum(1.4 * std::max({h_errors[i_quantity].GetMaximum(), h_expected.GetMaximum(), fit_peak}));
            h_expected.SetLineColor(kGreen + 2);
            h_expected.SetLineStyle(2);
            auto* h_shown_errors = h_errors[i_quantity].DrawCopy("HIST");
            auto* h_shown_expected = h_expected.DrawCopy("HIST SAME");
            TLegend legend_residual(.56, .72, .89, .89);
            legend_residual.SetBorderSize(0);
            legend_residual.AddEntry(h_shown_errors, "Validation", "l");
            legend_residual.AddEntry(h_shown_expected, "Model", "l");
            if (fit_valid)
                legend_residual.AddEntry(f_display_fit.DrawClone("SAME"), "Gaussian fit", "l");
            legend_residual.DrawClone();
            TPaveText p_fit_label(.14, .71, .53, .89, "NDC");
            p_fit_label.SetFillStyle(0);
            p_fit_label.SetBorderSize(0);
            p_fit_label.SetTextAlign(12);
            p_fit_label.SetTextSize(.032);
            if (fit_valid) {
                p_fit_label.AddText(Form("#mu = %.3g #pm %.2g", mean, mean_error));
                p_fit_label.AddText(Form("#sigma = %.3g #pm %.2g", fit_sigma, sigma_error));
                p_fit_label.AddText(Form("#chi^{2}/ndf = %.3g/%d", chi_square, ndf));
            } else if (fit_status < 0)
                p_fit_label.AddText("Gaussian: width unresolved");
            else
                p_fit_label.AddText(Form("Gaussian failed (status %d)", fit_status));
            p_fit_label.DrawClone();
        }

        // ===== 3. 画模型与验证残差的层间协方差、相关矩阵 =====
        TCanvas c_matrices(TString::Format("%s_charge_matrices", method_name), title, 1120, 970);
        c_matrices.Divide(2, 2);
        const char* kMatrixNames[]{"model_covariance", "validation_covariance", "model_correlation", "validation_correlation"};
        const char* kMatrixTitles[]{"Model covariance [electrons^{2}]", "Validation covariance [electrons^{2}]",
                                   "Model correlation", "Validation correlation"};
        const double covariance_limit = std::max({1.e-15, std::abs(mat_matrices[0]->Min()), std::abs(mat_matrices[0]->Max()),
                                                 std::abs(mat_matrices[1]->Min()), std::abs(mat_matrices[1]->Max())});
        for (int i_panel = 0; i_panel < 4; ++i_panel) {
            c_matrices.cd(i_panel + 1)->SetRightMargin(.16);
            TH2D h2_histogram(kMatrixNames[i_panel], TString::Format("%s;Layer;Layer", kMatrixTitles[i_panel]),
                           kLayers, -.5, 4.5, kLayers, -.5, 4.5);
            h2_histogram.SetDirectory(nullptr);
            h2_histogram.SetStats(false);
            const double limit = i_panel < 2 ? covariance_limit : 1.;
            h2_histogram.SetMinimum(-limit);
            h2_histogram.SetMaximum(limit);
            h2_histogram.SetMarkerSize(.9);
            for (int i_x = 0; i_x < kLayers; ++i_x)
                for (int i_y = 0; i_y < kLayers; ++i_y)
                    h2_histogram.SetBinContent(i_x + 1, i_y + 1, (*mat_matrices[i_panel])(i_x, i_y));
            h2_histogram.DrawCopy("COLZ TEXT");
        }
        if (c_charges.Write() <= 0 || c_residuals.Write() <= 0 || c_matrices.Write() <= 0 || t_fit_summary.Write() <= 0) {
            std::cerr << "无法保存五层 " << method_name << " 画布。\n";
            return;
        }
    }
    TNamed("reconstruction_file", reconstruction_file).Write();
    TNamed("gaussian_fit_definition", "五层及总电荷验证残差用 101 个等宽箱，在完整范围做 ROOT 卡方拟合。"
                                     "层 SD 小于展示箱宽一半时独立细分箱。"
                                     "非空箱少于 4 个或 SD 不超过 1e-12 电子时记为未分辨。").Write();
}
