#include "../../../../../../../pubilc/MatrixUtils.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH2D.h>
#include <TLine.h>
#include <TNamed.h>
#include <TString.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <iostream>

// 从同一样本的 PCA 方法目录读取训练特征值、验证均值与 K=0–3 的协方差。
void garfield_total_pca_residual_plot_AIinit(const char* pca_directory, const char* output_file) {
    // ===== 1. 读取扣除前后的数值，统一显示范围 =====
    TFile file_basis(TString::Format("%s/basis.root", pca_directory), "READ");
    TFile file_variance(TString::Format("%s/variance.root", pca_directory), "READ");
    const auto* vec_eigenvalues = file_basis.Get<TVectorD>("data/X_center/training_eigenvalues");
    if (!vec_eigenvalues) {
        std::cerr << "无法读取 PCA 训练特征值：" << pca_directory << '\n';
        return;
    }
    constexpr int kSamples = 27;
    const TMatrixD* mat_covariance[4]{};
    const TVectorD* vec_mean[4]{};
    double vec_time[kSamples]{}, mat_sd[4][kSamples]{};
    double covariance_extent = 1.e-30, residual_extent = 1.e-15;
    for (int i_k = 0; i_k <= 3; ++i_k) {
        mat_covariance[i_k] = file_variance.Get<TMatrixD>(TString::Format("data/X_center/Vwave_validation_after_K%d", i_k));
        vec_mean[i_k] = file_variance.Get<TVectorD>(TString::Format("data/X_center/mean_validation_after_K%d", i_k));
        if (!mat_covariance[i_k] || !vec_mean[i_k]) {
            std::cerr << "无法读取 PCA 残差统计：" << pca_directory << "，K=" << i_k << '\n';
            return;
        }
        for (int i_t = 0; i_t < kSamples; ++i_t) {
            vec_time[i_t] = 25. * (i_t + 1);
            mat_sd[i_k][i_t] = std::sqrt(std::max(0., (*mat_covariance[i_k])(i_t, i_t)));
            residual_extent = std::max(residual_extent, std::abs((*vec_mean[i_k])[i_t]) + mat_sd[i_k][i_t]);
            for (int i_other = 0; i_other < kSamples; ++i_other)
                covariance_extent = std::max(covariance_extent, std::abs((*mat_covariance[i_k])(i_t, i_other)));
        }
    }

    // ===== 2. 画训练特征值比例和验证残差矩阵 =====
    TCanvas c_spectrum("training_spectrum", "X_{center} PCA training spectrum", 840, 600);
    TGraph g_spectrum(kSamples);
    g_spectrum.SetName("training_eigenvalue_fraction");
    g_spectrum.SetTitle("Training eigenvalue fraction;Component;Eigenvalue / sum [%]");
    g_spectrum.SetMarkerStyle(20);
    const double eigenvalue_sum = vec_eigenvalues->Sum();
    for (int i_pc = 0; i_pc < kSamples; ++i_pc)
        g_spectrum.SetPoint(i_pc, i_pc + 1, eigenvalue_sum > 0. ? 100. * (*vec_eigenvalues)[i_pc] / eigenvalue_sum : 0.);
    g_spectrum.DrawClone("ALP");

    TCanvas c_covariance("residual_covariance", "X_{center} PCA residual covariance", 1240, 960);
    TCanvas c_correlation("residual_correlation", "X_{center} PCA residual correlation", 1240, 960);
    c_covariance.Divide(2, 2);
    c_correlation.Divide(2, 2);
    for (int i_k = 0; i_k <= 3; ++i_k) {
        const auto& mat_vwave = *mat_covariance[i_k];
        const TMatrixD mat_rwave = SimAnalysis::Correlation(mat_vwave);
        const TMatrixD* mat_matrices[]{&mat_vwave, &mat_rwave};
        TCanvas* c_canvases[]{&c_covariance, &c_correlation};
        const char* kNames[]{"covariance", "correlation"};
        const double kLimits[]{covariance_extent, 1.};
        for (int i_plot = 0; i_plot < 2; ++i_plot) {
            c_canvases[i_plot]->cd(i_k + 1)->SetRightMargin(.16);
            TH2D h2_map(TString::Format("%s_k%d", kNames[i_plot], i_k),
                     TString::Format("Validation %s, K = %d;Time [ns];Time [ns]", kNames[i_plot], i_k),
                     kSamples, 12.5, 687.5, kSamples, 12.5, 687.5);
            h2_map.SetDirectory(nullptr);
            h2_map.SetStats(false);
            h2_map.SetMinimum(-kLimits[i_plot]);
            h2_map.SetMaximum(kLimits[i_plot]);
            for (int i_t = 0; i_t < kSamples; ++i_t)
                for (int i_other = 0; i_other < kSamples; ++i_other)
                    h2_map.SetBinContent(i_t + 1, i_other + 1, (*mat_matrices[i_plot])(i_t, i_other));
            h2_map.DrawCopy("COLZ");
        }
    }

    // ===== 3. 画扣除前后的验证均值和事件 SD =====
    TCanvas c_mean("residual_mean_sd", "X_{center} PCA residual mean and SD", 1240, 960);
    c_mean.Divide(2, 2);
    for (int i_k = 0; i_k <= 3; ++i_k) {
        c_mean.cd(i_k + 1);
        TGraphErrors g_band(kSamples, vec_time, vec_mean[i_k]->GetMatrixArray(), nullptr, mat_sd[i_k]);
        g_band.SetName(TString::Format("mean_residual_band_k%d", i_k));
        g_band.SetTitle(TString::Format("Mean residual #pm event SD, K = %d;Time [ns];Sim. amplitude", i_k));
        g_band.SetMinimum(-1.1 * residual_extent);
        g_band.SetMaximum(1.1 * residual_extent);
        g_band.SetFillColor(kAzure - 9);
        g_band.DrawClone("A3");
        TLine line_zero(25., 0., 675., 0.);
        line_zero.SetLineStyle(2);
        line_zero.DrawClone("SAME");
        TGraph g_curve(kSamples, vec_time, vec_mean[i_k]->GetMatrixArray());
        g_curve.SetName(TString::Format("mean_residual_k%d", i_k));
        g_curve.SetLineColor(kBlue + 1);
        g_curve.DrawClone("L SAME");
    }

    // ===== 4. 保存各诊断画布 =====
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建 PCA 残差画布文件：" << output_file << '\n';
        return;
    }
    TCanvas* c_canvas_list[]{&c_spectrum, &c_covariance, &c_correlation, &c_mean};
    for (auto* p_canvas : c_canvas_list) {
        p_canvas->Update();
        if (p_canvas->Write() <= 0) {
            std::cerr << "无法保存 PCA 残差画布：" << p_canvas->GetName() << '\n';
            return;
        }
    }
    TNamed("pca_directory", pca_directory).Write();
}
