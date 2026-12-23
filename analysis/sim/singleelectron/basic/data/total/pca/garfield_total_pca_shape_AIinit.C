#include <TDecompSVD.h>
#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TVectorD.h>

#include <cmath>
#include <iostream>

// 使用同一训练样本的标定和 PCA 基底。25–675 ns 的参考形状与 PC 用同一空间。
void garfield_total_pca_shape_AIinit(const char* calibration_file, const char* basis_file,
                                    const char* residual_file, const char* output_file) {
    // ===== 1. 建立旧口径的两个单位范数形状 =====
    TFile calibration_input(calibration_file, "READ"), basis_input(basis_file, "READ"), residual_input(residual_file, "READ");
    const auto* vec_response = calibration_input.Get<TVectorD>("data/X_center/unit_ne_response");
    const auto* mat_upca = basis_input.Get<TMatrixD>("data/X_center/training_components");
    const auto* vec_eigenvalues = basis_input.Get<TVectorD>("data/X_center/training_eigenvalues");
    const auto* vec_training_sd = basis_input.Get<TVectorD>("data/X_center/training_time_SD");
    const auto* mat_vtrain = calibration_input.Get<TMatrixD>("data/X_center/Vwave_training");
    const auto* mat_vvalid = residual_input.Get<TMatrixD>("data/X_center/Vwave_validation");
    if (!vec_response || !mat_upca || !vec_eigenvalues || !mat_vtrain || !mat_vvalid) {
        std::cerr << "需要 PCA 基底和同批波形统计：" << basis_file << '\n';
        return;
    }
    constexpr int kSamples = 27;
    TVectorD vec_mean_shape = vec_response->GetSub(1, 27);
    TVectorD vec_derivative(kSamples);
    for (int i_t = 1; i_t <= kSamples; ++i_t) {
        // 内部用中心差分，末点用二阶后向差分。单位电子响应与训练平均波形成正比。
        vec_derivative[i_t - 1] = i_t < kSamples ? ((*vec_response)[i_t + 1] - (*vec_response)[i_t - 1]) / 50.
            : (3. * (*vec_response)[27] - 4. * (*vec_response)[26] + (*vec_response)[25]) / 50.;
    }
    TVectorD vec_inverse_sd(kSamples);
    for (int i_t = 0; i_t < kSamples; ++i_t) {
        // 相关矩阵 PCA 把原幅度的均值及导数分别除以训练 SD，再做单位范数化。
        vec_inverse_sd[i_t] = vec_training_sd ? ((*vec_training_sd)[i_t] > 0. ? 1. / (*vec_training_sd)[i_t] : 0.) : 1.;
        vec_mean_shape[i_t] *= vec_inverse_sd[i_t];
        vec_derivative[i_t] *= vec_inverse_sd[i_t];
    }
    const double mean_norm = std::sqrt(vec_mean_shape.Norm2Sqr());
    const double derivative_norm = std::sqrt(vec_derivative.Norm2Sqr());
    if (!(mean_norm > 0.) || !(derivative_norm > 0.)) {
        std::cerr << "训练响应或导数无有效形状：" << calibration_file << '\n';
        return;
    }
    vec_mean_shape *= 1. / mean_norm;
    vec_derivative *= 1. / derivative_norm;
    TMatrixD mat_templates(kSamples, 2);
    TMatrixDColumn(mat_templates, 0) = vec_mean_shape;
    TMatrixDColumn(mat_templates, 1) = vec_derivative;
    TDecompSVD solver(mat_templates);
    if (!solver.Decompose()) {
        std::cerr << "平均波形和导数的模板分解失败：" << calibration_file << '\n';
        return;
    }

    // ===== 2. 比较 27 条 PC 与形状模板，联合投影处理模板间的重叠 =====
    TMatrixD mat_fitted_components(kSamples, kSamples);
    TTree t_statistics("shape_statistics", "训练 PC 与单位平均形状、导数形状的对照");
    t_statistics.SetDirectory(nullptr);
    int i_pc = 0;
    double cosine_mean = 0., cosine_derivative = 0., span_fraction = 0., eigen_fraction = 0.;
    t_statistics.Branch("component", &i_pc);
    t_statistics.Branch("cosine_mean", &cosine_mean);
    t_statistics.Branch("cosine_derivative", &cosine_derivative);
    t_statistics.Branch("span_fraction", &span_fraction);
    t_statistics.Branch("eigenvalue_fraction", &eigen_fraction);
    const double trace = vec_eigenvalues->Sum();
    for (i_pc = 1; i_pc <= kSamples; ++i_pc) {
        const TVectorD vec_pc(TMatrixDColumn_const(*mat_upca, i_pc - 1));
        cosine_mean = vec_pc * vec_mean_shape;
        cosine_derivative = vec_pc * vec_derivative;
        Bool_t is_solved = false;
        const TVectorD vec_coefficients = solver.Solve(vec_pc, is_solved);
        if (!is_solved) {
            std::cerr << "PC 模板投影失败，PC" << i_pc << '\n';
            return;
        }
        const TVectorD vec_fitted = mat_templates * vec_coefficients;
        TMatrixDColumn(mat_fitted_components, i_pc - 1) = vec_fitted;
        span_fraction = vec_fitted.Norm2Sqr() / vec_pc.Norm2Sqr();
        eigen_fraction = (*vec_eigenvalues)[i_pc - 1] / trace;
        t_statistics.Fill();
    }

    // ===== 3. 保存形状和模板子空间保留的训练、验证方差比例 =====
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法保存 PCA 形状统计：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->mkdir("X_center")->cd();
    vec_mean_shape.Write("unit_mean_shape");
    vec_derivative.Write("unit_derivative_shape");
    mat_upca->Write("training_components");
    mat_fitted_components.Write("two_template_fitted_components");
    t_statistics.Write();
    const TMatrixD mat_p = mat_fitted_components * TMatrixD(TMatrixD::kTransposed, *mat_upca);
    const TMatrixD* covariance_inputs[]{mat_vtrain, mat_vvalid};
    const char* scope_labels[]{"training", "validation"};
    for (int i_kind = 0; i_kind < 2; ++i_kind) {
        TMatrixD mat_covariance = covariance_inputs[i_kind]->GetSub(1, 27, 1, 27);
        for (int i_t = 0; i_t < kSamples; ++i_t)
            for (int i_t2 = 0; i_t2 < kSamples; ++i_t2)
                mat_covariance(i_t, i_t2) *= vec_inverse_sd[i_t] * vec_inverse_sd[i_t2];
        const TMatrixD mat_projected = mat_p * mat_covariance;
        const double kept = TVectorD(TMatrixDDiag_const(mat_projected)).Sum();
        const double total = TVectorD(TMatrixDDiag_const(mat_covariance)).Sum();
        TParameter<double>(TString::Format("%s_two_template_variance_fraction", scope_labels[i_kind]), kept / total).Write();
    }
    data->cd();
    TNamed("calibration_file", calibration_file).Write();
    TNamed("basis_file", basis_file).Write();
    TNamed("residual_file", residual_file).Write();
    TNamed("shape_space", vec_training_sd ? "training SD standardized" : "waveform amplitude").Write();
}
