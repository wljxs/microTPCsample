#include "../../../../../../../pubilc/MatrixUtils.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <array>
#include <iostream>
#include <numeric>

// 输入是总波形标定。data/X_center/Vwave_training 为原波形单位的 28×28 训练残差协方差。
// PCA 使用 25–675 ns 的 27 点。本入口只保存训练得到的主成分及其来源。
void garfield_total_correlation_pca_AIinit(const char* calibration_file, const char* output_file) {
    // ===== 1. 读取训练协方差 =====
    TFile calibration_input(calibration_file, "READ");
    if (calibration_input.IsZombie()) {
        std::cerr << "无法打开标定文件：" << calibration_file << '\n';
        return;
    }
    constexpr int kSamples = 27;
    // 独立复制原矩阵下标 1–27，去掉 0 ns 对应的采样。
    const TMatrixD mat_vwave_training = calibration_input.Get<TMatrixD>("data/X_center/Vwave_training")->GetSub(1, 27, 1, 27);

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建 PCA 基底文件：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("calibration_file", calibration_file).Write();
    TNamed("pca_method", "correlation").Write();
    TNamed("definition", "25–675 ns 的 27 点。用训练残差相关矩阵定主成分。"
                         "特征值降序，主成分的绝对峰值朝正，并列取最早采样点。"
                         "非有限特征值或低于 -1e-12*abs(最大特征值) 时停止。").Write();
    data->mkdir("X_center")->cd();
    TNamed solve_status("solve_status", "failed");
    solve_status.Write();

    // ===== 2. 分解训练残差相关矩阵 =====
    TMatrixD mat_s_inverse(kSamples, kSamples); // 按训练 SD 的倒数对采样点缩放。
    TVectorD vec_training_sd(kSamples), vec_inverse_sd(kSamples);
    int n_active_samples = 0;
    for (int i_t = 0; i_t < kSamples; ++i_t) {
        const double variance = mat_vwave_training(i_t, i_t);
        if (!std::isfinite(variance) || variance < 0.) {
            std::cerr << "训练方差无效，时间 " << 25 * (i_t + 1) << " ns\n";
            TNamed("failure_reason", Form("训练方差无效，时间 %d ns", 25 * (i_t + 1))).Write();
            return;
        }
        vec_training_sd[i_t] = std::sqrt(variance);
        if (vec_training_sd[i_t] > 0.) {
            vec_inverse_sd[i_t] = 1. / vec_training_sd[i_t];
            ++n_active_samples;
        }
    }
    // 把训练 SD 的倒数写入对角元，零方差点取零。
    TMatrixDDiag{mat_s_inverse} = vec_inverse_sd;
    const TMatrixD mat_rwave_training = mat_s_inverse * mat_vwave_training * mat_s_inverse;
    vec_training_sd.Write("training_time_SD");
    mat_rwave_training.Write("Rwave_training");
    TParameter<int>("active_time_bins", n_active_samples).Write();
    TNamed("standardization", "训练和验证均使用训练 SD。负或非有限训练方差停止。"
                              "零方差采样的标准化值为零，扣除主成分后保留该点原残差。"
                              "得分无量纲，残差和剩余方差恢复到原波形单位。").Write();

    TVectorD vec_lambda(kSamples); // 训练特征值，按方差降序排列。
    TMatrixD mat_upca(kSamples, kSamples); // 每列为一个 27 点单位长度的训练主成分。
    const TMatrixDSym mat_symmetric_training(kSamples, mat_rwave_training.GetMatrixArray());
    const TMatrixDSymEigen decomposition(mat_symmetric_training);
    const auto& eigenvalues = decomposition.GetEigenValues();
    const auto& eigenvectors = decomposition.GetEigenVectors();
    if (!SimAnalysis::Finite(eigenvalues)) {
        std::cerr << "训练相关矩阵特征值含非有限值\n";
        TNamed("failure_reason", "训练相关矩阵特征值含非有限值").Write();
        return;
    }
    std::array<int, kSamples> vec_component_order;
    std::iota(vec_component_order.begin(), vec_component_order.end(), 0);
    std::sort(vec_component_order.begin(), vec_component_order.end(), [&](int i_a, int i_b) { return eigenvalues[i_a] > eigenvalues[i_b]; });

    const double min_eigenvalue = -1.e-12 * std::abs(eigenvalues[vec_component_order[0]]); // 旧 PCA 的舍入容差。
    for (int i_pc = 0; i_pc < kSamples; ++i_pc) {
        vec_lambda[i_pc] = eigenvalues[vec_component_order[i_pc]];
        if (vec_lambda[i_pc] < min_eigenvalue) {
            std::cerr << "训练相关矩阵特征值低于负值容差，PC" << i_pc + 1 << '\n';
            TNamed("failure_reason", Form("训练相关矩阵特征值低于负值容差，PC%d", i_pc + 1)).Write();
            return;
        }
        TVectorD vec_component(TMatrixDColumn_const(eigenvectors, vec_component_order[i_pc])); // 独立复制后统一符号。
        int peak_index = 0;
        for (int i_t2 = 1; i_t2 < kSamples; ++i_t2) {
            if (std::abs(vec_component[i_t2]) > std::abs(vec_component[peak_index]))
                peak_index = i_t2;
        }
        if (vec_component[peak_index] < 0.)
            vec_component *= -1.;
        TMatrixDColumn(mat_upca, i_pc) = vec_component;
    }

    // ===== 3. 保存训练主成分 =====
    if (vec_lambda.Write("training_eigenvalues") <= 0 || mat_upca.Write("training_components") <= 0 ||
        output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法保存 PCA 基底：" << output_file << '\n';
        return;
    }
    solve_status.SetTitle("success");
    solve_status.Write("", TObject::kOverwrite);
}
