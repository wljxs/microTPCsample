#include "../../../../../../../pubilc/MatrixUtils.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <iostream>

// 读取同一样本的标定、训练基底和验证残差文件。
// 使用 25–675 ns 的训练基底、均值和样本协方差。输入至少两条训练和验证事例，相关矩阵基底另含训练 SD。
void garfield_total_pca_variance_AIinit(const char* calibration_file, const char* basis_file,
                                        const char* residual_file, const char* output_file) {
    // ===== 1. 读取训练基底、均值和协方差 =====
    TFile basis_input(basis_file, "READ");
    TFile residual_input(residual_file, "READ");
    if (basis_input.IsZombie() || residual_input.IsZombie()) {
        std::cerr << "无法打开基底或验证残差文件：" << basis_file << "，" << residual_file << '\n';
        return;
    }
    TFile calibration_input(calibration_file, "READ");
    if (calibration_input.IsZombie()) {
        std::cerr << "无法打开标定文件：" << calibration_file << '\n';
        return;
    }
    const auto* solve_status = basis_input.Get<TNamed>("data/X_center/solve_status");
    if (TString(solve_status->GetTitle()) != "success") {
        std::cerr << "PCA 基底求解未成功：" << basis_file << '\n';
        return;
    }
    constexpr int kSamples = 27;
    const auto& mat_upca = *basis_input.Get<TMatrixD>("data/X_center/training_components");
    // 独立复制原矩阵和向量的下标 1–27。
    const TMatrixD mat_vwave_training = calibration_input.Get<TMatrixD>("data/X_center/Vwave_training")->GetSub(1, 27, 1, 27);
    const TMatrixD mat_vwave_validation = residual_input.Get<TMatrixD>("data/X_center/Vwave_validation")->GetSub(1, 27, 1, 27);
    const TVectorD vec_mean_training_residual = calibration_input.Get<TVectorD>("data/X_center/training_mean_residual")->GetSub(1, 27);
    const TVectorD vec_mean_validation_residual = residual_input.Get<TVectorD>("data/X_center/mean_residual")->GetSub(1, 27);
    const Long64_t n_training_events = calibration_input.Get<TParameter<Long64_t>>("data/X_center/training_count")->GetVal();
    const Long64_t n_validation_events = residual_input.Get<TParameter<Long64_t>>("data/X_center/validation_count")->GetVal();

    const bool is_standardized = TString(basis_input.Get<TNamed>("data/pca_method")->GetTitle()) == "correlation";
    TMatrixD mat_s(kSamples, kSamples), mat_s_inverse(kSamples, kSamples);
    if (is_standardized) {
        const auto& vec_training_sd = *basis_input.Get<TVectorD>("data/X_center/training_time_SD");
        TVectorD vec_inverse_sd(kSamples);
        for (int i_t = 0; i_t < kSamples; ++i_t)
            vec_inverse_sd[i_t] = vec_training_sd[i_t] > 0. ? 1. / vec_training_sd[i_t] : 0.;
        TMatrixDDiag{mat_s} = vec_training_sd;
        TMatrixDDiag{mat_s_inverse} = vec_inverse_sd;
    }

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建方差统计文件：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->mkdir("X_center")->cd();

    // ===== 2. 在原波形单位下，计算 K=0–27 的剩余方差 =====
    int removed_components = 0;
    int sample_kind = 0; // 0 为训练，1 为验证。
    Long64_t count = 0;
    double total_variance = 0., remaining_fraction = 0.;
    double mean_time_variance = 0., centered_wave_rms = 0., bias_rms = 0., waveform_rmse = 0.;
    TTree t_summary("variance_summary", "扣除前 K 个训练主成分后的残差统计");
    t_summary.Branch("sample_kind", &sample_kind);
    t_summary.Branch("removed_components", &removed_components);
    t_summary.Branch("count", &count);
    t_summary.Branch("total_variance", &total_variance);
    t_summary.Branch("remaining_variance_fraction", &remaining_fraction);
    t_summary.Branch("mean_time_variance", &mean_time_variance);
    t_summary.Branch("centered_wave_rms", &centered_wave_rms);
    t_summary.Branch("bias_rms", &bias_rms);
    t_summary.Branch("waveform_rmse", &waveform_rmse);
    double original_trace[2]{};
    TMatrixD mat_p(kSamples, kSamples); // 扣除算子，初值为单位矩阵。
    mat_p.UnitMatrix();
    for (int i_pc = 0; i_pc <= kSamples; ++i_pc) {
        if (i_pc > 0) {
            const TVectorD vec_component(TMatrixDColumn_const(mat_upca, i_pc - 1));
            mat_p.Rank1Update(vec_component, -1.); // 原地减去新增扣除的主成分外积。
        }
        TMatrixD mat_t(mat_p);
        if (is_standardized && i_pc > 0) {
            mat_t.UnitMatrix();
            const TMatrixD mat_removed = mat_t - mat_p;
            mat_t -= mat_s * mat_removed * mat_s_inverse; // 将标准化空间的扣除换回原波形单位。
        }
        const TMatrixD mat_t_transpose(TMatrixD::kTransposed, mat_t);
        removed_components = i_pc;
        for (sample_kind = 0; sample_kind < 2; ++sample_kind) {
            const bool is_training = sample_kind == 0;
            const TMatrixD& mat_vbefore = is_training ? mat_vwave_training : mat_vwave_validation;
            const TVectorD& vec_mean_before = is_training ? vec_mean_training_residual : vec_mean_validation_residual;
            count = is_training ? n_training_events : n_validation_events;
            const TMatrixD mat_vafter = mat_t * mat_vbefore * mat_t_transpose;
            const TVectorD vec_mean_after = vec_mean_training_residual + mat_t * (vec_mean_before - vec_mean_training_residual);
            total_variance = std::max(0., TVectorD(TMatrixDDiag_const(mat_vafter)).Sum());
            if (i_pc == 0)
                original_trace[sample_kind] = total_variance;
            remaining_fraction = original_trace[sample_kind] > 0. ? total_variance / original_trace[sample_kind] : 0.;
            mean_time_variance = total_variance / kSamples;
            centered_wave_rms = std::sqrt(mean_time_variance);
            bias_rms = std::sqrt(vec_mean_after.Norm2Sqr() / kSamples);
            waveform_rmse = std::sqrt((count - 1.) / count * mean_time_variance + bias_rms * bias_rms);
            if (t_summary.Fill() < 0) {
                std::cerr << "无法写入剩余方差统计，K=" << i_pc << '\n';
                return;
            }
            if (i_pc <= 3 && (!is_training || i_pc > 0))
                mat_vafter.Write(Form("Vwave_%s_after_K%d", is_training ? "training" : "validation", i_pc));
            if (!is_training && i_pc <= 3)
                vec_mean_after.Write(Form("mean_validation_after_K%d", i_pc));
        }
    }

    // ===== 3. 保存剩余方差统计 =====
    if (t_summary.Write() <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法保存剩余方差统计\n";
        return;
    }

    data->cd();
    TNamed("calibration_file", calibration_file).Write();
    TNamed("basis_file", basis_file).Write();
    TNamed("residual_input_file", residual_file).Write();
    TNamed("definition", "25–675 ns 的 27 点。总方差为扣除后的协方差迹，最小按 0 计。"
                         "基准迹为 0 时剩余比例记 0。sample_kind=0/1 是训练/验证。").Write();
}
