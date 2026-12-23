#include "../../../../../../../pubilc/MatrixUtils.h"

#include <TNamed.h>
#include <TSystem.h>

#include <array>
#include <iostream>

// 读取同一样本的标定、训练基底和验证残差文件。events 的 waveform_residual 为原单位的 28 点残差。
// 相关矩阵基底另含训练 SD。输出 25–675 ns 的得分和扣除后残差。
void garfield_total_pca_scores_AIinit(const char* calibration_file, const char* basis_file,
                                      const char* residual_file, const char* output_file) {
    // ===== 1. 读取训练基底、训练均值和验证残差 =====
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
    const TMatrixD mat_upca_transpose(TMatrixD::kTransposed, mat_upca);
    const TVectorD vec_mean_training_residual = calibration_input.Get<TVectorD>("data/X_center/training_mean_residual")->GetSub(1, 27);
    auto* validation_tree = residual_input.Get<TTree>("data/X_center/events");
    const Long64_t n_validation_events = validation_tree->GetEntries();

    const bool is_standardized = TString(basis_input.Get<TNamed>("data/pca_method")->GetTitle()) == "correlation";
    TMatrixD mat_s(kSamples, kSamples), mat_s_inverse(kSamples, kSamples);
    if (is_standardized) {
        const auto& vec_training_sd = *basis_input.Get<TVectorD>("data/X_center/training_time_SD");
        TVectorD vec_inverse_sd(kSamples);
        for (int i_t = 0; i_t < kSamples; ++i_t)
            vec_inverse_sd[i_t] = vec_training_sd[i_t] > 0. ? 1. / vec_training_sd[i_t] : 0.;
        // 写入对角元，供标准化投影和恢复原幅度。
        TMatrixDDiag{mat_s} = vec_training_sd;
        TMatrixDDiag{mat_s_inverse} = vec_inverse_sd;
    }

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建得分文件：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->mkdir("X_center")->cd();

    // ===== 2. 在固定训练方向上逐事例投影 =====
    int event_id = 0;
    int ne = 0;
    double input_residual[28]{};
    validation_tree->SetBranchStatus("*", 0);
    validation_tree->SetBranchStatus("event", 1);
    validation_tree->SetBranchStatus("ne", 1);
    validation_tree->SetBranchStatus("waveform_residual", 1);
    validation_tree->SetBranchAddress("event", &event_id);
    validation_tree->SetBranchAddress("ne", &ne);
    validation_tree->SetBranchAddress("waveform_residual", input_residual);
    // 前三个训练主成分乘回训练 SD，供原单位残差扣除。
    std::array<TVectorD, 3> vec_waveform_components;
    for (int i_pc = 0; i_pc < 3; ++i_pc) {
        const TVectorD vec_component(TMatrixDColumn_const(mat_upca, i_pc));
        vec_waveform_components[i_pc].ResizeTo(kSamples);
        vec_waveform_components[i_pc] = is_standardized ? TVectorD(mat_s * vec_component) : vec_component;
    }
    double score[kSamples]{};
    double residual_after3[kSamples]{};
    TTree t_scores("validation_scores", "独立验证事例的 PCA 得分和扣除后残差");
    t_scores.Branch("event", &event_id);
    t_scores.Branch("ne", &ne);
    t_scores.Branch("score", score, "score[27]/D");
    t_scores.Branch("residual_after3", residual_after3, "residual_after3[27]/D");
    for (Long64_t i_evt = 0; i_evt < n_validation_events; ++i_evt) {
        if (validation_tree->GetEntry(i_evt) <= 0) {
            std::cerr << "无法读取验证残差，条目 " << i_evt << '\n';
            return;
        }
        const TVectorD vec_residual(kSamples, input_residual + 1);
        TVectorD vec_centered_residual = vec_residual - vec_mean_training_residual;
        if (is_standardized)
            vec_centered_residual = mat_s_inverse * vec_centered_residual;
        const TVectorD vec_projection = mat_upca_transpose * vec_centered_residual;
        TVectorD vec_corrected(vec_residual);
        for (int i_pc = 0; i_pc < 3; ++i_pc)
            vec_corrected -= vec_projection[i_pc] * vec_waveform_components[i_pc];
        if (!SimAnalysis::Finite(vec_projection) || !SimAnalysis::Finite(vec_corrected)) {
            std::cerr << "事例 " << event_id << " 的 PCA 投影无效\n";
            return;
        }
        for (int i_t = 0; i_t < kSamples; ++i_t) {
            score[i_t] = vec_projection.GetMatrixArray()[i_t];
            residual_after3[i_t] = vec_corrected.GetMatrixArray()[i_t];
        }
        if (t_scores.Fill() < 0) {
            std::cerr << "无法写入 PCA 得分，事例 " << event_id << '\n';
            return;
        }
    }
    validation_tree->ResetBranchAddresses();

    // ===== 3. 保存得分及扣除前 3 个 PC 后的数值 =====
    if (t_scores.Write() <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法保存验证得分：" << output_file << '\n';
        return;
    }
    data->cd();
    TNamed("calibration_file", calibration_file).Write();
    TNamed("basis_file", basis_file).Write();
    TNamed("residual_input_file", residual_file).Write();
    TNamed("definition", "25–675 ns 的 27 点。验证按训练基底投影，扣除前三个主成分后保留训练均值。"
                         "相关矩阵基底的得分无量纲，扣除后的波形残差为原波形单位。").Write();
}
