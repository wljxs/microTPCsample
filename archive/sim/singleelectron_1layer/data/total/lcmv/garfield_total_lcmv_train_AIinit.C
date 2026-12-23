#include "../../../../../../analysis/sim/public/MatrixUtils.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <iostream>

// 读取同一批训练事例的 training.root 和总波形标定。X_center 总波形有 28 点，
// 采样为 0–675 ns、间隔 25 ns。训练至少两条。
void garfield_total_lcmv_train_AIinit(const char* training_file, const char* calibration_file,
                                      const char* output_file) {
    // ===== 1. 读取训练观测波形和单位电子响应 =====
    TFile training_input(training_file, "READ");
    TFile calibration_input(calibration_file, "READ");
    if (training_input.IsZombie() || calibration_input.IsZombie()) {
        std::cerr << "无法打开训练波形或标定文件：" << training_file << "，" << calibration_file << '\n';
        return;
    }
    constexpr int kSamples = 28;
    auto* training_tree = training_input.Get<TTree>("modes/X_center/training");
    TVectorD vec_observed(kSamples);
    auto* total_signal_ptr = &vec_observed;
    training_tree->SetBranchStatus("*", 0);
    training_tree->SetBranchStatus("total_signal", 1);
    training_tree->SetBranchAddress("total_signal", &total_signal_ptr);
    const Long64_t n_events = training_tree->GetEntries();
    TMatrixD mat_training_waveforms(n_events, kSamples); // 每行为一个训练事例的观测总波形。
    for (Long64_t i_evt = 0; i_evt < n_events; ++i_evt) {
        if (training_tree->GetEntry(i_evt) <= 0 || !SimAnalysis::Finite(*total_signal_ptr)) {
            std::cerr << "无法读取有效训练波形，条目 " << i_evt << '\n';
            return;
        }
        TMatrixDRow(mat_training_waveforms, i_evt) = *total_signal_ptr; // 将本事例的 28 点复制到对应行。
    }
    training_tree->ResetBranchAddresses();
    TMatrixD mat_a(kSamples, 1); // 【定义】本列是单电子数的总波形响应，单位为模拟幅度/电子。
    TMatrixDColumn(mat_a, 0) = *calibration_input.Get<TVectorD>("data/X_center/unit_ne_response");

    // ===== 2. 计算边际协方差并用现有 GLS 白化求解 =====
    // 【定义】mat_vwave 为 28×28 训练观测波形的样本协方差。各点减训练观测均值，分母为 N−1。
    const TMatrixD mat_vwave = SimAnalysis::Covariance(mat_training_waveforms);
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建LCMV 模型文件：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("training_input_file", training_file).Write();
    TNamed("calibration_file", calibration_file).Write();
    TNamed("definition", "X_center 训练观测总波形边际协方差使用 0–675 ns 的 28 点、25 ns 间隔，"
                         "减观测均值，分母为 N−1。使用 SimAnalysis::WhitenWithExactConstraints 求权重，"
                         "有响应的零方差采样作为精确条件，正方差采样用于白化。").Write();
    data->mkdir("X_center")->cd();
    TNamed solve_status("solve_status", "failed");
    solve_status.Write();
    const auto gls_result = SimAnalysis::WhitenWithExactConstraints(mat_a, mat_vwave);

    // ===== 3. 保存训练结果 =====
    // M 为 1×28 的电荷重建矩阵。它所传播的是观测协方差，输出方差含训练样本的电荷涨落。
    mat_a.Write("A");
    mat_vwave.Write("Vwave_observed_training");
    gls_result.C.Write("Vcharge_output_training");
    TParameter<Long64_t>("training_count", n_events).Write();
    if (gls_result.M.Write("M") <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法保存LCMV 模型：" << output_file << '\n';
        return;
    }
    solve_status.SetTitle("success");
    solve_status.Write("", TObject::kOverwrite);
}
