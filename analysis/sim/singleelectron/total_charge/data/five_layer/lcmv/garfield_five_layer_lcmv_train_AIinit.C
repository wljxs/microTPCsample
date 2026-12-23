#include "../../../../../public/total_charge_solvers/lcmv_solver_AIinit.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <iostream>

// training.root 为指定发射层的偶数事例。响应文件含五列 A 及各层训练残差统计。
void garfield_five_layer_lcmv_train_AIinit(const char* training_file, const char* response_file,
                                          const char* output_file, int training_layer) {
    // ===== 1. 读取同层的训练观测总波形和五层响应 =====
    constexpr int kSamples = 28;
    TFile training_input(training_file, "READ"), response_input(response_file, "READ");
    auto* training_tree = training_input.Get<TTree>("modes/X_center/training");
    const auto* A = response_input.Get<TMatrixD>("data/X_center/A");
    const TString layer_path = TString::Format("data/X_center/tier%d", training_layer);
    const auto* vec_bias = response_input.Get<TVectorD>(layer_path + "/training_mean_residual");
    const auto* mat_vwave_residual = response_input.Get<TMatrixD>(layer_path + "/Vwave_training");
    if (!training_tree || training_tree->GetEntries() < 2 || !A || !vec_bias || !mat_vwave_residual) {
        std::cerr << "无法读取五层 LCMV 训练波形和标定。\n";
        return;
    }
    TVectorD* total_signal_ptr = nullptr;
    training_tree->SetBranchStatus("*", 0);
    training_tree->SetBranchStatus("total_signal", 1);
    training_tree->SetBranchAddress("total_signal", &total_signal_ptr);
    const Long64_t training_count = training_tree->GetEntries();
    TMatrixD mat_training_waveforms(training_count, kSamples); // 每一行是一个训练事例的 28 点观测总波形。
    for (Long64_t i_evt = 0; i_evt < training_count; ++i_evt) {
        if (training_tree->GetEntry(i_evt) <= 0 || !SimAnalysis::Finite(*total_signal_ptr)) {
            std::cerr << "无法读取训练波形，条目 " << i_evt << '\n';
            return;
        }
        TMatrixDRow(mat_training_waveforms, i_evt) = *total_signal_ptr;
    }
    training_tree->ResetBranchAddresses();

    // ===== 2. 用中心化观测波形的边际协方差直接做 GLS =====
    // 【定义】Vwave 为 28×28 的观测总波形样本协方差，减训练观测均值，分母为 N−1。
    const TMatrixD Vwave = SimAnalysis::Covariance(mat_training_waveforms);
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建五层 LCMV 模型：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed solve_status("solve_status", "failed");
    solve_status.Write();
    TNamed("training_file", training_file).Write();
    TNamed("response_file", response_file).Write();
    TParameter<int>("training_layer", training_layer).Write();
    TParameter<Long64_t>("training_count", training_count).Write();
    TNamed("definition", "X_center 的 28 点训练观测总波形，去训练均值后用 N−1 分母估计边际协方差。"
                         "有响应的零方差采样作为精确条件，正方差采样白化后求固定矩阵 M。"
                         "精确响应秩阈值为最大奇异值乘矩阵最大尺寸乘 2.3e-16。"
                         "训练真值残差协方差只用于传播验证误差参考。").Write();
    const auto lcmv_model = SimAnalysis::total_charge::BuildLcmvChargeModel(*A, Vwave, true);

    // ===== 3. 保存固定重建和误差参考 =====
    data->mkdir("X_center")->cd();
    const TMatrixD mat_vcharge_model =
        lcmv_model.gls.mat_m * *mat_vwave_residual * TMatrixD(TMatrixD::kTransposed, lcmv_model.gls.mat_m);
    A->Write("A");
    vec_bias->Write("waveform_bias");
    Vwave.Write("Vwave_observed_training");
    lcmv_model.gls.mat_c.Write("Vcharge_output_training");
    mat_vcharge_model.Write("Vcharge_model");
    if (lcmv_model.gls.mat_m.Write("M") <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法保存五层 LCMV 权重：" << output_file << '\n';
        return;
    }
    data->cd();
    solve_status.SetTitle("success");
    solve_status.Write("", TObject::kOverwrite);
}
