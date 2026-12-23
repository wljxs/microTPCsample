#include "../../../../../../../pubilc/MatrixUtils.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <iostream>

// 读 training.root 的 modes/X_center/training。ne（int）为正，total_signal 是 28 点模式总观测。
// 输入已按偶数事例选好训练样本。波形为 50 ns 整形、25 ns 采样的 0–675 ns，总信号取筛选前的和。
// 调用者保证训练事例至少两条。输出以 CREATE 写入。
void garfield_total_calibration_AIinit(const char* training_file, const char* output_file) {
    // ===== 1. 读训练波形，累加总信号和 ne =====
    TFile input(training_file, "READ");
    if (input.IsZombie()) {
        std::cerr << "无法打开训练文件：" << training_file << '\n';
        return;
    }
    constexpr int kSamples = 28;
    auto* training = input.Get<TTree>("modes/X_center/training");
    int ne = 0;
    TVectorD vec_total_waveform(kSamples);
    auto* total_signal_ptr = &vec_total_waveform;
    training->SetBranchStatus("*", 0);
    training->SetBranchStatus("ne", 1);
    training->SetBranchStatus("total_signal", 1);
    training->SetBranchAddress("ne", &ne);
    training->SetBranchAddress("total_signal", &total_signal_ptr);
    const Long64_t n_training_events = training->GetEntries();
    TVectorD vec_total_waveform_sum(kSamples);
    double training_ne_sum = 0.;
    for (Long64_t i_evt = 0; i_evt < n_training_events; ++i_evt) {
        if (training->GetEntry(i_evt) <= 0 || !SimAnalysis::Finite(*total_signal_ptr)) {
            std::cerr << "无法读取有效训练波形，条目 " << i_evt << '\n';
            return;
        }
        vec_total_waveform_sum += *total_signal_ptr;
        training_ne_sum += ne;
    }

    // ===== 2. 标定单位电子响应和训练残差协方差 =====
    // 【定义】vec_unit_ne_response 为训练波形和除以同批 ne 之和，单位为模拟幅度/电子。
    const TVectorD vec_unit_ne_response = (1. / training_ne_sum) * vec_total_waveform_sum;
    TVectorD vec_mean_training_residual(kSamples);
    std::vector<TVectorD> vec_training_residuals;
    vec_training_residuals.reserve(n_training_events);
    for (Long64_t i_evt = 0; i_evt < n_training_events; ++i_evt) {
        if (training->GetEntry(i_evt) <= 0) {
            std::cerr << "无法重读训练波形，条目 " << i_evt << '\n';
            return;
        }
        const TVectorD vec_residual = *total_signal_ptr - double(ne) * vec_unit_ne_response;
        vec_training_residuals.push_back(vec_residual);
        vec_mean_training_residual += vec_residual;
    }
    training->ResetBranchAddresses();
    vec_mean_training_residual *= 1. / n_training_events;
    // 【定义】mat_vwave_training 为 28×28 中心化训练残差协方差，单位为模拟幅度的平方。
    TMatrixD mat_vwave_training(kSamples, kSamples);
    for (const auto& vec_residual : vec_training_residuals)
        mat_vwave_training.Rank1Update(vec_residual - vec_mean_training_residual, 1.);
    mat_vwave_training *= 1. / (n_training_events - 1);

    // ===== 3. 保存训练响应、均值及协方差 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建标定文件：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("training_input_file", training_file).Write();
    TNamed("definition", "X_center 正 ne 偶数训练事例，使用筛选前的模式总波形。"
                         "响应为训练波形之和除以同批 ne 之和。残差为观测减 ne 乘响应。"
                         "训练残差协方差减本批残差均值，分母为 N-1。采样为 0–675 ns、间隔 25 ns。").Write();
    data->mkdir("X_center")->cd();
    const TVectorD vec_training_mean_waveform = (1. / n_training_events) * vec_total_waveform_sum;
    vec_training_mean_waveform.Write("training_mean_waveform");
    vec_unit_ne_response.Write("unit_ne_response");
    vec_mean_training_residual.Write("training_mean_residual");
    mat_vwave_training.Write("Vwave_training");
    TParameter<Long64_t>("training_count", n_training_events).Write();
    output.Close();
    if (output.TestBit(TFile::kWriteError))
        std::cerr << "标定文件写入失败：" << output_file << '\n';
}
