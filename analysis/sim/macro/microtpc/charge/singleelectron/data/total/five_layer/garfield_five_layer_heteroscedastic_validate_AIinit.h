#ifndef GARFIELD_FIVE_LAYER_HETEROSCEDASTIC_VALIDATE_AIINIT_H
#define GARFIELD_FIVE_LAYER_HETEROSCEDASTIC_VALIDATE_AIINIT_H

#include "../../../../../../../pubilc/MatrixUtils.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <algorithm>
#include <iostream>

namespace FiveLayer {
// 输入收敛的五层异方差模型及同一发射层的 X_center 正 ne 奇数验证事例。
// max_entries=0 使用全部验证事例。
inline void validate_heteroscedastic(const char* model_file, const char* validation_file, const char* output_file,
                                   Long64_t max_entries, bool use_observed_covariance) {
    // ===== 1. 读取固定模型和独立验证波形 =====
    constexpr int kLayers = 5, kSamples = 28;
    TFile model_input(model_file, "READ"), validation_input(validation_file, "READ");
    const auto* fit_status = model_input.Get<TNamed>("data/X_center/solve_status");
    const auto* layer_param = model_input.Get<TParameter<int>>("data/training_layer");
    const auto* M0 = model_input.Get<TMatrixD>("data/X_center/M_initial");
    const auto* V0 = model_input.Get<TMatrixD>(use_observed_covariance ? "data/X_center/V0_observed" : "data/X_center/V0_residual");
    const auto* V2 = model_input.Get<TMatrixD>(use_observed_covariance ? "data/X_center/V2_observed" : "data/X_center/V2_residual");
    const auto* A = model_input.Get<TMatrixD>("data/X_center/A");
    const auto* bias = model_input.Get<TVectorD>("data/X_center/waveform_bias");
    const auto* mat_vwave_residual = model_input.Get<TMatrixD>("data/X_center/Vwave_training_residual");
    const auto* charge_tolerance = model_input.Get<TParameter<double>>("data/X_center/charge_tolerance");
    const auto* max_iterations = model_input.Get<TParameter<int>>("data/X_center/max_iterations");
    auto* validation_tree = validation_input.Get<TTree>("modes/X_center/validation");
    if (!fit_status || TString(fit_status->GetTitle()) != "success" || !layer_param || !M0 || !A || !bias || !V0 || !V2 ||
        !mat_vwave_residual || !charge_tolerance || !max_iterations || !validation_tree) {
        std::cerr << "无法读取成功的五层异方差模型或验证输入。\n";
        return;
    }
    const Long64_t validation_count = max_entries == 0 ? validation_tree->GetEntries()
                                          : std::min(max_entries, validation_tree->GetEntries());
    if (validation_count < 2) {
        std::cerr << "五层异方差重建至少需要两条验证事例。\n";
        return;
    }
    const int emission_layer = layer_param->GetVal();
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建五层异方差验证结果：" << output_file << '\n';
        return;
    }
    auto* data_directory = output.mkdir("data");
    data_directory->cd();
    TNamed solve_status("solve_status", "failed");
    solve_status.Write();
    TNamed("model_file", model_file).Write();
    TNamed("validation_file", validation_file).Write();
    TNamed("covariance_source", use_observed_covariance ? "conditional_observed_training_waveform"
                                                     : "conditional_training_truth_residual").Write();
    TParameter<int>("true_layer", emission_layer).Write();
    TParameter<Long64_t>("validation_count", validation_count).Write();
    TNamed("definition", "五层异方差重建。观测先扣固定训练偏置，初值为同方差 LCMV。"
                         "按五层带符号总电荷代入 V0+Q²V2，用 WhitenWithExactConstraints 迭代。"
                         "五层最大电荷变化达阈值后，才用真值评分。").Write();
    data_directory->mkdir("X_center")->mkdir(use_observed_covariance ? "Heteroscedastic_LCMV" : "Heteroscedastic_GLS")->cd();

    // ===== 2. 固定协方差系数，逐事例迭代五层电荷 =====
    int event = 0, ne = 0;
    TVectorD* total_signal_ptr = nullptr;
    validation_tree->SetBranchStatus("*", 0);
    validation_tree->SetBranchStatus("event", 1);
    validation_tree->SetBranchStatus("ne", 1);
    validation_tree->SetBranchStatus("total_signal", 1);
    validation_tree->SetBranchAddress("event", &event);
    validation_tree->SetBranchAddress("ne", &ne);
    validation_tree->SetBranchAddress("total_signal", &total_signal_ptr);
    double charge[kLayers]{}, charge_residual[kLayers]{}, waveform_residual[kSamples]{};
    double total_charge = 0., total_residual = 0.;
    int weight_updates = 0;
    double initial_total = 0., weight_total = 0., charge_change = 0.;
    TTree events("events", "五层异方差独立验证结果");
    events.Branch("event", &event);
    events.Branch("ne", &ne);
    events.Branch("charge", charge, "charge[5]/D"); // 五层带符号电荷，单位为电子。
    events.Branch("charge_residual", charge_residual, "charge_residual[5]/D");
    events.Branch("total_charge", &total_charge);
    events.Branch("total_charge_residual", &total_residual);
    events.Branch("initial_total_charge", &initial_total);
    events.Branch("weight_total_charge", &weight_total);
    events.Branch("weight_updates", &weight_updates);
    events.Branch("max_charge_change", &charge_change);
    events.Branch("waveform_residual", waveform_residual, "waveform_residual[28]/D"); // 模拟幅度。
    TMatrixD mat_truth(validation_count, kLayers + 1), mat_reconstructed(validation_count, kLayers + 1);
    TMatrixD mat_waveform_residuals(validation_count, kSamples);
    TMatrixD mat_vcharge_model(kLayers, kLayers); // 对最后一次更新权重传播的训练残差协方差取事例均值。
    for (Long64_t i_evt = 0; i_evt < validation_count; ++i_evt) {
        if (validation_tree->GetEntry(i_evt) <= 0) {
            std::cerr << "无法读取五层异方差验证事例，条目 " << i_evt << '\n';
            return;
        }
        const TVectorD vec_centered = *total_signal_ptr - *bias;
        TVectorD q = (*M0) * vec_centered;
        initial_total = q.Sum();
        TMatrixD mat_m(kLayers, kSamples);
        for (weight_updates = 1; weight_updates <= max_iterations->GetVal(); ++weight_updates) {
            weight_total = q.Sum();
            const TMatrixD mat_vwave = (*V0) + (weight_total * weight_total) * (*V2);
            const auto gls_result = SimAnalysis::WhitenWithExactConstraints(*A, mat_vwave);
            mat_m = gls_result.M;
            const TVectorD vec_next_charge = mat_m * vec_centered;
            if (!SimAnalysis::Finite(vec_next_charge))
                throw std::runtime_error(Form("验证电荷非有限，事例 %d", event));
            charge_change = (vec_next_charge - q).NormInf();
            q = vec_next_charge;
            if (charge_change <= charge_tolerance->GetVal())
                break;
        }
        if (weight_updates > max_iterations->GetVal()) {
            data_directory->cd();
            TNamed("failure_reason", "达到验证更新上限，电荷未收敛").Write();
            TParameter<int>("failed_event", event).Write();
            TParameter<Long64_t>("converged_events", i_evt).Write();
            TParameter<double>("failed_charge_change", charge_change).Write();
            std::cerr << "验证电荷未收敛，事例 " << event << "，末次变化 " << charge_change << '\n';
            return;
        }
        mat_vcharge_model += mat_m * (*mat_vwave_residual) * TMatrixD(TMatrixD::kTransposed, mat_m);
        const TVectorD vec_fitted = *bias + (*A) * q;
        const TVectorD vec_residual = *total_signal_ptr - vec_fitted;
        if (!SimAnalysis::Finite(q) || !SimAnalysis::Finite(vec_residual)) {
            std::cerr << "电荷或波形残差非有限，事例 " << event << '\n';
            return;
        }
        mat_truth(i_evt, emission_layer) = ne;
        mat_truth(i_evt, kLayers) = ne;
        total_charge = q.Sum();
        total_residual = total_charge - ne;
        mat_reconstructed(i_evt, kLayers) = total_charge;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
            charge[i_layer] = q[i_layer];
            charge_residual[i_layer] = q[i_layer] - mat_truth(i_evt, i_layer);
            mat_reconstructed(i_evt, i_layer) = q[i_layer];
        }
        for (int i_sample = 0; i_sample < kSamples; ++i_sample)
            waveform_residual[i_sample] = vec_residual.GetMatrixArray()[i_sample];
        TMatrixDRow(mat_waveform_residuals, i_evt) = vec_residual;
        if (events.Fill() < 0) {
            std::cerr << "无法保存验证事例：" << event << '\n';
            return;
        }
    }
    validation_tree->ResetBranchAddresses();

    // ===== 3. 保存五层及总量评分和绘图所需模型统计 =====
    const auto stats = SimAnalysis::SummarizeErrors(mat_reconstructed, mat_truth);
    stats.bias.Write("charge_residual_bias");
    stats.stddev.Write("charge_residual_sd");
    stats.rmse.Write("charge_residual_rmse");
    // 复制残差矩阵前五层，总量的 SD 另存在统计向量最后一项。
    const TMatrixD mat_vcharge_residual = stats.covariance.GetSub(0, kLayers - 1, 0, kLayers - 1);
    mat_vcharge_residual.Write("Vcharge_residual");
    SimAnalysis::Correlation(mat_vcharge_residual).Write("Rcharge_residual");
    mat_vcharge_model *= 1. / validation_count;
    mat_vcharge_model.Write("Vcharge_model");
    SimAnalysis::Correlation(mat_vcharge_model).Write("Rcharge_model");
    TParameter<double>("total_charge_model_variance", mat_vcharge_model.Sum()).Write();
    SimAnalysis::Covariance(mat_reconstructed.GetSub(0, validation_count - 1, 0, kLayers - 1)).Write("Vcharge_output_validation");
    SimAnalysis::Covariance(mat_waveform_residuals).Write("Vwave_validation_residual");
    if (events.Write() <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存五层异方差验证结果。\n";
        return;
    }
    data_directory->cd();
    solve_status.SetTitle("success");
    solve_status.Write("", TObject::kOverwrite);
}
}

#endif
