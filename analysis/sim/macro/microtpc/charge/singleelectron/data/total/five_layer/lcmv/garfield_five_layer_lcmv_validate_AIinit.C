#include "../../../../../../../../pubilc/MatrixUtils.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <algorithm>
#include <iostream>

// validation.root 为固定模型对应发射层的奇数事例，max_entries=0 使用全部验证事例。
void garfield_five_layer_lcmv_validate_AIinit(const char* model_file, const char* validation_file,
                                             const char* output_file, Long64_t max_entries = 0) {
    // ===== 1. 读取固定模型和独立验证波形 =====
    constexpr int kLayers = 5, kSamples = 28;
    TFile model_input(model_file, "READ"), validation_input(validation_file, "READ");
    const auto* fit_status = model_input.Get<TNamed>("data/solve_status");
    const auto* layer_param = model_input.Get<TParameter<int>>("data/training_layer");
    const auto* M = model_input.Get<TMatrixD>("data/X_center/M");
    const auto* A = model_input.Get<TMatrixD>("data/X_center/A");
    const auto* vec_bias = model_input.Get<TVectorD>("data/X_center/waveform_bias");
    const auto* mat_vcharge_model = model_input.Get<TMatrixD>("data/X_center/Vcharge_model");
    auto* validation_tree = validation_input.Get<TTree>("modes/X_center/validation");
    if (!fit_status || TString(fit_status->GetTitle()) != "success" || !layer_param || !M || !A ||
        !vec_bias || !mat_vcharge_model || !validation_tree) {
        std::cerr << "无法读取成功的五层 LCMV 模型或验证输入。\n";
        return;
    }
    const Long64_t validation_count = max_entries == 0 ? validation_tree->GetEntries()
                                          : std::min(max_entries, validation_tree->GetEntries());
    if (validation_count < 2) {
        std::cerr << "五层 LCMV 至少需要两条验证事例。\n";
        return;
    }
    const int emission_layer = layer_param->GetVal();
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建五层 LCMV 验证结果：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed solve_status("solve_status", "failed");
    solve_status.Write();
    TNamed("model_file", model_file).Write();
    TNamed("validation_file", validation_file).Write();
    TNamed("covariance_source", "observed_training_waveform").Write();
    TParameter<int>("true_layer", emission_layer).Write();
    TParameter<Long64_t>("validation_count", validation_count).Write();
    TNamed("definition", "五层 LCMV 固定权重验证。观测 y 扣训练残差偏置后一次乘 M。"
                         "五层带符号求和，真值仅用于验证评分。").Write();
    data->mkdir("X_center")->mkdir("LCMV")->cd();

    // ===== 2. 一次重建五层电荷并保存逐事例残差 =====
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
    TTree events("events", "五层 LCMV 独立验证结果");
    events.Branch("event", &event);
    events.Branch("ne", &ne);
    events.Branch("charge", charge, "charge[5]/D"); // 五层带符号电荷，单位为电子。
    events.Branch("charge_residual", charge_residual, "charge_residual[5]/D");
    events.Branch("total_charge", &total_charge);
    events.Branch("total_charge_residual", &total_residual);
    events.Branch("waveform_residual", waveform_residual, "waveform_residual[28]/D"); // 模拟幅度。
    TMatrixD mat_truth(validation_count, kLayers + 1), mat_reconstructed(validation_count, kLayers + 1);
    TMatrixD mat_waveform_residuals(validation_count, kSamples);
    for (Long64_t i_evt = 0; i_evt < validation_count; ++i_evt) {
        if (validation_tree->GetEntry(i_evt) <= 0) {
            std::cerr << "无法读取五层 LCMV 验证事例，条目 " << i_evt << '\n';
            return;
        }
        const TVectorD q = (*M) * (*total_signal_ptr - *vec_bias);
        const TVectorD vec_fitted = *vec_bias + (*A) * q;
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
    mat_vcharge_model->Write("Vcharge_model");
    SimAnalysis::Correlation(*mat_vcharge_model).Write("Rcharge_model");
    TParameter<double>("total_charge_model_variance", mat_vcharge_model->Sum()).Write();
    SimAnalysis::Covariance(mat_reconstructed.GetSub(0, validation_count - 1, 0, kLayers - 1)).Write("Vcharge_output_validation");
    SimAnalysis::Covariance(mat_waveform_residuals).Write("Vwave_validation_residual");
    if (events.Write() <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存五层 LCMV 验证结果。\n";
        return;
    }
    data->cd();
    solve_status.SetTitle("success");
    solve_status.Write("", TObject::kOverwrite);
}
