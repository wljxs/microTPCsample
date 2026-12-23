#include "../../../../../../../pubilc/MatrixUtils.h"

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <algorithm>
#include <iostream>

// validation.root 来自指定发射层。pooled 选择五层合并标定，0 条上限表示全量验证。
void garfield_five_layer_reconstruct_AIinit(const char* response_file, const char* validation_file,
                                           const char* output_file, int validation_layer,
                                           bool pooled, Long64_t max_entries = 0) {
    constexpr int kSamples = 28, kLayers = 5, kTotalColumn = 5;
    // ===== 1. 读取响应和独立验证事例 =====
    TFile response_input(response_file, "READ"), validation_input(validation_file, "READ");
    const auto* A = response_input.Get<TMatrixD>("data/X_center/A");
    auto* validation_tree = validation_input.Get<TTree>("modes/X_center/validation");
    if (!A || !validation_tree || validation_layer < 0 || validation_layer >= kLayers) {
        std::cerr << "无法读取五层响应或指定发射层的验证事例。\n";
        return;
    }
    const Long64_t validation_count = max_entries > 0 ? std::min(max_entries, validation_tree->GetEntries())
                                        : validation_tree->GetEntries();
    if (validation_count < 2) {
        std::cerr << "五层重建需要至少两条验证事例。\n";
        return;
    }
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建五层重建结果：" << output_file << '\n';
        return;
    }
    auto* data_directory = output.mkdir("data");
    data_directory->cd();
    TNamed solve_status("solve_status", "failed");
    solve_status.Write();
    TNamed("response_file", response_file).Write();
    TNamed("validation_file", validation_file).Write();
    TNamed("covariance_source", pooled ? "pooled" : "emission_layer").Write();
    TParameter<int>("true_layer", validation_layer).Write();
    TParameter<Long64_t>("validation_count", validation_count).Write();
    TNamed("definition", "X_center 固定权重五层重建。OLS 用 25–675 ns 等权求解。"
                         "GLS 将有响应的零方差采样作为精确条件，正方差采样用于白化。"
                         "使用同套训练残差均值扣偏置。不加方差下限或正则。"
                         "每个事例只求解一次，五层电荷取带符号和，验证残差减去发射层真值或总真值。").Write();
    TNamed("decomposition", "Whiten 使用正对角方差采样，Cholesky 后做 SVD，"
                            "秩阈值为最大奇异值乘有效行数乘 2.3e-16。"
                            "精确响应秩阈值为最大奇异值乘矩阵最大尺寸乘 2.3e-16。"
                            "沿用白化内部校验容差 1e-9、1e-8、2e-5。").Write();

    // ===== 2. 选择逐层标定或按事例数合并训练残差 =====
    Long64_t training_count[kLayers]{}, total_training_count = 0;
    const TVectorD* layer_bias[kLayers]{};
    const TMatrixD* layer_covariance[kLayers]{};
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        const TString calibration_path = TString::Format("data/X_center/tier%d", i_layer);
        const auto* training_count_param = response_input.Get<TParameter<Long64_t>>(calibration_path + "/training_count");
        layer_bias[i_layer] = response_input.Get<TVectorD>(calibration_path + "/training_mean_residual");
        layer_covariance[i_layer] = response_input.Get<TMatrixD>(calibration_path + "/Vwave_training");
        if (!training_count_param || !layer_bias[i_layer] || !layer_covariance[i_layer]) {
            std::cerr << "缺少第 " << i_layer << " 层的训练残差标定。\n";
            return;
        }
        training_count[i_layer] = training_count_param->GetVal();
        total_training_count += training_count[i_layer];
    }
    TVectorD vec_waveform_bias(kSamples);
    TMatrixD mat_vwave(kSamples, kSamples);
    if (pooled) {
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            vec_waveform_bias += double(training_count[i_layer]) * *layer_bias[i_layer];
        vec_waveform_bias *= 1. / total_training_count;
        // 合并 N−1 加权的层内协方差及各层残差均值相对合并均值的外积。
        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
            mat_vwave += (training_count[i_layer] - 1.) * *layer_covariance[i_layer];
            mat_vwave.Rank1Update(*layer_bias[i_layer] - vec_waveform_bias, training_count[i_layer]);
        }
        mat_vwave *= 1. / (total_training_count - 1);
    } else {
        vec_waveform_bias = *layer_bias[validation_layer];
        mat_vwave = *layer_covariance[validation_layer];
    }
    auto* mode_directory = data_directory->mkdir("X_center");
    mode_directory->cd();
    vec_waveform_bias.Write("waveform_bias");
    mat_vwave.Write("Vwave_training");
    TParameter<Long64_t>("covariance_training_count", pooled ? total_training_count : training_count[validation_layer]).Write();

    // ===== 3. 求出两种固定重建矩阵 =====
    TMatrixD mat_vwave_ols(kSamples, kSamples);
    for (int i_t = 1; i_t < kSamples; ++i_t)
        mat_vwave_ols(i_t, i_t) = 1.;
    const auto ols_model = SimAnalysis::Whiten(*A, mat_vwave_ols);
    const auto gls_model = SimAnalysis::WhitenWithExactConstraints(*A, mat_vwave);
    const TMatrixD mat_vcharge_ols = ols_model.M * mat_vwave * TMatrixD(TMatrixD::kTransposed, ols_model.M);
    const SimAnalysis::GLSModel* models[]{&ols_model, &gls_model};
    const TMatrixD* charge_covariances[]{&mat_vcharge_ols, &gls_model.C};
    const char* method_names[]{"OLS", "GLS"};

    // ===== 4. 对同一批验证事例逐条求五层电荷、再求和评分 =====
    int event = 0, ne = 0;
    TVectorD* total_signal_ptr = nullptr;
    validation_tree->SetBranchStatus("*", 0);
    validation_tree->SetBranchStatus("event", 1);
    validation_tree->SetBranchStatus("ne", 1);
    validation_tree->SetBranchStatus("total_signal", 1);
    validation_tree->SetBranchAddress("event", &event);
    validation_tree->SetBranchAddress("ne", &ne);
    validation_tree->SetBranchAddress("total_signal", &total_signal_ptr);
    for (int i_method = 0; i_method < 2; ++i_method) {
        auto* method_directory = mode_directory->mkdir(method_names[i_method]);
        method_directory->cd();
        const auto& method_model = *models[i_method];
        const auto& mat_vcharge = *charge_covariances[i_method];
        method_model.M.Write("M");
        mat_vcharge.Write("Vcharge_model");
        SimAnalysis::Correlation(mat_vcharge).Write("Rcharge_model");
        TParameter<double>("total_charge_model_variance", mat_vcharge.Sum()).Write();
        TParameter<int>("ndf", method_model.N.GetNrows()).Write();
        TParameter<double>("conditionV", method_model.conditionV).Write();
        TParameter<double>("conditionAwhite", method_model.conditionA).Write();

        double charge[kLayers]{}, charge_residual[kLayers]{}, waveform_residual[kSamples]{};
        double total_charge = 0., total_residual = 0., waveform_rms = 0., waveform_square_sum = 0.;
        TTree events("events", "固定权重五层重建的独立验证事例");
        events.Branch("event", &event);
        events.Branch("ne", &ne); // 发射层真实电子数。
        events.Branch("charge", charge, "charge[5]/D"); // 各层带符号电荷，单位为电子。
        events.Branch("charge_residual", charge_residual, "charge_residual[5]/D");
        events.Branch("total_charge", &total_charge);
        events.Branch("total_charge_residual", &total_residual);
        events.Branch("waveform_residual", waveform_residual, "waveform_residual[28]/D"); // 原模拟幅度。
        events.Branch("waveform_residual_rms", &waveform_rms); // 25–675 ns，原模拟幅度。
        TMatrixD mat_truth(validation_count, kLayers + 1), mat_reconstructed(validation_count, kLayers + 1);
        TMatrixD mat_waveform_residuals(validation_count, kSamples);
        for (Long64_t i_evt = 0; i_evt < validation_count; ++i_evt) {
            if (validation_tree->GetEntry(i_evt) <= 0) {
                std::cerr << "无法读取验证事例，条目 " << i_evt << '\n';
                return;
            }
            const TVectorD vec_centered = *total_signal_ptr - vec_waveform_bias;
            const TVectorD q = method_model.M * vec_centered;
            const TVectorD vec_residual = vec_centered - (*A) * q;
            if (!SimAnalysis::Finite(q) || !SimAnalysis::Finite(vec_residual)) {
                std::cerr << "电荷或波形残差非有限，事例 " << event << '\n';
                return;
            }
            mat_truth(i_evt, validation_layer) = ne;
            mat_truth(i_evt, kTotalColumn) = ne;
            total_charge = q.Sum();
            total_residual = total_charge - ne;
            mat_reconstructed(i_evt, kTotalColumn) = total_charge;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                charge[i_layer] = q[i_layer];
                charge_residual[i_layer] = q[i_layer] - mat_truth(i_evt, i_layer);
                mat_reconstructed(i_evt, i_layer) = q[i_layer];
            }
            for (int i_sample = 0; i_sample < kSamples; ++i_sample)
                waveform_residual[i_sample] = vec_residual.GetMatrixArray()[i_sample];
            TMatrixDRow(mat_waveform_residuals, i_evt) = vec_residual;
            const double mean_square = vec_residual.GetSub(1, 27).Norm2Sqr() / 27.;
            waveform_rms = std::sqrt(mean_square);
            waveform_square_sum += mean_square;
            if (events.Fill() < 0) {
                std::cerr << "无法保存验证事例：" << event << '\n';
                return;
            }
        }

        // ===== 5. 保存逐层及总量残差统计 =====
        const auto stats = SimAnalysis::SummarizeErrors(mat_reconstructed, mat_truth);
        stats.bias.Write("charge_residual_bias");
        stats.stddev.Write("charge_residual_sd");
        stats.rmse.Write("charge_residual_rmse");
        // 复制残差矩阵前五层，末列的总量方差已在 SD 向量中保存。
        const TMatrixD mat_vcharge_residual = stats.covariance.GetSub(0, kLayers - 1, 0, kLayers - 1);
        mat_vcharge_residual.Write("Vcharge_residual");
        SimAnalysis::Correlation(mat_vcharge_residual).Write("Rcharge_residual");
        SimAnalysis::Mean(mat_waveform_residuals).Write("waveform_residual_mean");
        SimAnalysis::Covariance(mat_waveform_residuals).Write("Vwave_validation_residual");
        TParameter<double>("waveform_residual_rms", std::sqrt(waveform_square_sum / validation_count)).Write();
        if (events.Write() <= 0 || output.TestBit(TFile::kWriteError)) {
            std::cerr << "无法完整保存 " << method_names[i_method] << " 的结果。\n";
            return;
        }
    }
    validation_tree->ResetBranchAddresses();
    data_directory->cd();
    solve_status.SetTitle("success");
    solve_status.Write("", TObject::kOverwrite);
}
