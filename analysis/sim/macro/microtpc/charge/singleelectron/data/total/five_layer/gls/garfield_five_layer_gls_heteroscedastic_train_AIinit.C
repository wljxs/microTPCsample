#include "../garfield_five_layer_covariance_fit_AIinit.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <iostream>
#include <map>

// 同方差 LCMV 模型和训练文件来自同一发射层，训练树含正 ne 与 28 点 X_center 总波形。
// 波形 50 ns 整形，25 ns 间隔，0–675 ns；输出以 CREATE 写入。
void garfield_five_layer_gls_heteroscedastic_train_AIinit(const char* model_file, const char* training_file,
                                                         const char* output_file) {
    // ===== 1. 读五层响应、同方差初值和训练样本 =====
    constexpr int kSamples = 28, kBinWidth = 25, kMinBinCount = 30, kMaxChargeUpdates = 300;
    constexpr double kChargeTolerance = 0.01;
    TFile initial_input(model_file, "READ"), training_input(training_file, "READ");
    const auto* initial_status = initial_input.Get<TNamed>("data/solve_status");
    const auto* training_layer = initial_input.Get<TParameter<int>>("data/training_layer");
    const auto* response_file_named = initial_input.Get<TNamed>("data/response_file");
    const auto* mat_a = initial_input.Get<TMatrixD>("data/X_center/A");
    const auto* mat_m0 = initial_input.Get<TMatrixD>("data/X_center/M");
    const auto* vec_bias = initial_input.Get<TVectorD>("data/X_center/waveform_bias");
    const auto* mat_vwave_observed = initial_input.Get<TMatrixD>("data/X_center/Vwave_observed_training");
    auto* training_tree = training_input.Get<TTree>("modes/X_center/training");
    if (!initial_status || TString(initial_status->GetTitle()) != "success" || !training_layer ||
        !response_file_named || !mat_a || !mat_m0 || !vec_bias || !mat_vwave_observed || !training_tree) {
        std::cerr << "无法读取五层同方差 LCMV 模型或训练样本\n";
        return;
    }
    TFile response_input(response_file_named->GetTitle(), "READ");
    const auto* mat_vwave_residual = response_input.Get<TMatrixD>(
        Form("data/X_center/tier%d/Vwave_training", training_layer->GetVal()));
    if (!mat_vwave_residual) {
        std::cerr << "无法读取全体训练真值残差协方差：" << response_file_named->GetTitle() << '\n';
        return;
    }

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建五层异方差 GLS 模型：" << output_file << '\n';
        return;
    }
    auto* data_directory = output.mkdir("data");
    data_directory->cd();
    training_layer->Write();
    TNamed("initial_model_file", model_file).Write();
    TNamed("training_input_file", training_file).Write();
    TNamed("definition", "用训练真值 ne 分档，中心化 y−ne·A_true 得到 N−1 档内协方差。"
                         "每档 25 电子，至少 30 条，使用档中心平方与迹标准误的逆平方。"
                         "只拟合一次半正定的 V0 和 V2，求解代入当前预测总电荷平方。").Write();
    auto* mode_directory = data_directory->mkdir("X_center");
    mode_directory->cd();
    TNamed solve_status("solve_status", "failed");
    solve_status.Write();
    TParameter<int>("charge_bin_width", kBinWidth).Write();
    TParameter<int>("min_bin_count", kMinBinCount).Write();
    TParameter<int>("max_iterations", kMaxChargeUpdates).Write();
    TParameter<double>("charge_tolerance", kChargeTolerance).Write();

    // ===== 2. 按真值分档，估计中心化后的真值残差协方差 =====
    std::vector<int> vec_active_samples;
    for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
        if ((*mat_vwave_observed)(i_sample, i_sample) > 0.)
            vec_active_samples.push_back(i_sample);
    }
    const int n_active = vec_active_samples.size();
    const TVectorD vec_unit_ne_response(TMatrixDColumn_const(*mat_a, training_layer->GetVal()));
    const Long64_t n_events = training_tree->GetEntries();
    TMatrixD mat_residuals(n_events, n_active); // 每行是本事例在有效采样上的 y−ne·A_true。
    std::map<int, std::vector<Long64_t>> charge_bins_map;
    int ne_value = 0;
    TVectorD vec_waveform(kSamples);
    auto* total_signal_ptr = &vec_waveform;
    training_tree->SetBranchStatus("*", 0);
    training_tree->SetBranchStatus("ne", 1);
    training_tree->SetBranchStatus("total_signal", 1);
    training_tree->SetBranchAddress("ne", &ne_value);
    training_tree->SetBranchAddress("total_signal", &total_signal_ptr);
    for (Long64_t i_evt = 0; i_evt < n_events; ++i_evt) {
        if (training_tree->GetEntry(i_evt) <= 0 || !SimAnalysis::Finite(*total_signal_ptr)) {
            std::cerr << "无法读取训练波形，条目 " << i_evt << '\n';
            return;
        }
        const TVectorD vec_residual = *total_signal_ptr - double(ne_value) * vec_unit_ne_response;
        for (int i_sample = 0; i_sample < n_active; ++i_sample)
            mat_residuals(i_evt, i_sample) = vec_residual[vec_active_samples[i_sample]];
        charge_bins_map[ne_value / kBinWidth * kBinWidth].push_back(i_evt);
    }
    training_tree->ResetBranchAddresses();

    std::vector<TMatrixD> vec_bin_covariances;
    std::vector<double> vec_bin_center_q2, vec_bin_fit_weights;
    int charge_lower = 0, bin_count = 0;
    double charge_center = 0., variance_trace = 0., variance_trace_error = 0.;
    TTree t_charge_bins("charge_bins", "训练真值电荷档及残差协方差迹");
    t_charge_bins.Branch("charge_lower", &charge_lower); // 电子。
    t_charge_bins.Branch("charge_center", &charge_center); // 电子。
    t_charge_bins.Branch("count", &bin_count);
    t_charge_bins.Branch("waveform_variance_trace", &variance_trace); // 模拟幅度的平方。
    t_charge_bins.Branch("waveform_variance_trace_error", &variance_trace_error);
    for (const auto& bin_item : charge_bins_map) {
        const int bin_lower_value = bin_item.first;
        const auto& bin_entries = bin_item.second;
        bin_count = bin_entries.size();
        if (bin_count < kMinBinCount)
            continue;
        TVectorD vec_mean_residual(n_active);
        for (const Long64_t i_evt : bin_entries)
            vec_mean_residual += TVectorD(TMatrixDRow_const(mat_residuals, i_evt));
        vec_mean_residual *= 1. / bin_count;
        TMatrixD mat_vwave_bin(n_active, n_active);
        TVectorD vec_squared_distances(bin_count);
        for (int i_bin = 0; i_bin < bin_count; ++i_bin) {
            const TVectorD vec_centered = TVectorD(TMatrixDRow_const(mat_residuals, bin_entries[i_bin])) - vec_mean_residual;
            mat_vwave_bin.Rank1Update(vec_centered, 1.); // 原地累加档内中心化残差的外积。
            vec_squared_distances[i_bin] = vec_centered.Norm2Sqr();
        }
        mat_vwave_bin *= 1. / (bin_count - 1);
        vec_squared_distances -= vec_squared_distances.Sum() / bin_count;
        const double trace_error_sq = vec_squared_distances.Norm2Sqr() / (bin_count * (bin_count - 1.));
        if (!(trace_error_sq > 0.) || !std::isfinite(1. / trace_error_sq)) {
            TNamed("failure_reason", Form("电荷档 %d 的迹标准误无效", bin_lower_value)).Write();
            std::cerr << "电荷档 " << bin_lower_value << " 的迹标准误无效\n";
            return;
        }
        charge_lower = bin_lower_value;
        charge_center = bin_lower_value + 0.5 * kBinWidth;
        variance_trace = TVectorD(TMatrixDDiag_const(mat_vwave_bin)).Sum();
        variance_trace_error = std::sqrt(trace_error_sq);
        vec_bin_covariances.push_back(mat_vwave_bin);
        vec_bin_center_q2.push_back(charge_center * charge_center);
        vec_bin_fit_weights.push_back(1. / trace_error_sq);
        t_charge_bins.Fill();
    }
    t_charge_bins.Write();
    if (vec_bin_covariances.size() < 2) {
        TNamed("failure_reason", "有效电荷档不足两档").Write();
        std::cerr << "有效电荷档不足两档\n";
        return;
    }

    // ===== 3. 一次拟合 V0、V2，保存可直接用于验证的固定模型 =====
    TMatrixD V0(n_active, n_active), V2(n_active, n_active);
    FiveLayer::fit_charge_covariance(vec_bin_covariances, vec_bin_center_q2, vec_bin_fit_weights, V0, V2);
    TMatrixD mat_v0_residual(kSamples, kSamples), mat_v2_residual(kSamples, kSamples);
    // 将有效采样系数放回 28×28 原采样对应的行列，未参与拟合的位置保留零。
    for (int i_active = 0; i_active < n_active; ++i_active) {
        for (int j_active = 0; j_active < n_active; ++j_active) {
            mat_v0_residual(vec_active_samples[i_active], vec_active_samples[j_active]) = V0(i_active, j_active);
            mat_v2_residual(vec_active_samples[i_active], vec_active_samples[j_active]) = V2(i_active, j_active);
        }
    }
    TParameter<Long64_t>("training_count", n_events).Write();
    TParameter<int>("fitted_bins", vec_bin_covariances.size()).Write();
    mat_a->Write("A");
    mat_m0->Write("M_initial");
    vec_bias->Write("waveform_bias");
    mat_vwave_residual->Write("Vwave_training_residual");
    mat_v0_residual.Write("V0_residual");
    if (mat_v2_residual.Write("V2_residual") <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法保存五层异方差 GLS 模型\n";
        return;
    }
    solve_status.SetTitle("success");
    solve_status.Write("", TObject::kOverwrite);
}
