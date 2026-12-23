#include "../../../../../../analysis/sim/public/MatrixUtils.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <iostream>

// 输入同一样本的总波形标定与 validation.root。标定量保存于 data/X_center。
// 从 modes/X_center/validation 读取 event、ne（int）和 total_signal（28 点 TVectorD）。
// 波形为 50 ns 整形、25 ns 采样的 0–675 ns，三份训练标定量与验证波形使用同一时间网格。
// max_entries=0 使用全部验证事例，正数取最多该数目的前缀。调用者保证参与统计的事例至少有两条。
void garfield_total_charge_gls_AIinit(const char* calibration_file, const char* validation_file,
                                     const char* output_file, Long64_t max_entries = 0) {
    // ===== 1. 读取训练标定和独立验证观测 =====
    TFile calibration_input(calibration_file, "READ");
    TFile validation_input(validation_file, "READ");
    if (calibration_input.IsZombie() || validation_input.IsZombie()) {
        std::cerr << "无法打开标定或验证文件：" << calibration_file << "，" << validation_file << '\n';
        return;
    }

    constexpr int kSamples = 28;
    const auto& vec_unit_ne_response = *calibration_input.Get<TVectorD>("data/X_center/unit_ne_response");
    const auto& vec_waveform_bias = *calibration_input.Get<TVectorD>("data/X_center/training_mean_residual");
    // 【定义】mat_vwave 是训练总波形减真值 ne 预测后的 28×28 中心化样本协方差。
    const auto& mat_vwave = *calibration_input.Get<TMatrixD>("data/X_center/Vwave_training");
    auto* validation_tree = validation_input.Get<TTree>("modes/X_center/validation");
    const Long64_t n_validation_events = max_entries == 0 ? validation_tree->GetEntries()
                                               : std::min(max_entries, validation_tree->GetEntries());
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建结果文件：" << output_file << '\n';
        return;
    }
    auto* data_directory = output.mkdir("data");
    data_directory->cd();
    TNamed("calibration_file", calibration_file).Write();
    TNamed("validation_input_file", validation_file).Write();
    TParameter<Long64_t>("max_validation_entries", max_entries).Write();
    TNamed("solver", "SimAnalysis::WhitenWithExactConstraints。零方差且响应非零的采样作为精确条件，"
                     "正方差采样用于白化。").Write();
    TNamed("definition", "X_center 单电荷 GLS。A 为训练总波形和除以同批训练 ne 和。"
                         "b 和 Vwave 来自训练 MC 真值残差。Q=M*(y-b)，回代为 b+A*Q。"
                         "验证 ne 只用于电荷残差 Q-ne。波形残差为观测减回代。"
                         "波形为 0–675 ns 的 28 个 25 ns 采样点。部分验证使用输入顺序的前缀。").Write();
    auto* mode_directory = data_directory->mkdir("X_center");

    // ===== 2. 从单位电子响应和训练协方差构建 M =====
    // 【定义】A 为 28×1，本列对应 X_center 的单位 ne 总响应。
    TMatrixD A(kSamples, 1);
    TMatrixDColumn(A, 0) = vec_unit_ne_response;
    mode_directory->cd();
    TNamed solve_status("solve_status", "failed"); // 整套重建与写出完成后再标记成功。
    solve_status.Write();
    const auto gls_result = SimAnalysis::WhitenWithExactConstraints(A, mat_vwave);
    const TMatrixD& M = gls_result.M; // 1×28，从减去训练偏差的波形估计电荷。
    // 精确采样确定单电荷时，模型电荷方差为零。
    if (!std::isfinite(gls_result.C(0, 0)) || gls_result.C(0, 0) < 0.) {
        std::cerr << "模型电荷方差无效\n";
        return;
    }

    // ===== 3. 由波形逐事例重建，记录电荷与波形残差 =====
    int event_id = 0;
    int ne = 0;
    double charge = 0.;
    double charge_residual = 0.;
    TVectorD vec_observed(kSamples);
    auto* total_signal_ptr = &vec_observed;
    TVectorD waveform_residual(kSamples);
    validation_tree->SetBranchStatus("*", 0);
    validation_tree->SetBranchStatus("event", 1);
    validation_tree->SetBranchStatus("ne", 1);
    validation_tree->SetBranchStatus("total_signal", 1);
    validation_tree->SetBranchAddress("event", &event_id);
    validation_tree->SetBranchAddress("ne", &ne);
    validation_tree->SetBranchAddress("total_signal", &total_signal_ptr);

    mode_directory->cd();
    TTree events("events", "验证事例。电荷与电荷残差单位为电子，波形残差单位为模拟幅度");
    events.Branch("event", &event_id);
    events.Branch("ne", &ne);
    events.Branch("charge", &charge);
    events.Branch("charge_residual", &charge_residual);
    events.Branch("waveform_residual", waveform_residual.GetMatrixArray(), "waveform_residual[28]/D");
    std::vector<double> vec_charge_residuals;
    std::vector<TVectorD> vec_waveform_residuals;
    vec_charge_residuals.reserve(n_validation_events);
    vec_waveform_residuals.reserve(n_validation_events);
    TVectorD vec_mean_waveform_residual(kSamples);
    for (Long64_t i_evt = 0; i_evt < n_validation_events; ++i_evt) {
        if (validation_tree->GetEntry(i_evt) <= 0) {
            std::cerr << "无法读取验证条目 " << i_evt << '\n';
            return;
        }
        const TVectorD vec_centered_waveform = *total_signal_ptr - vec_waveform_bias;
        const TVectorD Q = M * vec_centered_waveform;
        charge = Q[0];
        const TVectorD vec_fitted = vec_waveform_bias + A * Q;
        waveform_residual = *total_signal_ptr - vec_fitted;
        if (!std::isfinite(charge) || !SimAnalysis::Finite(waveform_residual)) {
            std::cerr << "事例 " << event_id << " 的重建结果无效\n";
            return;
        }
        charge_residual = charge - ne; // 验证真值在求解后用于评分。
        vec_charge_residuals.push_back(charge_residual);
        vec_waveform_residuals.push_back(waveform_residual);
        vec_mean_waveform_residual += waveform_residual;
        if (events.Fill() < 0) {
            std::cerr << "无法保存验证事例 " << event_id << '\n';
            return;
        }
    }
    validation_tree->ResetBranchAddresses();

    // ===== 4. 汇总独立验证的残差并保存数值结果 =====
    vec_mean_waveform_residual *= 1. / n_validation_events;
    TMatrixD mat_vwave_after_fit(kSamples, kSamples); // 验证回代残差协方差，单位为模拟幅度的平方。
    for (const auto& vec_residual : vec_waveform_residuals)
        mat_vwave_after_fit.Rank1Update(vec_residual - vec_mean_waveform_residual, 1.);
    mat_vwave_after_fit *= 1. / (n_validation_events - 1);

    const TVectorD vec_residuals(n_validation_events, vec_charge_residuals.data());
    const double charge_bias = vec_residuals.Sum() / n_validation_events;
    TVectorD vec_centered_residuals(vec_residuals);
    vec_centered_residuals -= charge_bias;
    const double charge_sd = std::sqrt(vec_centered_residuals.Norm2Sqr() / (n_validation_events - 1));
    const double charge_rmse = std::sqrt(vec_residuals.Norm2Sqr() / n_validation_events);

    mode_directory->cd();
    A.Write("A");
    M.Write("M");
    gls_result.C.Write("Vcharge_model");
    vec_mean_waveform_residual.Write("mean_waveform_residual");
    mat_vwave_after_fit.Write("Vwave_after_fit");
    TParameter<Long64_t>("n_validation_events", n_validation_events).Write();
    TParameter<double>("charge_residual_bias", charge_bias).Write();
    TParameter<double>("charge_residual_sd", charge_sd).Write();
    TParameter<double>("charge_residual_rmse", charge_rmse).Write();
    if (events.Write() <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法写入验证结果：" << output_file << '\n';
        return;
    }
    solve_status.SetTitle("success");
    solve_status.Write("", TObject::kOverwrite);
}
