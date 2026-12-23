#include "../../../../../../analysis/sim/public/MatrixUtils.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <iostream>

// 输入成功的单层异方差 GLS 模型和同条件正 ne 奇数验证事例。
// X_center 总波形 28 点，0–675 ns、间隔 25 ns。max_entries=0 使用全量。
void garfield_total_gls_heteroscedastic_validate_AIinit(const char* model_file, const char* validation_file,
                                                        const char* output_file, Long64_t max_entries = 0) {
    // ===== 1. 读固定训练模型和独立验证波形 =====
    TFile model_input(model_file, "READ"), validation_input(validation_file, "READ");
    const auto* fit_status = model_input.Get<TNamed>("data/X_center/solve_status");
    auto* validation_tree = validation_input.Get<TTree>("modes/X_center/validation");
    if (!fit_status || TString(fit_status->GetTitle()) != "success" || !validation_tree) {
        std::cerr << "无法读取成功的训练模型或验证波形\n";
        return;
    }
    const auto& A = *model_input.Get<TMatrixD>("data/X_center/A"); // 28×1，单位电子响应。
    const auto& M0 = *model_input.Get<TMatrixD>("data/X_center/M_initial"); // 1×28，同方差 LCMV 初值。
    const auto& bias = *model_input.Get<TVectorD>("data/X_center/waveform_bias");
    const auto& V0 = *model_input.Get<TMatrixD>("data/X_center/V0_residual");
    const auto& V2 = *model_input.Get<TMatrixD>("data/X_center/V2_residual");
    const double charge_tolerance = model_input.Get<TParameter<double>>("data/X_center/charge_tolerance")->GetVal();
    const int max_updates = model_input.Get<TParameter<int>>("data/X_center/max_iterations")->GetVal();
    const Long64_t validation_count = max_entries == 0 ? validation_tree->GetEntries()
                                           : std::min(max_entries, validation_tree->GetEntries());
    if (validation_count < 2) {
        std::cerr << "至少需要两条验证事例\n";
        return;
    }
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建验证结果：" << output_file << '\n';
        return;
    }
    auto* data_directory = output.mkdir("data");
    auto* data = data_directory->mkdir("X_center");
    data->cd();
    TNamed solve_status("solve_status", "failed");
    solve_status.Write();
    TNamed("model_file", model_file).Write();
    TNamed("validation_input_file", validation_file).Write();
    TNamed("definition", "扣除训练真值残差均值后，用同方差 LCMV 给出初值。"
                         "逐次把带符号的预测电荷平方代入 V0+Q²V2，直到电荷收敛。"
                         "验证真值只用于 Q−ne 评分。").Write();
    TNamed("solver", "沿用 WhitenWithExactConstraints。有响应的零方差采样作为精确条件，全零采样跳过。"
                     "沿用公共白化的秩容差和一致性检查，不加方差下限或正则。").Write();
    TParameter<double>("charge_tolerance", charge_tolerance).Write();
    TParameter<int>("max_iterations", max_updates).Write();

    // ===== 2. 固定协方差系数，逐事例迭代单个电荷 =====
    int event = 0, ne = 0, updates = 0;
    double initial_charge = 0., charge = 0., charge_change = 0., weight_charge = 0., charge_residual = 0.;
    TVectorD vec_observed(28);
    auto* total_signal_ptr = &vec_observed;
    validation_tree->SetBranchStatus("*", 0);
    for (const char* branch : {"event", "ne", "total_signal"})
        validation_tree->SetBranchStatus(branch, 1);
    validation_tree->SetBranchAddress("event", &event);
    validation_tree->SetBranchAddress("ne", &ne);
    validation_tree->SetBranchAddress("total_signal", &total_signal_ptr);
    TTree events("events", "独立验证；电荷及残差单位为电子");
    events.Branch("event", &event);
    events.Branch("ne", &ne);
    events.Branch("initial_charge", &initial_charge);
    events.Branch("weight_charge", &weight_charge); // 最后一轮用于构造协方差的电荷。
    events.Branch("Q", &charge);
    events.Branch("charge_residual", &charge_residual);
    events.Branch("updates", &updates);
    events.Branch("charge_change", &charge_change);
    double residual_sum = 0., residual_squares = 0.;
    TNamed failure_named("failure_reason", "白化求解失败，见 ROOT 求解输出");
    failure_named.Write();
    data_directory->SaveSelf(true);
    output.SaveSelf(true);
    output.Flush();
    for (Long64_t i_evt = 0; i_evt < validation_count; ++i_evt) {
        if (validation_tree->GetEntry(i_evt) <= 0) {
            failure_named.SetTitle("读取验证波形失败");
            failure_named.Write("", TObject::kOverwrite);
            std::cerr << "无法读取验证波形，条目 " << i_evt << '\n';
            return;
        }
        // 白化内部失败由 ROOT 报告，提前保存当前事例和已完成计数。
        TParameter<int>("failed_event", event).Write("", TObject::kOverwrite);
        TParameter<Long64_t>("converged_events", i_evt).Write("", TObject::kOverwrite);
        data->SaveSelf(true);
        const TVectorD vec_centered = *total_signal_ptr - bias;
        initial_charge = (M0 * vec_centered)[0];
        charge = initial_charge;
        for (updates = 1; updates <= max_updates; ++updates) {
            weight_charge = charge;
            const TMatrixD Vwave = V0 + (weight_charge * weight_charge) * V2; // 28×28，本次求解的波形协方差。
            const auto gls_result = SimAnalysis::WhitenWithExactConstraints(A, Vwave);
            const double next_charge = (gls_result.M * vec_centered)[0];
            if (!std::isfinite(next_charge)) {
                failure_named.SetTitle("重建电荷非有限");
                failure_named.Write("", TObject::kOverwrite);
                std::cerr << "重建电荷非有限，事例 " << event << '\n';
                return;
            }
            charge_change = std::abs(next_charge - charge);
            charge = next_charge;
            if (charge_change <= charge_tolerance)
                break;
        }
        if (updates > max_updates) {
            failure_named.SetTitle("达到验证更新上限，电荷未收敛");
            failure_named.Write("", TObject::kOverwrite);
            TParameter<double>("failed_charge_change", charge_change).Write();
            events.Write();
            std::cerr << "验证电荷未收敛，事例 " << event << "，末次变化 " << charge_change << '\n';
            return;
        }
        charge_residual = charge - ne;
        residual_sum += charge_residual;
        residual_squares += charge_residual * charge_residual;
        if (events.Fill() < 0) {
            failure_named.SetTitle("保存验证事例失败");
            failure_named.Write("", TObject::kOverwrite);
            std::cerr << "无法保存验证事例 " << event << '\n';
            return;
        }
    }
    validation_tree->ResetBranchAddresses();

    // ===== 3. 保存验证电荷和残差统计 =====
    const double mean_residual = residual_sum / validation_count;
    const double residual_sd = std::sqrt(std::max(0., (residual_squares - validation_count * mean_residual * mean_residual) / (validation_count - 1)));
    TParameter<Long64_t>("validation_count", validation_count).Write();
    TParameter<double>("charge_residual_bias", mean_residual).Write();
    TParameter<double>("charge_residual_sd", residual_sd).Write();
    TParameter<double>("charge_residual_rmse", std::sqrt(residual_squares / validation_count)).Write();
    if (events.Write() <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法保存验证结果：" << output_file << '\n';
        return;
    }
    data->Delete("failed_event;*");
    data->Delete("failure_reason;*");
    TParameter<Long64_t>("converged_events", validation_count).Write("", TObject::kOverwrite);
    solve_status.SetTitle("success");
    solve_status.Write("", TObject::kOverwrite);
}
