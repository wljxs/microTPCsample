#include "../../../../../../analysis/sim/public/MatrixUtils.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <iostream>

// 读取LCMV 模型和独立的 validation.root。输入波形为 X_center 原始观测总波形，
// 采样与训练模型一致。验证至少两条，max_entries=0 取全部，否则取输入顺序的前若干条。
void garfield_total_lcmv_validate_AIinit(const char* model_file, const char* validation_file,
                                         const char* output_file, Long64_t max_entries = 0) {
    // ===== 1. 读取固定重建权重和独立验证波形 =====
    TFile model_input(model_file, "READ");
    TFile validation_input(validation_file, "READ");
    if (model_input.IsZombie() || validation_input.IsZombie()) {
        std::cerr << "无法打开模型或验证文件：" << model_file << "，" << validation_file << '\n';
        return;
    }
    const auto* solve_status = model_input.Get<TNamed>("data/X_center/solve_status");
    if (!solve_status || TString(solve_status->GetTitle()) != "success") {
        std::cerr << "LCMV 模型求解未成功：" << model_file << '\n';
        return;
    }
    const auto& M = *model_input.Get<TMatrixD>("data/X_center/M");
    auto* validation_tree = validation_input.Get<TTree>("modes/X_center/validation");
    const Long64_t n_events = max_entries == 0 ? validation_tree->GetEntries()
                                               : std::min(max_entries, validation_tree->GetEntries());
    int event_id = 0, ne = 0;
    TVectorD vec_observed(28);
    auto* total_signal_ptr = &vec_observed;
    validation_tree->SetBranchStatus("*", 0);
    validation_tree->SetBranchStatus("event", 1);
    validation_tree->SetBranchStatus("ne", 1);
    validation_tree->SetBranchStatus("total_signal", 1);
    validation_tree->SetBranchAddress("event", &event_id);
    validation_tree->SetBranchAddress("ne", &ne);
    validation_tree->SetBranchAddress("total_signal", &total_signal_ptr);

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建验证结果：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("model_file", model_file).Write();
    TNamed("validation_input_file", validation_file).Write();
    TNamed("definition", "X_center 独立验证，b 为原始观测总波形。Q=M*b，电荷残差为 M*b-ne。"
                         "电荷和残差单位为电子，SD 使用样本标准差。").Write();
    data->mkdir("X_center")->cd();
    TNamed validation_status("solve_status", "failed");
    validation_status.Write();

    // ===== 2. 逐事例计算 M*b-ne =====
    double charge = 0., charge_residual = 0.;
    TTree events("events", "独立验证电荷和电荷残差，单位为电子");
    events.Branch("event", &event_id);
    events.Branch("ne", &ne);
    events.Branch("charge", &charge);
    events.Branch("charge_residual", &charge_residual);
    TVectorD vec_charge_residuals(n_events); // 下标与独立验证事例的条目一致。
    for (Long64_t i_evt = 0; i_evt < n_events; ++i_evt) {
        if (validation_tree->GetEntry(i_evt) <= 0) {
            std::cerr << "无法读取验证波形，条目 " << i_evt << '\n';
            return;
        }
        const TVectorD Q = M * *total_signal_ptr;
        charge = Q[0];
        charge_residual = charge - ne;
        if (!std::isfinite(charge_residual) || events.Fill() < 0) {
            std::cerr << "无法保存有效电荷残差，事例 " << event_id << '\n';
            return;
        }
        vec_charge_residuals[i_evt] = charge_residual;
    }
    validation_tree->ResetBranchAddresses();

    // ===== 3. 保存电荷残差统计 =====
    const double charge_bias = vec_charge_residuals.Sum() / n_events;
    const double charge_rmse = std::sqrt(vec_charge_residuals.Norm2Sqr() / n_events);
    vec_charge_residuals -= charge_bias; // 统计 SD 时原地减去残差均值。
    const double charge_sd = std::sqrt(vec_charge_residuals.Norm2Sqr() / (n_events - 1));
    TParameter<Long64_t>("validation_count", n_events).Write();
    TParameter<double>("charge_residual_bias", charge_bias).Write();
    TParameter<double>("charge_residual_sd", charge_sd).Write();
    TParameter<double>("charge_residual_rmse", charge_rmse).Write();
    if (events.Write() <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法保存验证结果：" << output_file << '\n';
        return;
    }
    validation_status.SetTitle("success");
    validation_status.Write("", TObject::kOverwrite);
}
