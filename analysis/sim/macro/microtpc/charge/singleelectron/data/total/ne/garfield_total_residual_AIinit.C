#include "../../../../../../../pubilc/MatrixUtils.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <iostream>

// 输入为同一样本的总波形标定与 validation.root。读取 modes/X_center/validation 的 event、ne（int）
// 和 total_signal（28 点 TVectorD）。事例已按奇数正 ne 筛选，调用者保证至少有两条。
// 协方差使用 0–675 ns 的全部 28 点。残差 RMS 使用 25–675 ns 的 27 点。
void garfield_total_residual_AIinit(const char* calibration_file, const char* validation_file,
                                   const char* output_file) {
    // ===== 1. 读取固定训练响应与独立验证事例 =====
    TFile calibration(calibration_file, "READ");
    TFile input(validation_file, "READ");
    if (calibration.IsZombie() || input.IsZombie()) {
        std::cerr << "无法打开标定或验证文件：" << calibration_file << "，" << validation_file << '\n';
        return;
    }
    constexpr int kSamples = 28;
    const auto& vec_unit_ne_response = *calibration.Get<TVectorD>("data/X_center/unit_ne_response");
    auto* validation = input.Get<TTree>("modes/X_center/validation");
    int event_id = 0;
    int ne = 0;
    TVectorD vec_total_waveform(kSamples);
    auto* total_signal_ptr = &vec_total_waveform;
    validation->SetBranchStatus("*", 0);
    validation->SetBranchStatus("event", 1);
    validation->SetBranchStatus("ne", 1);
    validation->SetBranchStatus("total_signal", 1);
    validation->SetBranchAddress("event", &event_id);
    validation->SetBranchAddress("ne", &ne);
    validation->SetBranchAddress("total_signal", &total_signal_ptr);
    const Long64_t n_validation_events = validation->GetEntries();

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建总波形残差文件：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    auto* mode_data = data->mkdir("X_center");
    mode_data->cd();

    // ===== 2. 逐事例用真值预测波形，累加观测和残差 =====
    TVectorD observed(kSamples), prediction(kSamples), residual(kSamples);
    double residual_rms = 0.;
    TTree events("events", "X_center 真值波形残差。波形及残差单位为模拟幅度");
    events.Branch("event", &event_id);
    events.Branch("ne", &ne);
    events.Branch("observed", observed.GetMatrixArray(), "observed[28]/D");
    events.Branch("prediction", prediction.GetMatrixArray(), "prediction[28]/D");
    events.Branch("waveform_residual", residual.GetMatrixArray(), "waveform_residual[28]/D");
    events.Branch("waveform_residual_rms", &residual_rms);
    TVectorD vec_mean_observed(kSamples), vec_mean_prediction(kSamples), vec_mean_residual(kSamples);
    std::vector<TVectorD> vec_waveform_residuals;
    vec_waveform_residuals.reserve(n_validation_events);
    double residual_square_sum = 0.;
    for (Long64_t i_evt = 0; i_evt < n_validation_events; ++i_evt) {
        if (validation->GetEntry(i_evt) <= 0) {
            std::cerr << "无法读取验证波形，条目 " << i_evt << '\n';
            return;
        }
        observed = *total_signal_ptr;
        prediction = double(ne) * vec_unit_ne_response;
        residual = observed - prediction;
        if (!SimAnalysis::Finite(residual)) {
            std::cerr << "事例 " << event_id << " 的波形残差无效\n";
            return;
        }
        const double residual_squares = residual.GetSub(1, 27).Norm2Sqr(); // 复制 25–675 ns 的残差段。
        residual_rms = std::sqrt(residual_squares / 27.);
        residual_square_sum += residual_squares;
        vec_mean_observed += observed;
        vec_mean_prediction += prediction;
        vec_mean_residual += residual;
        vec_waveform_residuals.push_back(residual);
        if (events.Fill() < 0) {
            std::cerr << "无法写入残差事例 " << event_id << '\n';
            return;
        }
    }
    validation->ResetBranchAddresses();

    // ===== 3. 计算独立验证统计并保存 =====
    vec_mean_observed *= 1. / n_validation_events;
    vec_mean_prediction *= 1. / n_validation_events;
    vec_mean_residual *= 1. / n_validation_events;
    TMatrixD mat_vwave_validation(kSamples, kSamples); // 28 点验证真值残差的中心化样本协方差。
    for (const auto& waveform_residual_value : vec_waveform_residuals)
        mat_vwave_validation.Rank1Update(waveform_residual_value - vec_mean_residual, 1.);
    mat_vwave_validation *= 1. / (n_validation_events - 1);
    const double waveform_rmse = std::sqrt(residual_square_sum / (27. * n_validation_events));

    mode_data->cd();
    vec_mean_observed.Write("mean_observed");
    vec_mean_prediction.Write("mean_predicted");
    vec_mean_residual.Write("mean_residual");
    mat_vwave_validation.Write("Vwave_validation");
    TParameter<Long64_t>("validation_count", n_validation_events).Write();
    TParameter<double>("waveform_rmse", waveform_rmse).Write();
    if (events.Write() <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法保存验证波形残差：" << output_file << '\n';
        return;
    }
    data->cd();
    TNamed("calibration_file", calibration_file).Write();
    TNamed("validation_input_file", validation_file).Write();
    TNamed("definition", "独立奇数正 ne 事例。波形残差为 X_center 观测总波形减 ne 乘训练响应。"
                         "协方差使用全部 28 点，以 N-1 为分母。RMS 使用 25–675 ns 的 27 点。").Write();
}
