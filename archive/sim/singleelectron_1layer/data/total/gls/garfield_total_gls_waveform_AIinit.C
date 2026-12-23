#include "../../../../../../analysis/sim/public/MatrixUtils.h"

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <iostream>

// 输入为同一批独立验证的总波形及 GLS 结果，按原事例顺序配对。标定必须与 GLS 使用的相同。
void garfield_total_gls_waveform_AIinit(const char* residual_file, const char* reconstruction_file,
                                      const char* calibration_file, const char* output_file) {
    // ===== 1. 读取观测、已保存的拟合残差与 GLS 标定 =====
    TFile residual_input(residual_file, "READ"), gls_input(reconstruction_file, "READ");
    TFile calibration_input(calibration_file, "READ");
    auto* observed_events = residual_input.Get<TTree>("data/X_center/events");
    auto* fitted_events = gls_input.Get<TTree>("data/X_center/events");
    const auto* A = gls_input.Get<TMatrixD>("data/X_center/A");
    const auto* mat_vwave_training = calibration_input.Get<TMatrixD>("data/X_center/Vwave_training");
    const auto* vec_waveform_bias = calibration_input.Get<TVectorD>("data/X_center/training_mean_residual");
    const auto* mat_vwave_after_fit = gls_input.Get<TMatrixD>("data/X_center/Vwave_after_fit");
    if (!observed_events || !fitted_events || !A || !mat_vwave_training || !vec_waveform_bias || !mat_vwave_after_fit ||
        fitted_events->GetEntries() == 0 || observed_events->GetEntries() != fitted_events->GetEntries()) {
        std::cerr << "无法配对总波形与 GLS 事例：" << reconstruction_file << '\n';
        return;
    }
    // 【定义】N 为原 GLS 白化左零空间的投影矩阵，用来算卡方，自由度是 N 的行数。
    const auto gls_result = SimAnalysis::WhitenWithExactConstraints(*A, *mat_vwave_training);
    const int degrees_of_freedom = gls_result.N.GetNrows();
    if (degrees_of_freedom <= 0) {
        std::cerr << "GLS 白化后无剩余自由度：" << reconstruction_file << '\n';
        return;
    }

    // ===== 2. 用已保存的残差还原回代波形并计算卡方 =====
    constexpr int kSamples = 28;
    int event = 0, matched_event = 0, ne = 0;
    TVectorD observed(kSamples), prediction(kSamples), waveform_residual(kSamples);
    double waveform_rms = 0., chi_square = 0.;
    observed_events->SetBranchAddress("event", &event);
    observed_events->SetBranchAddress("ne", &ne);
    observed_events->SetBranchAddress("observed", observed.GetMatrixArray());
    fitted_events->SetBranchAddress("event", &matched_event);
    fitted_events->SetBranchAddress("waveform_residual", waveform_residual.GetMatrixArray());

    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法写入 GLS 回代统计：" << output_file << '\n';
        return;
    }
    auto* data_directory = output.mkdir("data");
    data_directory->mkdir("X_center")->cd();
    TTree t_events("events", "X_center GLS 回代波形、残差和卡方");
    t_events.Branch("event", &event);
    t_events.Branch("ne", &ne);
    t_events.Branch("observed", observed.GetMatrixArray(), "observed[28]/D");
    t_events.Branch("prediction", prediction.GetMatrixArray(), "prediction[28]/D");
    t_events.Branch("waveform_residual", waveform_residual.GetMatrixArray(), "waveform_residual[28]/D");
    t_events.Branch("waveform_residual_rms", &waveform_rms);
    t_events.Branch("chi_square", &chi_square);
    TVectorD vec_mean_observed(kSamples), vec_mean_prediction(kSamples), vec_mean_residual(kSamples);
    const Long64_t validation_count = fitted_events->GetEntries();
    for (Long64_t i_evt = 0; i_evt < validation_count; ++i_evt) {
        if (observed_events->GetEntry(i_evt) <= 0 || fitted_events->GetEntry(i_evt) <= 0 || event != matched_event) {
            std::cerr << "GLS 事例号不匹配，条目 " << i_evt << '\n';
            return;
        }
        prediction = observed - waveform_residual;
        const TVectorD vec_centered = observed - *vec_waveform_bias;
        chi_square = TVectorD(gls_result.N * vec_centered).Norm2Sqr();
        waveform_rms = std::sqrt(waveform_residual.GetSub(1, 27).Norm2Sqr() / 27.);
        vec_mean_observed += observed;
        vec_mean_prediction += prediction;
        vec_mean_residual += waveform_residual;
        if (t_events.Fill() < 0) {
            std::cerr << "无法保存 GLS 波形事例：" << event << '\n';
            return;
        }
    }

    // ===== 3. 保存与总波形画图入口一致的统计 =====
    vec_mean_observed *= 1. / validation_count;
    vec_mean_prediction *= 1. / validation_count;
    vec_mean_residual *= 1. / validation_count;
    vec_mean_observed.Write("mean_observed");
    vec_mean_prediction.Write("mean_predicted");
    vec_mean_residual.Write("mean_residual");
    mat_vwave_after_fit->Write("Vwave_validation");
    TParameter<Long64_t>("validation_count", validation_count).Write();
    TParameter<int>("degrees_of_freedom", degrees_of_freedom).Write();
    t_events.Write();
    data_directory->cd();
    TNamed("residual_file", residual_file).Write();
    TNamed("reconstruction_file", reconstruction_file).Write();
    TNamed("calibration_file", calibration_file).Write();
    TNamed("definition", "回代波形为观测减 GLS 已保存残差。卡方为施加精确条件后，"
                         "GLS 白化左零空间中观测的平方和。").Write();
}
