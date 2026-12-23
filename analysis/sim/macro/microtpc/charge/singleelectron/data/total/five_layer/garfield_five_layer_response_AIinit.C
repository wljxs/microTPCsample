#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TVectorD.h>

#include <iostream>

// 读取 calibration_directory/tier0–4/calibration.root 中同一条件的 X_center 总波形标定。
void garfield_five_layer_response_AIinit(const char* calibration_directory, const char* output_file) {
    constexpr int kSamples = 28, kLayers = 5;
    // 【定义】A 为 28×5，逐列保存各层训练总波形和除以同批训练 ne 和的单位电子响应。
    TMatrixD A(kSamples, kLayers), mat_training_mean_waveform(kSamples, kLayers);
    TVectorD vec_sample_time(kSamples);
    for (int i_t = 0; i_t < kSamples; ++i_t)
        vec_sample_time[i_t] = 25. * i_t;

    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建五层响应文件：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed status_named("response_status", "failed");
    status_named.Write();
    TNamed("calibration_directory", calibration_directory).Write();
    TNamed("definition", "X_center 的 28 点原幅度单位电子响应，列按 tier0–4 排列。"
                         "使用正 ne 偶数事例，保留真实漂移时延和既有极性。").Write();
    vec_sample_time.Write("sample_time_ns");
    auto* mode_directory = data->mkdir("X_center");
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        const TString tier_name = TString::Format("tier%d", i_layer);
        TFile calibration_input(TString::Format("%s/%s/calibration.root", calibration_directory, tier_name.Data()), "READ");
        const auto* vec_response = calibration_input.Get<TVectorD>("data/X_center/unit_ne_response");
        const auto* vec_mean_waveform = calibration_input.Get<TVectorD>("data/X_center/training_mean_waveform");
        const auto* vec_mean_residual = calibration_input.Get<TVectorD>("data/X_center/training_mean_residual");
        const auto* mat_vwave = calibration_input.Get<TMatrixD>("data/X_center/Vwave_training");
        const auto* training_count_param = calibration_input.Get<TParameter<Long64_t>>("data/X_center/training_count");
        if (!vec_response || !vec_mean_waveform || !vec_mean_residual || !mat_vwave || !training_count_param) {
            std::cerr << "无法读取 " << tier_name << " 的训练标定：" << calibration_input.GetName() << '\n';
            return;
        }
        // 把本层的两个 28 点向量复制到各自矩阵的第 i_layer 列。
        TMatrixDColumn(A, i_layer) = *vec_response;
        TMatrixDColumn(mat_training_mean_waveform, i_layer) = *vec_mean_waveform;
        mode_directory->mkdir(tier_name)->cd();
        vec_mean_residual->Write("training_mean_residual");
        mat_vwave->Write("Vwave_training");
        training_count_param->Write();
    }
    mode_directory->cd();
    if (A.Write("A") <= 0 || mat_training_mean_waveform.Write("training_mean_waveform") <= 0) {
        std::cerr << "无法保存五层响应矩阵：" << output_file << '\n';
        return;
    }
    data->cd();
    status_named.SetTitle("success");
    status_named.Write("", TObject::kOverwrite);
}
