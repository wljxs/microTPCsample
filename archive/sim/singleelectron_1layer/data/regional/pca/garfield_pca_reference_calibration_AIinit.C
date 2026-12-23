#include "../../../../../../analysis/sim/public/MatrixUtils.h"

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TVectorD.h>

#include <iostream>

// 读取正 ne 偶数训练波形。固定全体单位电子响应，估计本格训练残差的均值和协方差。
void garfield_pca_reference_calibration_AIinit(const char* training_file, const char* reference_calibration_file,
                                              const char* output_file) {
    // ===== 1. 读取全体响应和本格独立的训练输入 =====
    TFile input(training_file, "READ"), reference(reference_calibration_file, "READ");
    auto* training = input.Get<TTree>("modes/X_center/training");
    const auto* response = reference.Get<TVectorD>("data/X_center/unit_ne_response");
    if (!training || !response || training->GetEntries() < 2) {
        std::cerr << "无法读取全体响应或本格训练波形：" << training_file << '\n';
        return;
    }
    int ne = 0;
    TVectorD vec_waveform(28);
    auto* total_signal_ptr = &vec_waveform;
    training->SetBranchStatus("*", 0);
    training->SetBranchStatus("ne", 1);
    training->SetBranchStatus("total_signal", 1);
    training->SetBranchAddress("ne", &ne);
    training->SetBranchAddress("total_signal", &total_signal_ptr);

    // ===== 2. 用固定响应计算本格训练残差统计 =====
    const Long64_t count = training->GetEntries();
    TMatrixD mat_training_residuals(count, 28);
    for (Long64_t i_evt = 0; i_evt < count; ++i_evt) {
        if (training->GetEntry(i_evt) <= 0) {
            std::cerr << "无法读取训练波形，条目 " << i_evt << '\n';
            return;
        }
        const TVectorD vec_residual = *total_signal_ptr - double(ne) * *response;
        TMatrixDRow(mat_training_residuals, i_evt) = vec_residual; // 第 i_evt 行保存一条 28 点训练残差。
    }
    const TVectorD vec_training_mean = SimAnalysis::Mean(mat_training_residuals);
    const TMatrixD Vwave = SimAnalysis::Covariance(mat_training_residuals);

    // ===== 3. 以总波形标定格式写出，供本格 PCA 和验证复用 =====
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建固定响应标定：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->mkdir("X_center")->cd();
    response->Write("unit_ne_response");
    vec_training_mean.Write("training_mean_residual");
    Vwave.Write("Vwave_training");
    TParameter<Long64_t>("training_count", count).Write();
    data->cd();
    TNamed("training_input_file", training_file).Write();
    TNamed("reference_calibration_file", reference_calibration_file).Write();
    TNamed("definition", "全体单位电子响应固定不变。各格独立估计训练残差均值和 N−1 样本协方差。").Write();
}
