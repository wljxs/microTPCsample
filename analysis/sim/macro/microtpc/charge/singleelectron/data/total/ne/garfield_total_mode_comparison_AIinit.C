#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

// 读取同批正 ne 独立验证的三个模式总波形。28 点为 0–675 ns、25 ns 间隔。
void garfield_total_mode_comparison_AIinit(const char* validation_file, const char* output_file) {
    // ===== 1. 读取同一批事例的三个模式总波形 =====
    constexpr int kModes = 3, kSamples = 28;
    const char* kModeNames[]{"X_center", "X_between", "Y_center"};
    TFile input(validation_file, "READ");
    TTree* vec_validation[kModes]{};
    int event_id[kModes]{}, ne[kModes]{};
    TVectorD* vec_waveform[kModes]{};
    for (int i_mode = 0; i_mode < kModes; ++i_mode) {
        vec_validation[i_mode] = input.Get<TTree>(TString::Format("modes/%s/validation", kModeNames[i_mode]));
        if (!vec_validation[i_mode] || vec_validation[i_mode]->GetEntries() < 2 ||
            vec_validation[i_mode]->GetEntries() != vec_validation[0]->GetEntries()) {
            std::cerr << "无法读取同批模式总波形：" << kModeNames[i_mode] << '\n';
            return;
        }
        vec_validation[i_mode]->SetBranchStatus("*", 0);
        vec_validation[i_mode]->SetBranchStatus("event", 1);
        vec_validation[i_mode]->SetBranchStatus("ne", 1);
        vec_validation[i_mode]->SetBranchStatus("total_signal", 1);
        vec_validation[i_mode]->SetBranchAddress("event", &event_id[i_mode]);
        vec_validation[i_mode]->SetBranchAddress("ne", &ne[i_mode]);
        vec_validation[i_mode]->SetBranchAddress("total_signal", &vec_waveform[i_mode]);
    }
    const Long64_t count = vec_validation[0]->GetEntries();
    const int kLeft[]{0, 0, 1}, kRight[]{1, 2, 2}; // 每对差值取左侧模式减右侧模式。
    TVectorD vec_waveform_sum[]{TVectorD(kSamples), TVectorD(kSamples), TVectorD(kSamples)};
    double vec_sum_squared[kModes]{}, vec_max_abs_difference[kModes]{};
    for (Long64_t i_evt = 0; i_evt < count; ++i_evt) {
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            if (vec_validation[i_mode]->GetEntry(i_evt) <= 0 || event_id[i_mode] != event_id[0] || ne[i_mode] != ne[0]) {
                std::cerr << "三个模式的验证事例无法配对，条目 " << i_evt << '\n';
                return;
            }
            vec_waveform_sum[i_mode] += *vec_waveform[i_mode];
        }
        for (int i_pair = 0; i_pair < kModes; ++i_pair) {
            const TVectorD vec_pair_difference = *vec_waveform[kLeft[i_pair]] - *vec_waveform[kRight[i_pair]];
            vec_sum_squared[i_pair] += vec_pair_difference.Norm2Sqr();
            vec_max_abs_difference[i_pair] = std::max({vec_max_abs_difference[i_pair], std::abs(vec_pair_difference.Min()),
                                               std::abs(vec_pair_difference.Max())});
        }
    }
    // ===== 2. 求原幅度均值和每个采样点的事例间样本 SD =====
    TMatrixD mat_mean(kModes, kSamples), mat_waveform_sd(kModes, kSamples);
    for (int i_mode = 0; i_mode < kModes; ++i_mode) {
        const TVectorD vec_mean_waveform = (1. / count) * vec_waveform_sum[i_mode];
        TMatrixDRow(mat_mean, i_mode) = vec_mean_waveform; // 每行保存一个模式的 28 点均值。
        double vec_sum_centered_squares[kSamples]{};
        auto* validation_tree = vec_validation[i_mode];
        validation_tree->SetBranchStatus("event", 0);
        validation_tree->SetBranchStatus("ne", 0);
        for (Long64_t i_evt = 0; i_evt < count; ++i_evt) {
            if (validation_tree->GetEntry(i_evt) <= 0) {
                std::cerr << "无法读入计算 SD 的总波形：" << kModeNames[i_mode] << "，条目 " << i_evt << '\n';
                return;
            }
            for (int i_t = 0; i_t < kSamples; ++i_t) {
                const double centered_value = (*vec_waveform[i_mode])[i_t] - vec_mean_waveform[i_t];
                vec_sum_centered_squares[i_t] += centered_value * centered_value;
            }
        }
        for (int i_t = 0; i_t < kSamples; ++i_t)
            mat_waveform_sd(i_mode, i_t) = std::sqrt(vec_sum_centered_squares[i_t] / (count - 1));
        validation_tree->ResetBranchAddresses();
    }

    // ===== 3. 保存两两差值及 RMS =====
    TMatrixD mat_difference(kModes, kSamples), mat_sd_difference(kModes, kSamples);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法写入模式对照结果：" << output_file << '\n';
        return;
    }
    output.mkdir("data")->cd();
    std::string mode_left, mode_right;
    Long64_t validation_count = count;
    double mean_rms = 0., sd_rms = 0., event_rmse = 0., max_abs = 0.;
    TTree t_summary("pairs", "总波形逐事例、均值及样本 SD 的两两差异");
    t_summary.Branch("left", &mode_left);
    t_summary.Branch("right", &mode_right);
    t_summary.Branch("count", &validation_count);
    t_summary.Branch("mean_waveform_diff_rms", &mean_rms);
    t_summary.Branch("waveform_sd_diff_rms", &sd_rms);
    t_summary.Branch("event_waveform_diff_rmse", &event_rmse);
    t_summary.Branch("max_abs_event_diff", &max_abs);
    for (int i_pair = 0; i_pair < kModes; ++i_pair) {
        mode_left = kModeNames[kLeft[i_pair]];
        mode_right = kModeNames[kRight[i_pair]];
        const TVectorD vec_mean_diff = TVectorD(TMatrixDRow_const(mat_mean, kLeft[i_pair])) -
                                 TVectorD(TMatrixDRow_const(mat_mean, kRight[i_pair]));
        const TVectorD vec_sd_diff = TVectorD(TMatrixDRow_const(mat_waveform_sd, kLeft[i_pair])) -
                                TVectorD(TMatrixDRow_const(mat_waveform_sd, kRight[i_pair]));
        TMatrixDRow(mat_difference, i_pair) = vec_mean_diff;
        TMatrixDRow(mat_sd_difference, i_pair) = vec_sd_diff;
        mean_rms = std::sqrt(vec_mean_diff.Norm2Sqr() / kSamples);
        sd_rms = std::sqrt(vec_sd_diff.Norm2Sqr() / kSamples);
        event_rmse = std::sqrt(vec_sum_squared[i_pair] / (count * double(kSamples)));
        max_abs = vec_max_abs_difference[i_pair];
        t_summary.Fill();
    }
    mat_mean.Write("mean_total_waveform");
    mat_difference.Write("mean_difference");
    mat_waveform_sd.Write("total_waveform_sd");
    mat_sd_difference.Write("sd_difference");
    t_summary.Write();
    TNamed("validation_file", validation_file).Write();
    TNamed("definition", "28 点 0–675 ns。三个模式各自使用邻条筛选前的总波形，极性沿用输入。"
                         "均值、SD 及两两差值使用原始模拟幅度。每点 SD 为同一模式原观测总波形的事例间样本 SD，"
                         "方差分母为 N−1。"
                         "逐事例 RMSE 对全部事例及采样点的原幅度差求均方根。").Write();
}
