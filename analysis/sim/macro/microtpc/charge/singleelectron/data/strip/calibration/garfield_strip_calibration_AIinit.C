#include "../../../../../../../pubilc/MatrixUtils.h"
#include "../garfield_strip_channels_AIinit.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <iostream>

// 输入新版 training.root，modes 下各模式保存正 ne 偶数事例和 28×条数的 strip_signal。
// 每条至少两条非零训练波形；整形 50 ns，0–675 ns，间隔 25 ns。
void garfield_strip_calibration_AIinit(const char* training_file, const char* output_file) {
    TFile file_in(training_file, "READ");
    if (file_in.IsZombie()) {
        std::cerr << "无法打开逐条训练输入：" << training_file << '\n';
        return;
    }
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建逐条标定：" << output_file << '\n';
        return;
    }
    auto* dir_data = file_out.mkdir("data");
    dir_data->cd();
    TNamed named_status("solve_status", "failed");
    named_status.Write();
    TNamed("training_input_file", training_file).Write();
    TNamed("definition", "各条使用本条非零的正 ne 偶数事例。单位电子响应为波形之和除以 ne 之和。"
                         "直接训练均值从前处理读取。训练残差为观测减 ne 乘响应，样本协方差分母为 N−1。").Write();

    constexpr int kSamples = 28;
    for (int i_mode = 0; i_mode < 3; ++i_mode) {
        const TString path = Form("modes/%s", GarfieldStrip::kModes[i_mode]);
        auto* t_training = file_in.Get<TTree>(path + "/training");
        const auto* mat_mean_strip = file_in.Get<TMatrixD>(path + "/training_mean_strip_waveform");
        if (!t_training || !mat_mean_strip) {
            std::cerr << "缺少逐条训练数据：" << path << '\n';
            return;
        }
        int ne = 0;
        TMatrixD mat_observed(kSamples, GarfieldStrip::kSizes[i_mode]); // 本事例的逐条波形，列为条位。
        auto* mat_signal = &mat_observed;
        t_training->SetBranchStatus("*", 0);
        t_training->SetBranchStatus("ne", 1);
        t_training->SetBranchStatus("strip_signal", 1);
        t_training->SetBranchAddress("ne", &ne);
        t_training->SetBranchAddress("strip_signal", &mat_signal);

        for (int i_strip = 0; i_strip < GarfieldStrip::kSizes[i_mode]; ++i_strip) {
            const int channel = GarfieldStrip::kChannels[i_mode][i_strip];
            // ===== 1. 累加本条有效训练波形及对应电子数 =====
            TVectorD vec_waveform_sum(kSamples), vec_norm_sum(kSamples);
            double sum_ne = 0.;
            std::vector<TVectorD> vec_waveforms;
            std::vector<int> vec_ne;
            for (Long64_t i_entry = 0; i_entry < t_training->GetEntries(); ++i_entry) {
                if (t_training->GetEntry(i_entry) <= 0) {
                    std::cerr << "逐条训练读取失败，条目 " << i_entry << '\n';
                    return;
                }
                const TVectorD vec_waveform(TMatrixDColumn_const(*mat_signal, i_strip));
                if (vec_waveform.Norm2Sqr() == 0.)
                    continue;
                vec_waveform_sum += vec_waveform;
                sum_ne += ne;
                for (int i_t = 0; i_t < kSamples; ++i_t)
                    vec_norm_sum[i_t] += vec_waveform[i_t] / ne;
                vec_waveforms.push_back(vec_waveform);
                vec_ne.push_back(ne);
            }
            const Long64_t count = vec_waveforms.size();
            if (count < 2) {
                std::cerr << "逐条训练样本不足：" << GarfieldStrip::kLabels[channel] << '\n';
                return;
            }

            // ===== 2. 保存单位电子响应、训练均值和残差协方差 =====
            const TVectorD vec_unit_response = (1. / sum_ne) * vec_waveform_sum;
            const TVectorD vec_mean_train(TMatrixDColumn_const(*mat_mean_strip, i_strip));
            const TVectorD vec_mean_unit_ne = (1. / count) * vec_norm_sum; // 用于旧响应定义对照。
            TVectorD vec_mean_res(kSamples);
            for (Long64_t i_entry = 0; i_entry < count; ++i_entry)
                vec_mean_res += vec_waveforms[i_entry] - double(vec_ne[i_entry]) * vec_unit_response;
            vec_mean_res *= 1. / count;
            TMatrixD mat_vwave(kSamples, kSamples);
            for (Long64_t i_entry = 0; i_entry < count; ++i_entry) {
                const TVectorD vec_centered = vec_waveforms[i_entry] - double(vec_ne[i_entry]) * vec_unit_response
                                              - vec_mean_res;
                mat_vwave.Rank1Update(vec_centered, 1.);
            }
            mat_vwave *= 1. / (count - 1);
            dir_data->mkdir(Form("channel%d", channel))->cd();
            vec_unit_response.Write("unit_ne_response");
            vec_mean_train.Write("training_mean_waveform");
            vec_mean_unit_ne.Write("mean_of_unit_ne_waveforms");
            vec_mean_res.Write("training_mean_residual");
            mat_vwave.Write("Vwave_training");
            TParameter<Long64_t>("training_count", count).Write();
        }
        t_training->ResetBranchAddresses();
    }
    dir_data->cd();
    named_status.SetTitle("success");
    named_status.Write("", TObject::kOverwrite);
}
