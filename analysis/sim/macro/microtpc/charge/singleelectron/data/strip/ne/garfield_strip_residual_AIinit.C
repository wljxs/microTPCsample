#include "../../../../../../../pubilc/MatrixUtils.h"
#include "../garfield_strip_channels_AIinit.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <iostream>

// 读新版逐条标定和正 ne 奇数验证事例，波形 28 点、间隔 25 ns。
// maxEntries 限制每种模式的输入条目数，0 用全量。每条至少两条有效验证波形。
void garfield_strip_residual_AIinit(const char* calibration_file, const char* validation_file,
                                   const char* output_file, Long64_t max_entries = 0) {
    TFile file_cal(calibration_file, "READ"), file_in(validation_file, "READ");
    const auto* named_cal_status = file_cal.Get<TNamed>("data/solve_status");
    if (file_in.IsZombie() || !named_cal_status || TString(named_cal_status->GetTitle()) != "success") {
        std::cerr << "无法读取逐条标定或验证输入\n";
        return;
    }
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建逐条验证结果：" << output_file << '\n';
        return;
    }
    auto* dir_data = file_out.mkdir("data");
    dir_data->cd();
    TNamed named_status("solve_status", "failed");
    named_status.Write();
    TNamed("calibration_file", calibration_file).Write();
    TNamed("validation_input_file", validation_file).Write();
    TNamed("definition", "每条跳过全零列，比较 ne 乘单位电子响应和直接训练均值。"
                         "不重做邻条筛选。残差为观测减预测，波形 RMS 只用 25–675 ns。").Write();
    constexpr int kSamples = 28;
    const char* methods[] = {"ne", "mean"};
    TDirectory* dir_methods[]{dir_data->mkdir(methods[0])->mkdir("strips"),
                              dir_data->mkdir(methods[1])->mkdir("strips")};
    for (int i_mode = 0; i_mode < 3; ++i_mode) {
        auto* t_validation = file_in.Get<TTree>(Form("modes/%s/validation", GarfieldStrip::kModes[i_mode]));
        if (!t_validation) {
            std::cerr << "缺少逐条验证树：" << GarfieldStrip::kModes[i_mode] << '\n';
            return;
        }
        int event = 0, ne = 0;
        TMatrixD mat_waveforms(kSamples, GarfieldStrip::kSizes[i_mode]);
        auto* mat_signal = &mat_waveforms;
        t_validation->SetBranchStatus("*", 0);
        for (const char* branch : {"event", "ne", "strip_signal"})
            t_validation->SetBranchStatus(branch, 1);
        t_validation->SetBranchAddress("event", &event);
        t_validation->SetBranchAddress("ne", &ne);
        t_validation->SetBranchAddress("strip_signal", &mat_signal);
        const Long64_t limit = max_entries == 0 ? t_validation->GetEntries() :
                                                   std::min(max_entries, t_validation->GetEntries());

        for (int i_strip = 0; i_strip < GarfieldStrip::kSizes[i_mode]; ++i_strip) {
            const int channel = GarfieldStrip::kChannels[i_mode][i_strip];
            const TString path = Form("data/channel%d", channel);
            const auto* p_unit_response = file_cal.Get<TVectorD>(path + "/unit_ne_response");
            const auto* p_mean_train = file_cal.Get<TVectorD>(path + "/training_mean_waveform");
            const auto* p_train_count = file_cal.Get<TParameter<Long64_t>>(path + "/training_count");
            if (!p_unit_response || !p_mean_train || !p_train_count) {
                std::cerr << "缺少本条训练标定：" << path << '\n';
                return;
            }
            for (int i_method = 0; i_method < 2; ++i_method) {
                // ===== 1. 对本条有效验证事例做固定预测 =====
                dir_methods[i_method]->mkdir(Form("channel%d", channel))->cd();
                double rms_event = 0.;
                TVectorD vec_observed(kSamples), vec_pred(kSamples), vec_res(kSamples);
                TVectorD vec_mean_obs(kSamples), vec_mean_pred(kSamples), vec_mean_res(kSamples);
                std::vector<TVectorD> vec_res_samples;
                TTree t_events("events", "独立验证单条波形，ne 是整次雪崩电子数");
                t_events.Branch("event", &event);
                t_events.Branch("ne", &ne);
                if (i_method == 0)
                    t_events.Branch("observed", vec_observed.GetMatrixArray(), "observed[28]/D");
                t_events.Branch("prediction", vec_pred.GetMatrixArray(), "prediction[28]/D");
                t_events.Branch("residual", vec_res.GetMatrixArray(), "residual[28]/D");
                t_events.Branch("eventRMS", &rms_event);
                for (Long64_t i_entry = 0; i_entry < limit; ++i_entry) {
                    if (t_validation->GetEntry(i_entry) <= 0) {
                        std::cerr << "逐条验证读取失败，条目 " << i_entry << '\n';
                        return;
                    }
                    vec_observed = TVectorD(TMatrixDColumn_const(*mat_signal, i_strip));
                    if (vec_observed.Norm2Sqr() == 0.)
                        continue;
                    vec_pred = i_method == 0 ? double(ne) * *p_unit_response : *p_mean_train;
                    vec_res = vec_observed - vec_pred;
                    rms_event = std::sqrt(vec_res.GetSub(1, 27).Norm2Sqr() / 27.);
                    vec_mean_obs += vec_observed;
                    vec_mean_pred += vec_pred;
                    vec_mean_res += vec_res;
                    vec_res_samples.push_back(vec_res);
                    t_events.Fill();
                }

                // ===== 2. 保存独立验证均值、时间协方差和 RMS =====
                const Long64_t count = vec_res_samples.size();
                if (count < 2) {
                    std::cerr << "逐条验证事例不足：" << GarfieldStrip::kLabels[channel] << '\n';
                    return;
                }
                vec_mean_obs *= 1. / count;
                vec_mean_pred *= 1. / count;
                vec_mean_res *= 1. / count;
                TMatrixD mat_vwave(kSamples, kSamples);
                double sum_square = 0.;
                for (const auto& vec_sample : vec_res_samples) {
                    mat_vwave.Rank1Update(vec_sample - vec_mean_res, 1.);
                    sum_square += vec_sample.GetSub(1, 27).Norm2Sqr();
                }
                mat_vwave *= 1. / (count - 1);
                t_events.Write();
                vec_mean_obs.Write("mean_observed");
                vec_mean_pred.Write("mean_predicted");
                vec_mean_res.Write("mean_residual");
                mat_vwave.Write("Vwave_validation");
                SimAnalysis::Correlation(mat_vwave).Write("Rwave_validation");
                p_train_count->Write();
                TParameter<Long64_t>("validation_count", count).Write();
                TParameter<double>("bias_rms", std::sqrt(vec_mean_res.GetSub(1, 27).Norm2Sqr() / 27.)).Write();
                TParameter<double>("waveform_rmse", std::sqrt(sum_square / (27. * count))).Write();
            }
        }
        t_validation->ResetBranchAddresses();
    }
    dir_data->cd();
    named_status.SetTitle("success");
    named_status.Write("", TObject::kOverwrite);
}
