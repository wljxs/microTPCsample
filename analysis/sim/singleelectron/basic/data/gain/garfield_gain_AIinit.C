#include <TF1.h>
#include <TFile.h>
#include <TFitResult.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

// 训练与验证 gain 树各含不重叠的 event（非负 int）和 ne（非负 int）。
void garfield_gain_AIinit(const char* training_file, const char* validation_file, const char* output_file) {
    // ===== 1. 合并训练和验证增益，只按事例统计一次 =====
    TFile file_training(training_file, "READ"), file_validation(validation_file, "READ");
    const auto* sample_definition = file_training.Get<TNamed>("sample_definition");
    std::vector<int> vec_gain;
    std::vector<bool> vec_seen;
    int event = 0, ne = 0;
    for (auto* file_in : {&file_training, &file_validation}) {
        auto* t_gain = file_in->Get<TTree>("gain");
        if (!t_gain) {
            std::cerr << "无法读取增益树：" << file_in->GetName() << '\n';
            return;
        }
        t_gain->SetBranchStatus("*", 0);
        t_gain->SetBranchStatus("event", 1);
        t_gain->SetBranchStatus("ne", 1);
        t_gain->SetBranchAddress("event", &event);
        t_gain->SetBranchAddress("ne", &ne);
        for (Long64_t i_entry = 0; i_entry < t_gain->GetEntries(); ++i_entry) {
            if (t_gain->GetEntry(i_entry) <= 0 || event < 0 || ne < 0) {
                std::cerr << "无法读取有效增益事例：" << file_in->GetName() << "，条目 " << i_entry << '\n';
                return;
            }
            if (static_cast<std::size_t>(event) >= vec_seen.size())
                vec_seen.resize(static_cast<std::size_t>(event) + 1);
            if (vec_seen[event]) {
                std::cerr << "增益事例号重复：" << event << '\n';
                return;
            }
            vec_seen[event] = true;
            vec_gain.push_back(ne);
        }
        t_gain->ResetBranchAddresses();
    }
    if (vec_gain.empty()) {
        std::cerr << "没有增益事例。\n";
        return;
    }

    // ===== 2. 保留零增益，只拟合正增益谱 =====
    const int max_gain = *std::max_element(vec_gain.begin(), vec_gain.end());
    const double bin_width = std::max(1., std::ceil((max_gain + 1.) / 100.));
    TH1D h_spectrum("gain_spectrum", "Avalanche gain;ne [electrons];Events / bin",
                    100, -.5, 100. * bin_width - .5);
    TH1D h_positive("positive_gain_spectrum", h_spectrum.GetTitle(), 100, -.5, 100. * bin_width - .5);
    h_spectrum.SetDirectory(nullptr);
    h_positive.SetDirectory(nullptr);
    Long64_t count = vec_gain.size(), n_positive = 0, n_zero = 0;
    double total_gain = 0.;
    for (int value : vec_gain) {
        h_spectrum.Fill(value);
        if (value > 0) {
            h_positive.Fill(value);
            ++n_positive;
        } else {
            ++n_zero;
        }
        total_gain += value;
    }
    double mean_gain = total_gain / count;
    double mean_positive = n_positive > 0 ? total_gain / n_positive : std::numeric_limits<double>::quiet_NaN();
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法写入增益分析：" << output_file << '\n';
        return;
    }
    file_out.mkdir("data")->cd();
    int fit_status = -1;
    bool is_fit_valid = false;
    if (n_positive > 3) {
        // 【定义】Polya 是 Gamma(shape=1+theta, scale=mean_gain/(1+theta))。
        TF1 f_polya("polyaGain", "[0]*ROOT::Math::gamma_pdf(x,[2]+1.,[1]/([2]+1.))", 0.,
                    h_positive.GetXaxis()->GetXmax());
        f_polya.SetParNames("NfitBinWidth", "meanGain", "theta");
        f_polya.SetParameters(n_positive * bin_width, mean_positive, .5);
        f_polya.SetParLimits(0, 1.e-6, std::max(1., 10. * n_positive * bin_width));
        f_polya.SetParLimits(1, 1.e-6, 10. * std::max(1., double(max_gain)));
        f_polya.SetParLimits(2, 0., 1000.);
        const TFitResultPtr fit_result = h_positive.Fit(&f_polya, "LIS0NQ");
        fit_status = int(fit_result);
        is_fit_valid = fit_result.Get() && fit_result->IsValid() && fit_status == 0;
        if (fit_result.Get())
            fit_result->Write("polya_fit_result");
        if (is_fit_valid)
            f_polya.Write("polya");
    }
    if (!is_fit_valid)
        std::cerr << "Polya 拟合未成功，status=" << fit_status << '\n';

    // ===== 3. 保存增益分箱、拟合状态和样本说明 =====
    TTree t_statistics("gain_statistics", "增益 G=ne");
    t_statistics.Branch("events", &count);
    t_statistics.Branch("positive_events", &n_positive);
    t_statistics.Branch("zero_events", &n_zero);
    t_statistics.Branch("mean_gain", &mean_gain);
    t_statistics.Branch("mean_positive_gain", &mean_positive);
    t_statistics.Fill();
    t_statistics.Write();
    h_spectrum.Write();
    h_positive.Write();
    TParameter<int>("polya_fit_status", fit_status).Write();
    TNamed("training_file", training_file).Write();
    TNamed("validation_file", validation_file).Write();
    TNamed("sample_definition", sample_definition ? sample_definition->GetTitle() :
           "输入增益树中的生成事例，原有零增益保留。").Write();
    TNamed("definition", "增益为 ne，不施加波形筛选。正增益以旧 Polya 口径拟合：100 等宽箱，"
                         "箱宽为 ceil((最大 ne+1)/100) 且至少 1，含空箱的 Poisson 似然按箱积分。"
                         "theta 初值 0.5，限制为 0–1000，拟合失败记录状态。").Write();
}
