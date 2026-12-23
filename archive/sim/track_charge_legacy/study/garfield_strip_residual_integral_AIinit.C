#include "../../../../analysis/sim/public/RootPlotUtils.h"
#include "../../../../analysis/sim/public/SimulationResponse.h"
#include <TH1D.h>
#include <TMath.h>
#include <TLegend.h>
#include <TLatex.h>
#include <random>
#include <map>
#include <TGraph.h>
#include <TProfile2D.h>
#include <TF1.h>
#include <TFitResultPtr.h>
#include <TPaveText.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <nlohmann/json.hpp>
#include <algorithm>
#include <array>
#include <iostream>

// 输入要求：逐条电荷分析ROOT，含waveforms、A_X/Y、wave_residual_mean_X/Y及configuration。
// observed是未扣均值的整形加噪总波形；truth_ne为五层事件MC电子数，n_strips>0。
// 原始文件需有tree.event/types/waveforms；只支持当前无权NNLS配置。
// 训练积分标定及逐时间点线性均值模型，独立验证三种修正；原有分析文件不改动。
void garfield_strip_residual_integral_AIinit(const char* analysis_file,
                                            const char* output_file = "result/sim/microtpc/charge/track/strip/study/residual_integral/normal/tau50ns/dt25ns/residual_integral_correction.root") {
    // ===== 1. 读取逐条分析的总观测、模型与训练标记 =====
    TFile file_input(analysis_file, "READ");
    auto* t_waves = file_input.Get<TTree>("waveforms");
    auto* named_configuration = file_input.Get<TNamed>("configuration");
    if (file_input.IsZombie() || !t_waves || !named_configuration || !file_input.Get<TTree>("strip_charges"))
        throw std::runtime_error("Cannot read strip charge analysis");
    const auto json_configuration = nlohmann::json::parse(named_configuration->GetTitle());
    TMatrixD* mat_a[2]{file_input.Get<TMatrixD>("A_X"), file_input.Get<TMatrixD>("A_Y")};
    TVectorD* fixed_mean[2]{file_input.Get<TVectorD>("wave_residual_mean_X"), file_input.Get<TVectorD>("wave_residual_mean_Y")};
    if (!mat_a[0] || !mat_a[1] || !fixed_mean[0] || !fixed_mean[1]) throw std::runtime_error("Missing strip response or mean");
    int event_id = 0, axis = 0, n_strips = 0;
    bool is_calibration = false;
    double truth_ne[5]{};
    std::vector<double>* vec_observed = nullptr;
    t_waves->SetBranchAddress("event", &event_id); t_waves->SetBranchAddress("direction", &axis);
    t_waves->SetBranchAddress("n_strips", &n_strips); t_waves->SetBranchAddress("calibration", &is_calibration);
    t_waves->SetBranchAddress("truth_ne", truth_ne); t_waves->SetBranchAddress("observed", &vec_observed);

    // ===== 2. 仅用训练事件将原始波形积分换算为电子数 =====
    // I=dt*sum(y)，单位为缩放后幅度*ns；c=sum(I*QMC)/sum(I^2)，Qint=c*I。
    // 此诊断使用未扣均值的波形积分，不沿用draw宏扣均值后的积分标定。
    double sum_iq[2]{}, sum_ii[2]{}, integral_gain[2]{};
    std::vector<double> training_integrals[2];
    for (Long64_t i_entry = 0; i_entry < t_waves->GetEntries(); ++i_entry) {
        if (t_waves->GetEntry(i_entry) <= 0) throw std::runtime_error("Cannot read training waveform");
        if (!is_calibration) continue;
        double integral = 0., total_truth = 0.;
        for (double value : *vec_observed) integral += json_configuration.at("electronics").at("sampleInterval").get<double>() * value;
        for (double value : truth_ne) total_truth += value;
        sum_iq[axis] += integral * total_truth; sum_ii[axis] += integral * integral;
        training_integrals[axis].push_back(integral);
    }
    std::array<double, 7> charge_edges[2];
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        if (!(sum_ii[i_axis] > 0.)) throw std::runtime_error("Cannot calibrate waveform integral");
        integral_gain[i_axis] = sum_iq[i_axis] / sum_ii[i_axis];
        auto& vec_values = training_integrals[i_axis];
        for (double& value : vec_values) value *= integral_gain[i_axis];
        std::sort(vec_values.begin(), vec_values.end());
        // 电荷分组边界只由训练样本六等分位数确定；验证越界事件仍保留在树和回归中。
        for (int i_group = 0; i_group <= 6; ++i_group) charge_edges[i_axis][i_group] = vec_values[(vec_values.size() - 1) * i_group / 6];
    }

    // ===== 3. 训练每个采样点的条件残差均值 =====
    // 每个训练事件等权：r_j/n_strips = a_j+b_j*Qint；Qint在扣除前计算，修正时不迭代。
    // 系数矩阵为Nsample×4，列为a、b、a的标准误、b的标准误。
    TMatrixD mat_coefficients[2];
    struct EventSignal {
        double integral_charge = 0.;
        bool is_calibration = false;
    };
    std::map<int, std::array<EventSignal, 2>> signals_by_event;
    std::map<int, std::array<double, 5>> truth_by_event;
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        mat_coefficients[i_axis].ResizeTo(mat_a[i_axis]->GetNrows(), 4);
        std::vector<double> vec_charges;
        std::vector<std::vector<double>> training_residuals(mat_a[i_axis]->GetNrows());
        for (Long64_t i_entry = 0; i_entry < t_waves->GetEntries(); ++i_entry) {
            if (t_waves->GetEntry(i_entry) <= 0) throw std::runtime_error("Cannot read conditional training event");
            if (axis != i_axis) continue;
            double integral = 0.;
            for (double value : *vec_observed) integral += json_configuration.at("electronics").at("sampleInterval").get<double>() * value;
            signals_by_event[event_id][i_axis] = {integral_gain[i_axis] * integral, is_calibration};
            for (int i_layer = 0; i_layer < 5; ++i_layer) truth_by_event[event_id][i_layer] = truth_ne[i_layer];
            if (!is_calibration) continue;
            vec_charges.push_back(integral_gain[i_axis] * integral);
            for (size_t i_sample = 0; i_sample < vec_observed->size(); ++i_sample) {
                double prediction = 0.;
                for (int i_layer = 0; i_layer < 5; ++i_layer) prediction += (*mat_a[i_axis])(i_sample, i_layer) * truth_ne[i_layer];
                training_residuals[i_sample].push_back((vec_observed->at(i_sample) - prediction) / n_strips);
            }
        }
        const auto charge_range = std::minmax_element(vec_charges.begin(), vec_charges.end());
        for (int i_sample = 0; i_sample < mat_a[i_axis]->GetNrows(); ++i_sample) {
            TGraph g_training(vec_charges.size(), vec_charges.data(), training_residuals[i_sample].data());
            TF1 f_line(Form("training_%c_%d", 'X' + i_axis, i_sample), "pol1", *charge_range.first, *charge_range.second);
            TFitResultPtr fit_result = g_training.Fit(&f_line, "QSN");
            if (int(fit_result) != 0) throw std::runtime_error("Conditional mean training fit failed");
            mat_coefficients[i_axis](i_sample, 0) = f_line.GetParameter(0); mat_coefficients[i_axis](i_sample, 1) = f_line.GetParameter(1);
            mat_coefficients[i_axis](i_sample, 2) = f_line.GetParError(0); mat_coefficients[i_axis](i_sample, 3) = f_line.GetParError(1);
        }
    }

    // ===== 4. 保存验证残差，按积分电荷分组观察平均残差波形 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_output(output_file, "RECREATE");
    if (file_output.IsZombie()) throw std::runtime_error("Cannot create residual integral output");
    TTree t_events("events", "Independent validation, raw observation before mean subtraction");
    double integral = 0., integral_charge = 0., total_truth = 0., residual_integral = 0., residual_per_strip_integral = 0.;
    std::vector<double> vec_residual, vec_residual_per_strip, vec_fixed_residual_per_strip, vec_conditional_residual_per_strip;
    t_events.Branch("event", &event_id); t_events.Branch("direction", &axis); t_events.Branch("n_strips", &n_strips);
    t_events.Branch("integral_amplitude_ns", &integral); t_events.Branch("integral_charge_ne", &integral_charge);
    t_events.Branch("truth_total_ne", &total_truth); t_events.Branch("residual_integral_amplitude_ns", &residual_integral);
    t_events.Branch("residual_per_strip_integral_amplitude_ns", &residual_per_strip_integral);
    t_events.Branch("residual_waveform", &vec_residual); t_events.Branch("residual_per_strip_waveform", &vec_residual_per_strip);
    t_events.Branch("fixed_residual_per_strip_waveform", &vec_fixed_residual_per_strip);
    t_events.Branch("conditional_residual_per_strip_waveform", &vec_conditional_residual_per_strip);
    const int n_validation = file_input.Get<TParameter<int>>("analyzed_events")->GetVal() - file_input.Get<TParameter<int>>("training_events")->GetVal();
    TMatrixD mat_wave_residual_samples[2][3]; // 验证事件×采样点，三种修正后的事件平均每条残差。
    int wave_counts[2]{};
    for (int i_axis = 0; i_axis < 2; ++i_axis)
        for (int i_corr = 0; i_corr < 3; ++i_corr) mat_wave_residual_samples[i_axis][i_corr].ResizeTo(n_validation, mat_a[i_axis]->GetNrows());
    std::vector<double> vec_x[2][3], vec_y[2][3];
    TProfile2D p_conditional[2];
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        std::vector<double> vec_time_edges(mat_a[i_axis]->GetNrows() + 1);
        for (size_t i_sample = 0; i_sample < vec_time_edges.size(); ++i_sample)
            vec_time_edges[i_sample] = (double(i_sample) - .5) * json_configuration.at("electronics").at("sampleInterval").get<double>();
        p_conditional[i_axis].SetNameTitle(Form("conditional_%c", 'X' + i_axis),
            Form("%c mean residual per strip;Raw integral charge [electrons];Sample time [ns];Mean residual amplitude / strip", 'X' + i_axis));
        p_conditional[i_axis].SetBins(6, charge_edges[i_axis].data(), mat_a[i_axis]->GetNrows(), vec_time_edges.data());
        p_conditional[i_axis].SetDirectory(nullptr); p_conditional[i_axis].SetStats(false);
    }
    int outside_count[2]{};
    for (Long64_t i_entry = 0; i_entry < t_waves->GetEntries(); ++i_entry) {
        if (t_waves->GetEntry(i_entry) <= 0) throw std::runtime_error("Cannot read validation waveform");
        if (is_calibration) continue;
        integral = total_truth = residual_integral = 0.;
        vec_residual.resize(vec_observed->size()); vec_residual_per_strip.resize(vec_observed->size());
        vec_fixed_residual_per_strip.resize(vec_observed->size()); vec_conditional_residual_per_strip.resize(vec_observed->size());
        for (double value : truth_ne) total_truth += value;
        for (size_t i_sample = 0; i_sample < vec_observed->size(); ++i_sample) {
            double prediction = 0.;
            for (int i_layer = 0; i_layer < 5; ++i_layer) prediction += (*mat_a[axis])(i_sample, i_layer) * truth_ne[i_layer];
            vec_residual[i_sample] = vec_observed->at(i_sample) - prediction;
            vec_residual_per_strip[i_sample] = vec_residual[i_sample] / n_strips;
            integral += json_configuration.at("electronics").at("sampleInterval").get<double>() * vec_observed->at(i_sample);
            residual_integral += json_configuration.at("electronics").at("sampleInterval").get<double>() * vec_residual[i_sample];
        }
        integral_charge = integral_gain[axis] * integral;
        residual_per_strip_integral = residual_integral / n_strips;
        outside_count[axis] += integral_charge < charge_edges[axis][0] || integral_charge >= charge_edges[axis][6];
        for (size_t i_sample = 0; i_sample < vec_observed->size(); ++i_sample)
            p_conditional[axis].Fill(integral_charge, i_sample * json_configuration.at("electronics").at("sampleInterval").get<double>(), vec_residual_per_strip[i_sample]);
        for (int target_id = 0; target_id < 3; ++target_id) {
            vec_x[axis][target_id].push_back(target_id == 2 ? total_truth : integral_charge);
            vec_y[axis][target_id].push_back(target_id == 0 ? residual_integral : residual_per_strip_integral);
        }
        // 直接考察波形残差，单位为缩放后幅度/条；无需先重建电荷。
        for (size_t i_sample = 0; i_sample < vec_observed->size(); ++i_sample) {
            vec_fixed_residual_per_strip[i_sample] = vec_residual_per_strip[i_sample] - (*fixed_mean[axis])(i_sample);
            vec_conditional_residual_per_strip[i_sample] = vec_residual_per_strip[i_sample] - mat_coefficients[axis](i_sample, 0) - mat_coefficients[axis](i_sample, 1) * integral_charge;
            mat_wave_residual_samples[axis][0](wave_counts[axis], i_sample) = vec_residual_per_strip[i_sample];
            mat_wave_residual_samples[axis][1](wave_counts[axis], i_sample) = vec_fixed_residual_per_strip[i_sample];
            mat_wave_residual_samples[axis][2](wave_counts[axis], i_sample) = vec_conditional_residual_per_strip[i_sample];
        }
        ++wave_counts[axis];
        t_events.Fill();
    }
    t_waves->ResetBranchAddresses(); delete vec_observed;

    // ===== 5. 三种修正的平均波形残差、标准差和RMSE =====
    // 横轴为采样时间；先对每个事件的r除以条数，再对独立验证事件等权统计。
    TTree t_wave_summary("waveform_residual_summary", "Validation mean per strip: r/n, r/n-mu, r/n-a-b*Qint");
    int i_correction = 0, i_sample = 0, wave_events = 0;
    double sample_time = 0., wave_bias = 0., wave_sd = 0., wave_rmse = 0.;
    t_wave_summary.Branch("direction", &axis); t_wave_summary.Branch("correction", &i_correction);
    t_wave_summary.Branch("sample", &i_sample); t_wave_summary.Branch("time_ns", &sample_time); t_wave_summary.Branch("events", &wave_events);
    t_wave_summary.Branch("mean_amplitude_per_strip", &wave_bias); t_wave_summary.Branch("std_amplitude_per_strip", &wave_sd);
    t_wave_summary.Branch("rmse_amplitude_per_strip", &wave_rmse);
    TCanvas c_residual("waveform_residual_comparison", "Waveform residual before/after correction", 1650, 900);
    c_residual.Divide(3, 2);
    const int wave_colors[]{kGray + 2, kBlue + 1, kRed + 1};
    const char* wave_labels[]{"Raw", "Fixed mean", "Charge-dependent mean"};
    const char* wave_metrics[]{"Mean waveform residual", "Waveform residual standard deviation", "Waveform residual RMSE"};
    for (axis = 0; axis < 2; ++axis) {
        std::vector<double> vec_times(mat_a[axis]->GetNrows());
        std::vector<double> vec_curves[3][3];
        for (i_correction = 0; i_correction < 3; ++i_correction) {
            wave_events = wave_counts[axis];
            const auto vec_means = SimAnalysis::Mean(mat_wave_residual_samples[axis][i_correction]);
            const auto mat_covariance = SimAnalysis::Covariance(mat_wave_residual_samples[axis][i_correction]);
            for (i_sample = 0; i_sample < mat_a[axis]->GetNrows(); ++i_sample) {
                sample_time = i_sample * json_configuration.at("electronics").at("sampleInterval").get<double>(); vec_times[i_sample] = sample_time;
                wave_bias = vec_means(i_sample); wave_sd = std::sqrt(std::max(0., mat_covariance(i_sample, i_sample)));
                wave_rmse = std::sqrt(wave_bias * wave_bias + double(wave_events - 1) / wave_events * wave_sd * wave_sd);
                vec_curves[i_correction][0].push_back(wave_bias); vec_curves[i_correction][1].push_back(wave_sd);
                vec_curves[i_correction][2].push_back(wave_rmse); t_wave_summary.Fill();
            }
        }
        for (int i_metric = 0; i_metric < 3; ++i_metric) {
            c_residual.cd(axis * 3 + i_metric + 1);
            double value_low = 0., value_high = 0.;
            for (int i_corr = 0; i_corr < 3; ++i_corr)
                for (double value : vec_curves[i_corr][i_metric]) { value_low = std::min(value_low, value); value_high = std::max(value_high, value); }
            const double margin = .12 * (value_high - value_low);
            TH1D h_frame(Form("waveform_frame_%d_%d", axis, i_metric),
                       Form("%c %s;Sample time [ns];Amplitude / strip", 'X' + axis, wave_metrics[i_metric]),
                       vec_times.size(), -.5 * json_configuration.at("electronics").at("sampleInterval").get<double>(),
                       vec_times.back() + .5 * json_configuration.at("electronics").at("sampleInterval").get<double>());
            h_frame.SetDirectory(nullptr); h_frame.SetStats(false); h_frame.SetMinimum(value_low - margin); h_frame.SetMaximum(value_high + margin);
            h_frame.DrawCopy("AXIS");
            TLatex tex_note; tex_note.SetNDC(); tex_note.SetTextAlign(22); tex_note.SetTextSize(.036);
            tex_note.DrawLatex(.5, .95, Form("%c %s", 'X' + axis, wave_metrics[i_metric]));
            TLegend legend_curves(.46, .71, .88, .88); legend_curves.SetBorderSize(0);
            for (int i_corr = 0; i_corr < 3; ++i_corr) {
                TGraph g_waveform(vec_times.size(), vec_times.data(), vec_curves[i_corr][i_metric].data());
                g_waveform.SetName(Form("waveform_residual_%d_%d_%d", axis, i_metric, i_corr));
                g_waveform.SetLineColor(wave_colors[i_corr]); g_waveform.SetLineWidth(2);
                auto* shown_object = g_waveform.DrawClone("L SAME"); legend_curves.AddEntry(shown_object, wave_labels[i_corr], "l");
            }
            legend_curves.DrawClone();
        }
    }
    file_output.cd(); t_wave_summary.Write(); c_residual.Write();

    // ===== 6. 验证样本的相关性和线性趋势，集中保存画布 =====
    // Qint与残差共享波形噪声，相关性不能直接解释为因果；额外用QMC横轴作对照。
    TTree t_summary("summary", "Validation descriptive linear fits, target 0 total/Qint, 1 per-strip/Qint, 2 per-strip/QMC");
    int target_id = 0, n_events = 0, fit_status = -1;
    double pearson = 0., intercept = 0., intercept_error = 0., slope = 0., slope_error = 0.;
    t_summary.Branch("direction", &axis); t_summary.Branch("target", &target_id); t_summary.Branch("events", &n_events);
    t_summary.Branch("pearson", &pearson); t_summary.Branch("intercept", &intercept);
    t_summary.Branch("intercept_error", &intercept_error);
    t_summary.Branch("slope", &slope); t_summary.Branch("slope_error", &slope_error); t_summary.Branch("fit_status", &fit_status);
    TCanvas c_trends("residual_integral_trends", "Residual integral versus signal charge", 1650, 900);
    c_trends.Divide(3, 2);
    for (axis = 0; axis < 2; ++axis)
        for (target_id = 0; target_id < 3; ++target_id) {
            c_trends.cd(axis * 3 + target_id + 1);
            n_events = vec_x[axis][target_id].size();
            TGraph g_trend(n_events, vec_x[axis][target_id].data(), vec_y[axis][target_id].data());
            g_trend.SetName(Form("trend_%c_%d", 'X' + axis, target_id));
            g_trend.SetTitle(Form("%c %s;%s [electrons];%s [amplitude ns]", 'X' + axis,
                target_id == 0 ? "event residual" : "per-strip residual",
                target_id == 2 ? "MC total charge" : "Raw integral charge",
                target_id == 0 ? "Residual integral" : "Residual integral / strip"));
            g_trend.SetMarkerStyle(7); g_trend.SetMarkerColor(kBlue + 1);
            const auto charge_range = std::minmax_element(vec_x[axis][target_id].begin(), vec_x[axis][target_id].end());
            TF1 f_line(Form("line_%c_%d", 'X' + axis, target_id), "pol1", *charge_range.first, *charge_range.second);
            TFitResultPtr fit_result = g_trend.Fit(&f_line, "QS");
            fit_status = int(fit_result); pearson = g_trend.GetCorrelationFactor();
            intercept = f_line.GetParameter(0); slope = f_line.GetParameter(1); slope_error = f_line.GetParError(1);
            intercept_error = f_line.GetParError(0);
            // 全部验证事件填入二维计数图；范围略扩展，确保极值不落在overflow。
            const auto residual_range = std::minmax_element(vec_y[axis][target_id].begin(), vec_y[axis][target_id].end());
            const double charge_margin = .03 * (*charge_range.second - *charge_range.first);
            const double residual_margin = .03 * (*residual_range.second - *residual_range.first);
            TH2D h2_density(Form("density_%c_%d", 'X' + axis, target_id), g_trend.GetTitle(),
                         80, *charge_range.first - charge_margin, *charge_range.second + charge_margin,
                         80, *residual_range.first - residual_margin, *residual_range.second + residual_margin);
            h2_density.SetDirectory(nullptr); h2_density.SetStats(false); h2_density.GetZaxis()->SetTitle("Events");
            for (int i_event = 0; i_event < n_events; ++i_event) h2_density.Fill(vec_x[axis][target_id][i_event], vec_y[axis][target_id][i_event]);
            gPad->SetRightMargin(.18); h2_density.DrawCopy("COLZ");
            if (fit_status == 0) {
                f_line.SetLineColor(kRed + 1); f_line.SetLineWidth(2); f_line.DrawClone("SAME");
                TPaveText pave_label(.13, .69, .64, .88, "NDC");
                pave_label.SetFillColor(kWhite); pave_label.SetBorderSize(0);
                pave_label.SetTextAlign(12); pave_label.SetTextSize(.032);
                pave_label.AddText("y = a + b x");
                pave_label.AddText(Form("a = %.4g #pm %.3g", intercept, intercept_error));
                pave_label.AddText(Form("b = %.4g #pm %.3g", slope, slope_error));
                pave_label.DrawClone();
            }
            t_summary.Fill();
            std::cout << "Direction " << axis << " target " << target_id << " N=" << n_events
                      << " Pearson=" << pearson << " slope=" << slope << " +/- " << slope_error << std::endl;
        }
    TCanvas c_waveforms("conditional_residual_waveforms", "Charge-conditioned residual mean", 1400, 600);
    c_waveforms.Divide(2, 1);
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        c_waveforms.cd(i_axis + 1); gPad->SetRightMargin(.18); p_conditional[i_axis].DrawCopy("COLZ");
        TParameter<double>(Form("integral_gain_%c", 'X' + i_axis), integral_gain[i_axis]).Write();
        TParameter<int>(Form("charge_range_outside_%c", 'X' + i_axis), outside_count[i_axis]).Write();
        fixed_mean[i_axis]->Write(Form("training_residual_mean_per_strip_%c", 'X' + i_axis));
    }
    // ===== 7. 相同逐条噪声下，独立验证三种修正的电荷重建 =====
    // 从原始输入按原顺序重放随机数，训练事件也消耗噪声，使验证波形与原分析一致。
    // 0不修正，1每条扣已有固定均值，2每条扣a_j+b_j*Qint_event。
    // 固定均值按训练总条数加权；条件均值回归按事件等权，两者权重定义不同。
    TMatrixD* mat_shaping = file_input.Get<TMatrixD>("H");
    TMatrixD* mat_recon[2]{file_input.Get<TMatrixD>("M_X"), file_input.Get<TMatrixD>("M_Y")};
    if (!mat_shaping || !mat_recon[0] || !mat_recon[1]) throw std::runtime_error("Missing shaping or reconstruction matrix");
    TFile file_raw_input(json_configuration.at("inputFile").get<std::string>().c_str(), "READ");
    auto* t_raw = file_raw_input.Get<TTree>("tree");
    if (file_raw_input.IsZombie() || !t_raw) throw std::runtime_error("Cannot read raw strip events");
    std::vector<int>* vec_types = nullptr;
    std::vector<std::vector<double>>* vec_raw_waves = nullptr;
    t_raw->SetBranchStatus("*", 0);
    for (const char* name : {"event", "types", "waveforms"}) t_raw->SetBranchStatus(name, 1);
    t_raw->SetBranchAddress("event", &event_id); t_raw->SetBranchAddress("types", &vec_types);
    t_raw->SetBranchAddress("waveforms", &vec_raw_waves);
    std::array<std::mt19937_64, 2> random_engines{{std::mt19937_64(json_configuration.at("noiseSeed").at(0).get<unsigned long long>()),
                                         std::mt19937_64(json_configuration.at("noiseSeed").at(1).get<unsigned long long>())}};
    std::normal_distribution<double> adc_noise[2];
    file_output.cd();
    TTree t_reconstructed("corrected_charges", "Validation only; paired success across correction modes");
    int correction = 0, method_id = 0;
    bool is_success = false;
    double charge_ne[6]{}, residual_ne[6]{};
    t_reconstructed.Branch("event", &event_id); t_reconstructed.Branch("direction", &axis);
    t_reconstructed.Branch("correction", &correction); t_reconstructed.Branch("method", &method_id);
    t_reconstructed.Branch("success", &is_success); t_reconstructed.Branch("charge_ne", charge_ne, "charge_ne[6]/D");
    t_reconstructed.Branch("residual_ne", residual_ne, "residual_ne[6]/D");
    std::vector<std::array<double, 6>> vec_charge_residuals[2][3][3];
    std::vector<std::array<double, 6>> vec_truth_samples[2][3];
    int failed_counts[2][3]{};
    const int n_entries = file_input.Get<TParameter<int>>("analyzed_events")->GetVal();
    for (int i_entry = 0; i_entry < n_entries; ++i_entry) {
        if (t_raw->GetEntry(i_entry) <= 0) throw std::runtime_error("Cannot replay strip event");
        const auto& signal_entry = signals_by_event.at(event_id);
        TVectorD vec_sums[2][3][3];
        bool is_solved[2][3]{{true, true, true}, {true, true, true}};
        for (int i_axis = 0; i_axis < 2; ++i_axis)
            for (int i_corr = 0; i_corr < 3; ++i_corr)
                for (int i_method = 0; i_method < 3; ++i_method) { vec_sums[i_axis][i_corr][i_method].ResizeTo(5); vec_sums[i_axis][i_corr][i_method].Zero(); }
        for (size_t i_strip = 0; i_strip < vec_types->size(); ++i_strip) {
            axis = vec_types->at(i_strip);
            TVectorD vec_raw(SimWaveform::nRawPoints);
            for (int i_sample = 0; i_sample < vec_raw.GetNrows(); ++i_sample)
                vec_raw(i_sample) = vec_raw_waves->at(i_strip)[i_sample] * json_configuration.at("waveformScale").get<double>() * (axis ? -1. : 1.);
            TVectorD vec_noisy = (*mat_shaping) * vec_raw;
            for (int i_sample = 0; i_sample < vec_noisy.GetNrows(); ++i_sample)
                vec_noisy(i_sample) += json_configuration.at("adcSigma").get<double>() * adc_noise[axis](random_engines[axis]);
            if (signal_entry[axis].is_calibration) continue;
            for (correction = 0; correction < 3; ++correction) {
                TVectorD vec_observed = vec_noisy;
                if (correction == 1) vec_observed -= *fixed_mean[axis];
                if (correction == 2)
                    for (int i_sample = 0; i_sample < vec_observed.GetNrows(); ++i_sample)
                        vec_observed(i_sample) -= mat_coefficients[axis](i_sample, 0) + mat_coefficients[axis](i_sample, 1) * signal_entry[axis].integral_charge;
                TVectorD vec_signed_charge = (*mat_recon[axis]) * vec_observed;
                if (SimAnalysis::Finite(vec_signed_charge)) {
                    vec_sums[axis][correction][0] += vec_signed_charge;
                    for (int i_layer = 0; i_layer < 5; ++i_layer) vec_signed_charge(i_layer) = std::max(0., vec_signed_charge(i_layer));
                    vec_sums[axis][correction][1] += vec_signed_charge;
                } else { is_solved[axis][0] = false; is_solved[axis][1] = false; }
                try {
                    const auto nnls_result = SimAnalysis::SolveNNLSLawHanson(vec_observed, *mat_a[axis]);
                    if (SimAnalysis::Finite(nnls_result.first)) vec_sums[axis][correction][2] += nnls_result.first;
                    else is_solved[axis][2] = false;
                } catch (const std::runtime_error&) { is_solved[axis][2] = false; }
            }
        }
        for (axis = 0; axis < 2; ++axis) {
            if (signal_entry[axis].is_calibration) continue;
            for (method_id = 0; method_id < 3; ++method_id) {
                is_success = is_solved[axis][method_id];
                if (!is_success) ++failed_counts[axis][method_id];
                if (is_success) {
                    std::array<double, 6> vec_values{};
                    for (int i_layer = 0; i_layer < 5; ++i_layer) { vec_values[i_layer] = truth_by_event.at(event_id)[i_layer]; vec_values[5] += vec_values[i_layer]; }
                    vec_truth_samples[axis][method_id].push_back(vec_values);
                }
                for (correction = 0; correction < 3; ++correction) {
                    charge_ne[5] = residual_ne[5] = 0.;
                    for (int i_layer = 0; i_layer < 5; ++i_layer) {
                        charge_ne[i_layer] = is_success ? vec_sums[axis][correction][method_id](i_layer) : std::numeric_limits<double>::quiet_NaN();
                        residual_ne[i_layer] = charge_ne[i_layer] - truth_by_event.at(event_id)[i_layer];
                        charge_ne[5] += charge_ne[i_layer]; residual_ne[5] += residual_ne[i_layer];
                    }
                    t_reconstructed.Fill();
                    if (is_success) {
                        std::array<double, 6> vec_values;
                        std::copy(residual_ne, residual_ne + 6, vec_values.begin());
                        vec_charge_residuals[axis][correction][method_id].push_back(vec_values);
                    }
                }
            }
        }
    }
    t_raw->ResetBranchAddresses(); delete vec_types; delete vec_raw_waves;

    // ===== 8. 逐层及总电荷统计，Gaussian核心宽度与全样本标准差分别记录 =====
    TTree t_correction_summary("correction_summary", "layer 0..4, layer 5 total; correction 0 raw/1 fixed/2 conditional; methods signed/clipped/NNLS");
    int layer_id = 0, failed_events = 0, gaussian_status = -1;
    double bias = 0., sd = 0., rmse = 0., gaussian_sigma = 0., gaussian_sigma_error = 0., response_slope = 0.;
    t_correction_summary.Branch("direction", &axis); t_correction_summary.Branch("correction", &correction);
    t_correction_summary.Branch("method", &method_id); t_correction_summary.Branch("layer", &layer_id);
    t_correction_summary.Branch("events", &n_events); t_correction_summary.Branch("failed_events", &failed_events);
    t_correction_summary.Branch("bias_ne", &bias); t_correction_summary.Branch("std_ne", &sd); t_correction_summary.Branch("rmse_ne", &rmse);
    t_correction_summary.Branch("gaussian_sigma_ne", &gaussian_sigma); t_correction_summary.Branch("gaussian_sigma_error_ne", &gaussian_sigma_error);
    t_correction_summary.Branch("gaussian_status", &gaussian_status);
    t_correction_summary.Branch("reco_vs_truth_slope", &response_slope);
    TCanvas c_comparison("charge_correction_comparison", "Total charge residual, raw/fixed/conditional", 1650, 900);
    c_comparison.Divide(3, 2);
    const char* method_labels[]{"GLS signed", "GLS clipped", "NNLS"};
    const char* correction_labels[]{"Raw", "Fixed mean", "Charge-dependent mean"};
    const int correction_colors[]{kGray + 2, kBlue + 1, kRed + 1};
    for (axis = 0; axis < 2; ++axis)
        for (method_id = 0; method_id < 3; ++method_id) {
            c_comparison.cd(axis * 3 + method_id + 1);
            double value_low = std::numeric_limits<double>::infinity(), value_high = -value_low;
            for (int i_corr = 0; i_corr < 3; ++i_corr)
                for (const auto& vec_values : vec_charge_residuals[axis][i_corr][method_id]) { value_low = std::min(value_low, vec_values[5]); value_high = std::max(value_high, vec_values[5]); }
            const double margin = .03 * (value_high - value_low);
            TLegend legend_curves(.48, .68, .88, .88); legend_curves.SetBorderSize(0);
            double peak_maximum = 0.;
            for (int i_corr = 0; i_corr < 3; ++i_corr) {
                TH1D h_temporary("temporary_counts", "", 100, value_low - margin, value_high + margin); h_temporary.SetDirectory(nullptr);
                for (const auto& vec_values : vec_charge_residuals[axis][i_corr][method_id]) h_temporary.Fill(vec_values[5]);
                peak_maximum = std::max(peak_maximum, h_temporary.GetMaximum());
            }
            for (correction = 0; correction < 3; ++correction) {
                const auto& vec_values = vec_charge_residuals[axis][correction][method_id];
                n_events = vec_values.size(); failed_events = failed_counts[axis][method_id];
                if (n_events < 2) throw std::runtime_error("Fewer than two paired validation events");
                for (layer_id = 0; layer_id < 6; ++layer_id) {
                    std::vector<double> vec_residuals;
                    double sum_value = 0., sum_squares = 0.;
                    for (const auto& vec_row : vec_values) { vec_residuals.push_back(vec_row[layer_id]); sum_value += vec_row[layer_id]; sum_squares += vec_row[layer_id] * vec_row[layer_id]; }
                    bias = sum_value / n_events; rmse = std::sqrt(sum_squares / n_events);
                    double centered_sum = 0.;
                    for (double value : vec_residuals) centered_sum += (value - bias) * (value - bias);
                    sd = std::sqrt(centered_sum / (n_events - 1));
                    // 检查电荷响应斜率，避免把压缩真实电荷变化误认为分辨率提升。
                    double truth_mean = 0., covariance_sum = 0., truth_variance = 0.;
                    for (const auto& vec_row : vec_truth_samples[axis][method_id]) truth_mean += vec_row[layer_id] / n_events;
                    for (int i_event = 0; i_event < n_events; ++i_event) {
                        const double delta = vec_truth_samples[axis][method_id][i_event][layer_id] - truth_mean;
                        covariance_sum += delta * (vec_values[i_event][layer_id] - bias); truth_variance += delta * delta;
                    }
                    response_slope = truth_variance > 0. ? 1. + covariance_sum / truth_variance : std::numeric_limits<double>::quiet_NaN();
                    gaussian_status = -1; gaussian_sigma = gaussian_sigma_error = std::numeric_limits<double>::quiet_NaN();
                    // 与charge_draw一致：中位数±2*(q84-q16)/2内拟合Gaussian核心。
                    double probabilities[]{.16, .5, .84}, quantiles[3]{};
                    TMath::Quantiles(n_events, 3, vec_residuals.data(), quantiles, probabilities, false);
                    const double median = quantiles[1], scale = .5 * (quantiles[2] - quantiles[0]);
                    if (n_events >= 30 && scale > 0.) {
                        TH1D h_core("core", "", 180, median - 5. * scale, median + 5. * scale); h_core.SetDirectory(nullptr);
                        for (const auto& vec_row : vec_values) h_core.Fill(vec_row[layer_id]);
                        TF1 f_gaussian("gaussian", "gaus", median - 2. * scale, median + 2. * scale);
                        f_gaussian.SetParameters(h_core.GetMaximum(), median, scale);
                        f_gaussian.SetParLimits(0, 0., 10. * n_events); f_gaussian.SetParLimits(2, .05 * scale, 10. * scale);
                        TFitResultPtr fit_result = h_core.Fit(&f_gaussian, "Q0RSIN"); gaussian_status = int(fit_result);
                        if (gaussian_status == 0 && (fit_result->CovMatrixStatus() != 3 || f_gaussian.GetNDF() <= 0 ||
                            !std::isfinite(f_gaussian.GetParError(2)) || f_gaussian.GetParError(2) <= 0. ||
                            f_gaussian.GetParameter(2) <= .0501 * scale || f_gaussian.GetParameter(2) >= 9.999 * scale)) gaussian_status = -2;
                        if (gaussian_status == 0) { gaussian_sigma = f_gaussian.GetParameter(2); gaussian_sigma_error = f_gaussian.GetParError(2); }
                    }
                    t_correction_summary.Fill();
                }
                TH1D h_distribution(Form("total_%d_%d_%d", axis, method_id, correction),
                    Form("%c %s;Total charge residual [electrons];Events", 'X' + axis, method_labels[method_id]),
                    100, value_low - margin, value_high + margin);
                h_distribution.SetDirectory(nullptr); h_distribution.SetStats(false); h_distribution.SetLineColor(correction_colors[correction]);
                h_distribution.SetLineWidth(2); h_distribution.SetMaximum(1.2 * peak_maximum);
                for (const auto& vec_row : vec_values) h_distribution.Fill(vec_row[5]);
                auto* shown_object = h_distribution.DrawCopy(correction == 0 ? "HIST" : "HIST SAME"); legend_curves.AddEntry(shown_object, correction_labels[correction], "l");
            }
            legend_curves.DrawClone();
        }
    file_output.cd(); t_reconstructed.Write(); t_correction_summary.Write(); c_comparison.Write();
    for (int i_axis = 0; i_axis < 2; ++i_axis) mat_coefficients[i_axis].Write(Form("conditional_mean_coefficients_%c", 'X' + i_axis));
    TNamed("correction_definition", "Train only: per-sample OLS r/n_strips=a+b*Qint, equal event weights; Qint from raw summed noisy waveform with training gain, no iteration/clipping/extrapolation cutoff. Replay original per-strip ADC RNG, use same A/M and unweighted NNLS; compare raw/fixed/conditional using paired success events, validation only; layer 5 total. Existing fixed mean is strip-count weighted; OLS is event weighted.").Write();
    file_output.cd(); t_events.Write(); t_summary.Write(); c_trends.Write(); c_waveforms.Write();
    TNamed("source_file", analysis_file).Write(); TNamed("configuration", named_configuration->GetTitle()).Write();
    TNamed("definition", "r=y-A*QMC before subtraction; y is summed noisy strip waveform; per-strip residual=r/n_strips; raw I=dt*sum(y); Qint=c*I, c trained through origin; validation-only graphs and fits; six charge bins from training quantiles; profile under/overflow retained; fits use all validation events; no causal inference from shared-noise correlation").Write();
    file_output.Close();
    std::cout << "Saved residual integral study: " << output_file << std::endl;
}
