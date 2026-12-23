#include "../../../../analysis/sim/public/RootPlotUtils.h"
#include "../../../../analysis/sim/public/SimulationResponse.h"
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TF1.h>
#include <TFitResultPtr.h>
#include <TPaveText.h>
#include <TProfile2D.h>
#include <TSystem.h>
#include <nlohmann/json.hpp>
#include <random>
#include <array>
#include <iostream>
#include <map>

namespace {
struct StripResidualStatistics {
    int n_events = 0;
    std::vector<double> vec_sum, vec_square, vec_observed, vec_predicted;
    explicit StripResidualStatistics(int n_samples) : vec_sum(n_samples), vec_square(n_samples), vec_observed(n_samples), vec_predicted(n_samples) {}
};
struct StripIntegralResidual {
    int event_id = 0;
    double charge_ne = 0., mean_residual = 0.;
    std::vector<double> waveform;
};
}

// 输入要求：已有逐条分析ROOT及其原始tree/tree3，事件按条目对应且事件号唯一。
// tree3.ze0单位mm，avalanche_ne按初始源条号和初始z分层归组，所有非零源条都有存储波形。
// Qsource按初始源条归组，不是读出条收集电子数；零标签条仍可能包含横向漂移和邻条响应。
// 仅中心条模板，不包含完整的源条到读出条响应模型。
// 每条使用原始加噪波形，尚不扣均值；前半训练/后半验证，统计图只用验证条。
void garfield_individual_strip_residual_AIinit(const char* analysis_file,
                                              const char* output_file = "result/sim/microtpc/charge/track/strip/study/residual_integral/normal/tau50ns/dt25ns/individual_strip_residual.root",
                                              int n_events = 0) {
    // ===== 1. 读取同一中心条响应、原始波形及源条雪崩真值 =====
    TFile file_source(analysis_file, "READ");
    auto* named_configuration = file_source.Get<TNamed>("configuration");
    auto* t_summed_waves = file_source.Get<TTree>("waveforms");
    if (file_source.IsZombie() || !named_configuration || !t_summed_waves || !file_source.Get<TTree>("strip_charges"))
        throw std::runtime_error("Cannot read source strip analysis");
    const auto json_configuration = nlohmann::json::parse(named_configuration->GetTitle());
    auto* mat_shaping = file_source.Get<TMatrixD>("H"); // Nsample×140，整形采样矩阵。
    TMatrixD* mat_unit_response[2]{file_source.Get<TMatrixD>("A_X"), file_source.Get<TMatrixD>("A_Y")}; // Nsample×5，中心条单位电子响应。
    if (!mat_shaping || !mat_unit_response[0] || !mat_unit_response[1]) throw std::runtime_error("Missing source response");
    TFile file_input(json_configuration.at("inputFile").get<std::string>().c_str(), "READ");
    auto* t_waves = file_input.Get<TTree>("tree"); auto* t_truth = file_input.Get<TTree>("tree3");
    auto* t_metadata = file_input.Get<TTree>("simulation_metadata");
    if (file_input.IsZombie() || !t_waves || !t_truth || !t_metadata) throw std::runtime_error("Missing raw waveform or source truth");
    std::vector<double>* vec_lower = nullptr; std::vector<double>* vec_upper = nullptr;
    int n_strips = 0;
    t_metadata->SetBranchAddress("tierLower", &vec_lower); t_metadata->SetBranchAddress("tierUpper", &vec_upper);
    t_metadata->SetBranchAddress("nStrips", &n_strips);
    if (t_metadata->GetEntry(0) <= 0) throw std::runtime_error("Cannot read geometry");
    const int n_entries = n_events > 0 ? std::min(n_events, file_source.Get<TParameter<int>>("analyzed_events")->GetVal())
                                    : file_source.Get<TParameter<int>>("analyzed_events")->GetVal();
    const int n_training = n_entries / 2, n_samples = mat_shaping->GetNrows();
    int event_id = 0, truth_event = 0, source_event = 0;
    std::vector<int>* vec_types = nullptr; std::vector<int>* vec_strip_ids = nullptr;
    std::vector<std::vector<double>>* vec_raw_waves = nullptr;
    std::vector<Long64_t>* vec_event_truth = nullptr;
    std::vector<double>* vec_z = nullptr; std::vector<int>* vec_avalanche = nullptr; std::vector<int>* vec_source_strip[2]{};
    t_waves->SetBranchStatus("*", 0);
    for (const char* branch_name : {"event", "types", "stripIDs", "waveforms", "tier_avalanche_ne"}) t_waves->SetBranchStatus(branch_name, 1);
    t_waves->SetBranchAddress("event", &event_id); t_waves->SetBranchAddress("types", &vec_types);
    t_waves->SetBranchAddress("stripIDs", &vec_strip_ids); t_waves->SetBranchAddress("waveforms", &vec_raw_waves);
    t_waves->SetBranchAddress("tier_avalanche_ne", &vec_event_truth);
    t_truth->SetBranchStatus("*", 0);
    for (const char* branch_name : {"event", "ze0", "avalanche_ne", "xe0_stripid", "ye0_stripid"}) t_truth->SetBranchStatus(branch_name, 1);
    t_truth->SetBranchAddress("event", &truth_event); t_truth->SetBranchAddress("ze0", &vec_z);
    t_truth->SetBranchAddress("avalanche_ne", &vec_avalanche);
    t_truth->SetBranchAddress("xe0_stripid", &vec_source_strip[0]); t_truth->SetBranchAddress("ye0_stripid", &vec_source_strip[1]);
    std::vector<double>* vec_original_sum = nullptr;
    t_summed_waves->SetBranchAddress("event", &source_event); t_summed_waves->SetBranchAddress("observed", &vec_original_sum);

    // 总波形训练标定c=sum(I*QMC)/sum(I^2)，单条采用相同c，保持单条积分电荷可加性。
    // Qint_strip=c*dt*sum(y_strip)为电子等效电荷，不是单条收集电子数或源条真值标定。
    double source_truth[5]{}, sum_iq[2]{}, sum_ii[2]{}, integral_gain[2]{};
    t_summed_waves->SetBranchAddress("truth_ne", source_truth);
    for (int i = 0; i < 2 * n_training; ++i) {
        if (t_summed_waves->GetEntry(i) <= 0) throw std::runtime_error("Cannot read integral calibration waveform");
        double integral = 0., total_truth = 0.;
        for (double value : *vec_original_sum) integral += json_configuration.at("electronics").at("sampleInterval").get<double>() * value;
        for (double value : source_truth) total_truth += value;
        sum_iq[i % 2] += integral * total_truth; sum_ii[i % 2] += integral * integral;
    }
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        if (!(sum_ii[i_axis] > 0.)) throw std::runtime_error("Cannot calibrate integral charge");
        integral_gain[i_axis] = sum_iq[i_axis] / sum_ii[i_axis];
    }

    // ===== 2. 重放逐条噪声，计算源条电荷对应的单条模型残差 =====
    std::array<std::mt19937_64, 2> random_engines{{std::mt19937_64(json_configuration.at("noiseSeed").at(0).get<unsigned long long>()),
                                         std::mt19937_64(json_configuration.at("noiseSeed").at(1).get<unsigned long long>())}};
    std::normal_distribution<double> adc_noise[2];
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_output(output_file, "RECREATE");
    if (file_output.IsZombie()) throw std::runtime_error("Cannot create individual strip output");
    TTree t_records("strip_residuals", "Validation only; source-charge central-template residual, before correction");
    int axis = 0, strip_id = 0, category = 0;
    double source_charge[5]{}, source_total = 0., integral = 0., integral_charge = 0., residual_mean = 0., residual_integral = 0.;
    std::vector<double> vec_observed(n_samples), vec_predicted(n_samples), vec_residual(n_samples);
    t_records.Branch("event", &event_id); t_records.Branch("direction", &axis); t_records.Branch("strip_id", &strip_id);
    t_records.Branch("category", &category); t_records.Branch("source_charge_ne", source_charge, "source_charge_ne[5]/D");
    t_records.Branch("source_total_ne", &source_total); t_records.Branch("integral_amplitude_ns", &integral);
    t_records.Branch("integral_charge_equiv_ne", &integral_charge); t_records.Branch("residual_mean_amplitude", &residual_mean);
    t_records.Branch("residual_integral_amplitude_ns", &residual_integral);
    t_records.Branch("observed", &vec_observed); t_records.Branch("predicted", &vec_predicted); t_records.Branch("residual", &vec_residual);
    TTree t_training_records("training_strip_residuals", "Training only; same single-strip residual definition as validation");
    t_training_records.Branch("event", &event_id); t_training_records.Branch("direction", &axis);
    t_training_records.Branch("strip_id", &strip_id); t_training_records.Branch("category", &category);
    t_training_records.Branch("integral_charge_equiv_ne", &integral_charge); t_training_records.Branch("residual", &vec_residual);
    std::vector<StripResidualStatistics> vec_stats[2][2];
    std::vector<StripIntegralResidual> vec_correlations[2][3]; // 全部、有初始源电荷、零初始源电荷。
    for (int i_axis = 0; i_axis < 2; ++i_axis)
        for (int i_category = 0; i_category < 2; ++i_category)
            for (int i_strip = 0; i_strip < n_strips; ++i_strip) vec_stats[i_axis][i_category].emplace_back(n_samples);
    double max_sum_difference = 0., max_observed_difference = 0.;
    std::vector<std::array<std::vector<double>, 3>> vec_examples[2];
    std::vector<int> vec_example_ids[2];
    for (int i_entry = 0; i_entry < n_entries; ++i_entry) {
        if (t_waves->GetEntry(i_entry) <= 0 || t_truth->GetEntry(i_entry) <= 0 || event_id != truth_event)
            throw std::runtime_error("Cannot match raw waveform and source truth");
        std::vector<std::array<Long64_t, 5>> source_charges[2]{std::vector<std::array<Long64_t, 5>>(n_strips), std::vector<std::array<Long64_t, 5>>(n_strips)};
        for (size_t i_electron = 0; i_electron < vec_avalanche->size(); ++i_electron) {
            if (vec_avalanche->at(i_electron) == 0) continue;
            for (int i_layer = 0; i_layer < 5; ++i_layer) {
                if (vec_z->at(i_electron) >= vec_lower->at(i_layer) && (vec_z->at(i_electron) < vec_upper->at(i_layer) || (i_layer == 4 && vec_z->at(i_electron) <= vec_upper->at(i_layer)))) {
                    for (int i_axis = 0; i_axis < 2; ++i_axis) source_charges[i_axis][vec_source_strip[i_axis]->at(i_electron)][i_layer] += vec_avalanche->at(i_electron);
                    break;
                }
            }
        }
        for (int i_axis = 0; i_axis < 2; ++i_axis)
            for (int i_layer = 0; i_layer < 5; ++i_layer) {
                Long64_t total_value = 0;
                for (const auto& vec_row : source_charges[i_axis]) total_value += vec_row[i_layer];
                if (total_value != vec_event_truth->at(i_layer)) throw std::runtime_error("Source-strip charges fail event truth sum");
            }
        TVectorD vec_summed_observed[2]{TVectorD(n_samples), TVectorD(n_samples)};
        TVectorD vec_summed_residual[2]{TVectorD(n_samples), TVectorD(n_samples)};
        for (size_t i_strip = 0; i_strip < vec_types->size(); ++i_strip) {
            axis = vec_types->at(i_strip); strip_id = vec_strip_ids->at(i_strip); source_total = 0.;
            TVectorD vec_raw(SimWaveform::nRawPoints), vec_charge(5);
            for (int i_layer = 0; i_layer < 5; ++i_layer) { source_charge[i_layer] = source_charges[axis][strip_id][i_layer]; vec_charge(i_layer) = source_charge[i_layer]; source_total += source_charge[i_layer]; }
            for (int i_sample = 0; i_sample < vec_raw.GetNrows(); ++i_sample)
                vec_raw(i_sample) = vec_raw_waves->at(i_strip)[i_sample] * json_configuration.at("waveformScale").get<double>() * (axis ? -1. : 1.);
            TVectorD vec_noisy = (*mat_shaping) * vec_raw;
            for (int i_sample = 0; i_sample < n_samples; ++i_sample) vec_noisy(i_sample) += json_configuration.at("adcSigma").get<double>() * adc_noise[axis](random_engines[axis]);
            const TVectorD vec_model = (*mat_unit_response[axis]) * vec_charge;
            const TVectorD vec_res = vec_noisy - vec_model;
            vec_summed_observed[axis] += vec_noisy; vec_summed_residual[axis] += vec_res;
            category = source_total > 0. ? 0 : 1; // 0初始源条电荷非零，1初始源条电荷为零；不等同于有无收集电子。
            integral = residual_mean = residual_integral = 0.;

            for (int i_sample = 0; i_sample < n_samples; ++i_sample) {
                vec_observed[i_sample] = vec_noisy(i_sample); vec_predicted[i_sample] = vec_model(i_sample); vec_residual[i_sample] = vec_res(i_sample);
                integral += json_configuration.at("electronics").at("sampleInterval").get<double>() * vec_observed[i_sample];
                residual_mean += vec_residual[i_sample] / n_samples;
                residual_integral += json_configuration.at("electronics").at("sampleInterval").get<double>() * vec_residual[i_sample];

            }
            integral_charge = integral_gain[axis] * integral;
            if (i_entry < n_training) { t_training_records.Fill(); continue; }
            auto& stats_entry = vec_stats[axis][category][strip_id]; ++stats_entry.n_events;
            for (int i_sample = 0; i_sample < n_samples; ++i_sample) {
                stats_entry.vec_sum[i_sample] += vec_residual[i_sample]; stats_entry.vec_square[i_sample] += vec_residual[i_sample] * vec_residual[i_sample];
                stats_entry.vec_observed[i_sample] += vec_observed[i_sample]; stats_entry.vec_predicted[i_sample] += vec_predicted[i_sample];
            }
            vec_correlations[axis][0].push_back({event_id, integral_charge, residual_mean, vec_residual});
            vec_correlations[axis][category + 1].push_back({event_id, integral_charge, residual_mean, vec_residual});
            t_records.Fill();
            if (i_entry == n_training) {
                vec_examples[axis].push_back({vec_observed, vec_predicted, vec_residual}); vec_example_ids[axis].push_back(strip_id);
            }
        }
        // 单条残差相加必须恢复已有事件总残差；此处不除条数。
        TVectorD vec_charge(5);
        for (int i_layer = 0; i_layer < 5; ++i_layer) vec_charge(i_layer) = vec_event_truth->at(i_layer);
        for (int i_axis = 0; i_axis < 2; ++i_axis) {
            if (t_summed_waves->GetEntry(2 * i_entry + i_axis) <= 0 || source_event != event_id)
                throw std::runtime_error("Cannot match original summed waveform");
            const TVectorD vec_model = (*mat_unit_response[i_axis]) * vec_charge;
            for (int i_sample = 0; i_sample < n_samples; ++i_sample) {
                max_observed_difference = std::max(max_observed_difference, std::abs(vec_summed_observed[i_axis](i_sample) - vec_original_sum->at(i_sample)));
                max_sum_difference = std::max(max_sum_difference, std::abs(vec_summed_residual[i_axis](i_sample) - (vec_original_sum->at(i_sample) - vec_model(i_sample))));
            }
        }
    }
    if (max_observed_difference > 1.e-8 || max_sum_difference > 1.e-8) throw std::runtime_error("Individual residuals fail event-sum identity");

    // ===== 3. 按读出条号分别画平均残差，源条与无源电荷邻条分开 =====
    TTree t_summary("strip_summary", "Validation mean residual by strip and source-charge category");
    int n_strip_events = 0;
    std::vector<double> vec_times(n_samples), vec_mean(n_samples), vec_sd(n_samples), vec_mean_error(n_samples), vec_mean_observed(n_samples), vec_mean_predicted(n_samples);
    for (int i_sample = 0; i_sample < n_samples; ++i_sample) vec_times[i_sample] = i_sample * json_configuration.at("electronics").at("sampleInterval").get<double>();
    t_summary.Branch("direction", &axis); t_summary.Branch("category", &category); t_summary.Branch("strip_id", &strip_id); t_summary.Branch("events", &n_strip_events);
    t_summary.Branch("mean_residual", &vec_mean); t_summary.Branch("std_residual", &vec_sd); t_summary.Branch("mean_error", &vec_mean_error);
    t_summary.Branch("mean_observed", &vec_mean_observed); t_summary.Branch("mean_predicted", &vec_mean_predicted);
    TCanvas c_mean("individual_strip_residual_mean", "Individual strip residuals by source-charge category", 1500, 950);
    c_mean.Divide(2, 2);
    const int curve_colors[]{kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2};
    const int min_plot_count = 30; // 只限制均值图显示；少量条观测仍完整保存到树。
    for (axis = 0; axis < 2; ++axis)
        for (category = 0; category < 2; ++category) {
            c_mean.cd(axis * 2 + category + 1);
            double value_low = 0., value_high = 0.;
            for (const auto& stats_entry : vec_stats[axis][category])
                if (stats_entry.n_events >= min_plot_count) for (double value : stats_entry.vec_sum) { value_low = std::min(value_low, value / stats_entry.n_events); value_high = std::max(value_high, value / stats_entry.n_events); }
            TH1D h_frame(Form("strip_frame_%d_%d", axis, category),
                       Form("%c %s (N>=30);Sample time [ns];Mean residual amplitude", 'X' + axis, category == 0 ? "Initial-source-charge strips" : "Zero initial-source charge"),
                       n_samples, -.5 * json_configuration.at("electronics").at("sampleInterval").get<double>(), vec_times.back() + .5 * json_configuration.at("electronics").at("sampleInterval").get<double>());
            h_frame.SetDirectory(nullptr); h_frame.SetStats(false); h_frame.SetLineColor(kGray + 1);
            h_frame.SetMinimum(value_low - .15 * std::max(1., value_high - value_low)); h_frame.SetMaximum(value_high + .3 * std::max(1., value_high - value_low)); h_frame.DrawCopy("HIST");
            TLegend legend_curves(.57, .59, .89, .89); legend_curves.SetBorderSize(0); legend_curves.SetTextSize(.028);
            int i_curve = 0;
            for (strip_id = 0; strip_id < n_strips; ++strip_id) {
                const auto& stats_entry = vec_stats[axis][category][strip_id]; n_strip_events = stats_entry.n_events;
                if (!n_strip_events) continue;
                for (int i_sample = 0; i_sample < n_samples; ++i_sample) {
                    vec_mean[i_sample] = stats_entry.vec_sum[i_sample] / n_strip_events;
                    vec_sd[i_sample] = n_strip_events > 1 ? std::sqrt(std::max(0., stats_entry.vec_square[i_sample] - n_strip_events * vec_mean[i_sample] * vec_mean[i_sample]) / (n_strip_events - 1)) : 0.;
                    vec_mean_error[i_sample] = vec_sd[i_sample] / std::sqrt(double(n_strip_events)); vec_mean_observed[i_sample] = stats_entry.vec_observed[i_sample] / n_strip_events; vec_mean_predicted[i_sample] = stats_entry.vec_predicted[i_sample] / n_strip_events;
                }
                t_summary.Fill();
                if (n_strip_events < min_plot_count) continue;
                TGraphErrors g_strip(n_samples, vec_times.data(), vec_mean.data(), nullptr, vec_mean_error.data());
                g_strip.SetName(Form("strip_%d_%d_%d", axis, category, strip_id)); g_strip.SetLineColor(curve_colors[i_curve++ % 6]); g_strip.SetLineWidth(2);
                auto* shown_object = g_strip.DrawClone("L SAME"); legend_curves.AddEntry(shown_object, Form("Strip %d, N=%d", strip_id, n_strip_events), "l");
            }
            legend_curves.DrawClone();
        }
    c_mean.Write();

    // ===== 4. 保存首个验证事件的各条观测、模型和残差 =====
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        TCanvas c_example(Form("individual_strip_example_%c", 'X' + i_axis), Form("%c first validation event", 'X' + i_axis), 1500, 950);
        c_example.Divide(2, (vec_examples[i_axis].size() + 1) / 2);
        for (size_t i_strip = 0; i_strip < vec_examples[i_axis].size(); ++i_strip) {
            c_example.cd(i_strip + 1);
            const char* example_names[]{"Observed", "Source-charge prediction", "Residual"};
            const int example_colors[]{kBlack, kBlue + 1, kRed + 1};
            double value_low = 0., value_high = 0.;
            for (const auto& vec_values : vec_examples[i_axis][i_strip]) for (double value : vec_values) { value_low = std::min(value_low, value); value_high = std::max(value_high, value); }
            TLegend legend_curves(.5, .7, .88, .89); legend_curves.SetBorderSize(0);
            for (int i_curve = 0; i_curve < 3; ++i_curve) {
                TGraph g_example(n_samples, vec_times.data(), vec_examples[i_axis][i_strip][i_curve].data());
                g_example.SetName(Form("example_%d_%zu_%d", i_axis, i_strip, i_curve)); g_example.SetTitle(Form("%c strip %d;Sample time [ns];Amplitude", 'X' + i_axis, vec_example_ids[i_axis][i_strip]));
                g_example.SetLineColor(example_colors[i_curve]); g_example.SetLineWidth(2);
                g_example.SetMinimum(value_low - .1 * (value_high - value_low)); g_example.SetMaximum(value_high + .25 * (value_high - value_low));
                auto* shown_object = g_example.DrawClone(i_curve == 0 ? "AL" : "L SAME"); legend_curves.AddEntry(shown_object, example_names[i_curve], "l");
            }
            legend_curves.DrawClone();
        }
        c_example.Write();
    }
    // ===== 5. 单条残差与该条积分电荷的关系，X/Y及源条类别分别统计 =====
    // 平均残差为sum_j r_j/Nsample；乘Nsample*dt即残差积分，两者相关系数相同。
    TTree t_integral_summary("strip_integral_summary", "Validation single-strip mean residual versus same-strip raw integral charge; selection 0 all,1 positive initial source,2 zero initial source");
    int selection = 0, n_observations = 0, n_independent_events = 0, fit_status = -1;
    double pearson = 0., intercept = 0., intercept_error = 0., slope = 0., slope_error = 0.;
    t_integral_summary.Branch("direction", &axis); t_integral_summary.Branch("selection", &selection);
    t_integral_summary.Branch("strip_observations", &n_observations); t_integral_summary.Branch("event_clusters", &n_independent_events);
    t_integral_summary.Branch("pearson", &pearson); t_integral_summary.Branch("intercept", &intercept);
    t_integral_summary.Branch("intercept_cluster_error", &intercept_error); t_integral_summary.Branch("slope", &slope);
    t_integral_summary.Branch("slope_cluster_error", &slope_error); t_integral_summary.Branch("fit_status", &fit_status);
    TCanvas c_integral("individual_strip_residual_vs_integral", "Single-strip residual versus same-strip integral charge", 1650, 900);
    c_integral.Divide(3, 2);
    TCanvas c_conditional("individual_strip_conditional_waveforms", "Single-strip mean residual by integral charge and time", 1650, 900);
    c_conditional.Divide(3, 2);
    const char* selection_labels[]{"All stored strips", "Positive initial-source charge", "Zero initial-source charge"};
    for (axis = 0; axis < 2; ++axis) {
        TParameter<double>(Form("integral_gain_%c", 'X' + axis), integral_gain[axis]).Write();
        for (selection = 0; selection < 3; ++selection) {
            const auto& vec_rows = vec_correlations[axis][selection]; n_observations = vec_rows.size();
            std::vector<double> vec_charges, vec_means;
            for (const auto& vec_row : vec_rows) { vec_charges.push_back(vec_row.charge_ne); vec_means.push_back(vec_row.mean_residual); }
            const auto charge_range = std::minmax_element(vec_charges.begin(), vec_charges.end());
            const auto mean_range = std::minmax_element(vec_means.begin(), vec_means.end());
            const double charge_margin = .03 * (*charge_range.second - *charge_range.first);
            const double mean_margin = .03 * (*mean_range.second - *mean_range.first);
            TGraph g_integral(n_observations, vec_charges.data(), vec_means.data());
            TF1 f_line(Form("strip_integral_line_%d_%d", axis, selection), "pol1", *charge_range.first, *charge_range.second);
            TFitResultPtr fit_result = g_integral.Fit(&f_line, "QSN"); fit_status = int(fit_result);
            pearson = g_integral.GetCorrelationFactor(); intercept = f_line.GetParameter(0); slope = f_line.GetParameter(1);
            // 同一事件多根条相关，用按事件聚类的OLS sandwich协方差估计参数标准误。
            double charge_mean = 0., charge_square = 0.;
            for (double q : vec_charges) charge_mean += q / n_observations;
            std::map<int, std::array<double, 2>> scores_by_event;
            for (const auto& vec_row : vec_rows) {
                const double centered_charge = vec_row.charge_ne - charge_mean;
                const double fit_residual = vec_row.mean_residual - intercept - slope * vec_row.charge_ne;
                scores_by_event[vec_row.event_id][0] += fit_residual; scores_by_event[vec_row.event_id][1] += fit_residual * centered_charge;
                charge_square += centered_charge * centered_charge;
            }
            n_independent_events = scores_by_event.size();
            double variance_mean = 0., variance_slope = 0., covariance = 0.;
            for (const auto& score_entry : scores_by_event) {
                variance_mean += score_entry.second[0] * score_entry.second[0] / (double(n_observations) * n_observations);
                variance_slope += score_entry.second[1] * score_entry.second[1] / (charge_square * charge_square);
                covariance += score_entry.second[0] * score_entry.second[1] / (n_observations * charge_square);
            }
            const double correction = double(n_independent_events) / (n_independent_events - 1) * (n_observations - 1.) / (n_observations - 2.);
            slope_error = std::sqrt(std::max(0., correction * variance_slope));
            intercept_error = std::sqrt(std::max(0., correction * (variance_mean + charge_mean * charge_mean * variance_slope - 2. * charge_mean * covariance)));
            t_integral_summary.Fill();
            c_integral.cd(axis * 3 + selection + 1); gPad->SetRightMargin(.17);
            TH2D h2_density(Form("strip_integral_density_%d_%d", axis, selection),
                         Form("%c %s;Same-strip raw integral charge [electron equivalent];Mean waveform residual [amplitude]", 'X' + axis, selection_labels[selection]),
                         80, *charge_range.first - charge_margin, *charge_range.second + charge_margin,
                         80, *mean_range.first - mean_margin, *mean_range.second + mean_margin);
            h2_density.SetDirectory(nullptr); h2_density.SetStats(false); h2_density.GetZaxis()->SetTitle("Strip observations");
            for (const auto& vec_row : vec_rows) h2_density.Fill(vec_row.charge_ne, vec_row.mean_residual);
            h2_density.DrawCopy("COLZ");
            if (fit_status == 0) {
                f_line.SetLineColor(kRed + 1); f_line.SetLineWidth(2); f_line.DrawClone("SAME");
                TPaveText pave_label(.13, .68, .74, .88, "NDC"); pave_label.SetFillColor(kWhite); pave_label.SetBorderSize(0);
                pave_label.SetTextAlign(12); pave_label.SetTextSize(.028);
                pave_label.AddText(Form("y=a+b x, Pearson=%.4f", pearson));
                pave_label.AddText(Form("a=%.4g #pm %.2g", intercept, intercept_error));
                pave_label.AddText(Form("b=%.4g #pm %.2g (event-cluster SE)", slope, slope_error)); pave_label.DrawClone();
            }
            c_conditional.cd(axis * 3 + selection + 1); gPad->SetRightMargin(.18);
            TProfile2D p_conditional(Form("strip_conditional_%d_%d", axis, selection),
                Form("%c %s;Same-strip raw integral charge [electron equivalent];Sample time [ns];Mean waveform residual [amplitude]", 'X' + axis, selection_labels[selection]),
                12, *charge_range.first - charge_margin, *charge_range.second + charge_margin,
                n_samples, -.5 * json_configuration.at("electronics").at("sampleInterval").get<double>(), vec_times.back() + .5 * json_configuration.at("electronics").at("sampleInterval").get<double>());
            p_conditional.SetDirectory(nullptr); p_conditional.SetStats(false);
            for (const auto& vec_row : vec_rows)
                for (int i_sample = 0; i_sample < n_samples; ++i_sample) p_conditional.Fill(vec_row.charge_ne, vec_times[i_sample], vec_row.waveform[i_sample]);
            p_conditional.DrawCopy("COLZ");
            std::cout << "Integral relation " << "XY"[axis] << " selection=" << selection << " strips=" << n_observations
                      << " events=" << n_independent_events << " Pearson=" << pearson << " slope=" << slope << std::endl;
        }
    }
    t_integral_summary.Write(); c_integral.Write(); c_conditional.Write();
    TNamed("integral_relation_definition", "Same-strip I=dt*sum(y), Qint=c_direction*I; c trained against total event MC using summed noisy waveform; electron-equivalent scale, not a per-strip MC charge calibration. y-axis=sum(r)/Nsample; correlation equal to residual integral correlation. Validation only; OLS fits descriptive, errors clustered by event. Zero initial-source charge means prediction=0 and r=y, so perfect integral correlation is an algebraic identity, not evidence for a correction.").Write();
    t_training_records.Write(); t_records.Write(); t_summary.Write();
    TParameter<double>("max_observed_sum_difference", max_observed_difference).Write();
    TParameter<double>("max_residual_sum_difference", max_sum_difference).Write();
    TParameter<int>("mean_plot_min_count", min_plot_count).Write();
    TParameter<int>("analyzed_events", n_entries).Write(); TParameter<int>("training_events", n_training).Write();
    TNamed("source_file", analysis_file).Write(); TNamed("configuration", named_configuration->GetTitle()).Write();
    TNamed("definition", "r_d,s=y_d,s-Acentral_d*Qsource_d,s; Qsource sums tree3.avalanche_ne by initial source strip and initial z layer, not collected-strip truth; source categories 0 positive initial-strip Qsource,1 zero initial-strip Qsource; zero initial charge may include drift transfer and induced neighbor signals; observed stored channels only; ADC replay identical to source analysis; summed residual equals previous event residual; validation statistics only; no correction or charge solver changes; central-only prediction omits neighbor response.").Write();
    file_output.Close();
    t_waves->ResetBranchAddresses(); t_truth->ResetBranchAddresses(); t_summed_waves->ResetBranchAddresses(); t_metadata->ResetBranchAddresses();
    delete vec_types; delete vec_strip_ids; delete vec_raw_waves; delete vec_event_truth; delete vec_z; delete vec_avalanche;
    delete vec_source_strip[0]; delete vec_source_strip[1]; delete vec_original_sum; delete vec_lower; delete vec_upper;
    std::cout << "Saved individual strip residuals: " << output_file << " sum differences " << max_observed_difference << ", " << max_sum_difference << std::endl;
}
