#include "../../../../analysis/sim/public/RootPlotUtils.h"
#include <TGraphErrors.h>
#include <TF1.h>
#include <TH1D.h>
#include <TMath.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <nlohmann/json.hpp>
#include <map>
#include <array>
#include <iostream>

// 输入要求：individual_strip_residual研究ROOT，含互斥的训练和验证条树，及source_file指向原逐条分析。
// Q是单条原始积分电子等效电荷；只保留Q>=0。训练12组幅度五次GLS，X/Y独立。
// 验证只用该条观测Q和方向修正，不能使用初始源电荷类别。保留原A/M和无权NNLS。
// nValidationEvents>0只检查前若干验证事件，训练样本不变；0使用全部验证事件。
void garfield_individual_strip_quintic_correction_AIinit(const char* input_file = "result/sim/microtpc/charge/track/strip/study/residual_integral/normal/tau50ns/dt25ns/individual_strip_residual.root",
                                                       const char* output_file = "result/sim/microtpc/charge/track/strip/study/residual_integral/normal/tau50ns/dt25ns/quintic_strip_correction.root",
                                                       int n_validation_events = 0) {
    constexpr int kGroups = 12;
    // ===== 1. 读取单条样本及原重建矩阵 =====
    TFile file_input(input_file, "READ");
    auto* t_training = file_input.Get<TTree>("training_strip_residuals");
    auto* t_validation = file_input.Get<TTree>("strip_residuals");
    auto* named_source_file = file_input.Get<TNamed>("source_file");
    auto* named_configuration = file_input.Get<TNamed>("configuration");
    if (file_input.IsZombie() || !t_training || !t_validation || !named_source_file || !named_configuration)
        throw std::runtime_error("Cannot read individual strip study");
    TFile file_source(named_source_file->GetTitle(), "READ");
    auto* t_waves = file_source.Get<TTree>("waveforms");
    TMatrixD* mat_a[2]{file_source.Get<TMatrixD>("A_X"), file_source.Get<TMatrixD>("A_Y")};
    TMatrixD* mat_m[2]{file_source.Get<TMatrixD>("M_X"), file_source.Get<TMatrixD>("M_Y")};
    TVectorD* fixed_mean[2]{file_source.Get<TVectorD>("wave_residual_mean_X"), file_source.Get<TVectorD>("wave_residual_mean_Y")};
    if (file_source.IsZombie() || !t_waves || !mat_a[0] || !mat_a[1] || !mat_m[0] || !mat_m[1] || !fixed_mean[0] || !fixed_mean[1])
        throw std::runtime_error("Cannot read original strip response");
    int event_id = 0, axis = 0, strip_id = 0;
    double integral_charge = 0., source_truth[5]{};
    std::map<int, std::array<double, 5>> truth_by_event;
    t_waves->SetBranchAddress("event", &event_id); t_waves->SetBranchAddress("truth_ne", source_truth);
    for (Long64_t i_entry = 0; i_entry < t_waves->GetEntries(); ++i_entry) {
        if (t_waves->GetEntry(i_entry) <= 0) throw std::runtime_error("Cannot read event truth");
        for (int i_layer = 0; i_layer < 5; ++i_layer) truth_by_event[event_id][i_layer] = source_truth[i_layer];
    }
    t_waves->ResetBranchAddresses();
    struct TrainingStrip {
        int event_id = 0;
        double charge_ne = 0.;
        std::vector<double> vec_residual;
    };
    std::vector<TrainingStrip> vec_training[2];
    std::vector<double>* vec_residual = nullptr;
    t_training->SetBranchAddress("event", &event_id); t_training->SetBranchAddress("direction", &axis);
    t_training->SetBranchAddress("integral_charge_equiv_ne", &integral_charge); t_training->SetBranchAddress("residual", &vec_residual);
    for (Long64_t i_entry = 0; i_entry < t_training->GetEntries(); ++i_entry) {
        if (t_training->GetEntry(i_entry) <= 0) throw std::runtime_error("Cannot read training strip");
        if (integral_charge >= 0.) vec_training[axis].push_back({event_id, integral_charge, *vec_residual});
    }
    t_training->ResetBranchAddresses(); delete vec_residual; vec_residual = nullptr;
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot create quintic correction output");

    // ===== 2. 只用训练事件确定残差形状和五次幅度函数 =====
    TVectorD vec_shape[2], vec_polynomial[2];
    double fitted_range[2][2]{}, training_chi2[2]{};
    TCanvas c_training("quintic_training_amplitude", "Train-only quintic amplitude model", 1400, 600);
    c_training.Divide(2, 1);
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        const int n_samples = mat_a[i_axis]->GetNrows();
        TMatrixD mat_training_rows(vec_training[i_axis].size(), n_samples);
        std::vector<double> vec_charges;
        for (size_t i_strip = 0; i_strip < vec_training[i_axis].size(); ++i_strip) {
            vec_charges.push_back(vec_training[i_axis][i_strip].charge_ne);
            for (int i_sample = 0; i_sample < n_samples; ++i_sample) mat_training_rows(i_strip, i_sample) = vec_training[i_axis][i_strip].vec_residual[i_sample];
        }
        const auto vec_mean = SimAnalysis::Mean(mat_training_rows);
        if (!(vec_mean.Norm2Sqr() > 0.)) throw std::runtime_error("Zero training residual shape");
        vec_shape[i_axis].ResizeTo(vec_mean); vec_shape[i_axis] = vec_mean; vec_shape[i_axis] *= 1. / std::sqrt(vec_mean.Norm2Sqr());
        std::sort(vec_charges.begin(), vec_charges.end());
        TVectorD vec_edges(kGroups + 1);
        for (int i_group = 0; i_group <= kGroups; ++i_group) vec_edges(i_group) = vec_charges[(vec_charges.size() - 1) * i_group / kGroups];
        std::vector<const TrainingStrip*> vec_groups[kGroups];
        for (const auto& vec_row : vec_training[i_axis]) {
            int i_group = 0;
            while (i_group < kGroups + 1 && !(vec_row.charge_ne < vec_edges.GetMatrixArray()[i_group]))
                ++i_group;
            --i_group;
            if (i_group == kGroups) i_group = kGroups - 1; // 最后一组包含训练最大电荷。
            vec_groups[i_group].push_back(&vec_row);
        }
        TVectorD vec_grouped_charge(kGroups), vec_amplitude(kGroups), vec_amplitude_error(kGroups);
        std::map<int, TVectorD> scores_by_event;
        for (int i_group = 0; i_group < kGroups; ++i_group) {
            const int n_group = vec_groups[i_group].size();
            for (const auto* vec_row : vec_groups[i_group]) {
                vec_grouped_charge(i_group) += vec_row->charge_ne / n_group;
                for (int i_sample = 0; i_sample < n_samples; ++i_sample) vec_amplitude(i_group) += vec_shape[i_axis](i_sample) * vec_row->vec_residual[i_sample] / n_group;
            }
            std::map<int, double> group_scores;
            for (const auto* vec_row : vec_groups[i_group]) {
                double projection = 0.;
                for (int i_sample = 0; i_sample < n_samples; ++i_sample) projection += vec_shape[i_axis](i_sample) * vec_row->vec_residual[i_sample];
                group_scores[vec_row->event_id] += (projection - vec_amplitude(i_group)) / n_group;
            }
            const double correction = std::sqrt(double(group_scores.size()) / (group_scores.size() - 1));
            for (const auto& map_entry : group_scores) {
                auto insert_result = scores_by_event.emplace(map_entry.first, TVectorD(kGroups)); insert_result.first->second(i_group) = correction * map_entry.second;
            }
        }
        TMatrixD mat_v_amplitude(kGroups, kGroups), mat_design(kGroups, 6);
        for (const auto& map_entry : scores_by_event) mat_v_amplitude.Rank1Update(map_entry.second, 1.);
        for (int i_group = 0; i_group < kGroups; ++i_group) {
            vec_amplitude_error(i_group) = std::sqrt(std::max(0., mat_v_amplitude(i_group, i_group))); mat_design(i_group, 0) = 1.;
            for (int i_power = 1; i_power < 6; ++i_power) mat_design(i_group, i_power) = mat_design(i_group, i_power - 1) * (vec_grouped_charge(i_group) / 1000.);
        }
        const auto fit_gls = SimAnalysis::FitGLS(mat_design, mat_v_amplitude, vec_amplitude);
        if (!SimAnalysis::Finite(fit_gls.charge)) throw std::runtime_error("Train-only quintic GLS failed");
        vec_polynomial[i_axis].ResizeTo(6); TMatrixD mat_v_coefficient(fit_gls.Vcharge);
        for (int i_power = 0; i_power < 6; ++i_power) {
            vec_polynomial[i_axis](i_power) = fit_gls.charge(i_power) / std::pow(1000., i_power);
            for (int i_col = 0; i_col < 6; ++i_col) mat_v_coefficient(i_power, i_col) /= std::pow(1000., i_power + i_col);
        }
        fitted_range[i_axis][0] = vec_grouped_charge(0); fitted_range[i_axis][1] = vec_grouped_charge(kGroups - 1); training_chi2[i_axis] = fit_gls.chi2;
        vec_shape[i_axis].Write(Form("training_shape_%c", 'X' + i_axis)); vec_polynomial[i_axis].Write(Form("quintic_coefficients_%c", 'X' + i_axis));
        mat_v_coefficient.Write(Form("quintic_covariance_%c", 'X' + i_axis)); mat_v_amplitude.Write(Form("training_group_covariance_%c", 'X' + i_axis));
        vec_grouped_charge.Write(Form("training_group_charge_%c", 'X' + i_axis)); vec_amplitude.Write(Form("training_group_amplitude_%c", 'X' + i_axis)); vec_edges.Write(Form("training_charge_edges_%c", 'X' + i_axis));
        c_training.cd(i_axis + 1);
        TGraphErrors g_training(kGroups, vec_grouped_charge.GetMatrixArray(), vec_amplitude.GetMatrixArray(), nullptr, vec_amplitude_error.GetMatrixArray());
        g_training.SetName(Form("training_amplitude_%c", 'X' + i_axis)); g_training.SetMarkerStyle(20);
        g_training.SetTitle(Form("%c train-only quintic;Same-strip integral charge [electron equivalent];Residual projection amplitude", 'X' + i_axis)); g_training.DrawClone("AP");
        TF1 f_curve(Form("quintic_training_fit_%c", 'X' + i_axis), "pol5", vec_grouped_charge(0), vec_grouped_charge(kGroups - 1));
        f_curve.SetParameters(vec_polynomial[i_axis].GetMatrixArray()); f_curve.SetLineColor(kRed + 1); f_curve.DrawClone("SAME");
    }
    output.cd(); c_training.Write();

    // ===== 3. 同一条验证观测，比较不修正、固定均值和五次修正 =====
    // 所有方案均跳过Q<0的条；Q>=0时直接计算五次式，不截幅、不迭代、不限制外推。
    // 范围外事件另计数，以便判断高阶多项式外推对尾部的影响。
    struct QuinticChargeEvent {
        TVectorD vec_sums[2][3][3];
        bool is_solved[2][3]{{true, true, true}, {true, true, true}};
        int n_stored[2]{}, n_selected[2]{};
        QuinticChargeEvent() {
            for (auto& vec_axis : vec_sums) for (auto& vec_corr : vec_axis) for (auto& vec_q : vec_corr) { vec_q.ResizeTo(5); vec_q.Zero(); }
        }
    };
    std::map<int, QuinticChargeEvent> events_by_id;
    int excluded_count[2]{}, below_range_count[2]{}, above_range_count[2]{}, selected_count[2]{};
    std::vector<double>* vec_observed = nullptr;
    t_validation->SetBranchAddress("event", &event_id); t_validation->SetBranchAddress("direction", &axis);
    t_validation->SetBranchAddress("strip_id", &strip_id); t_validation->SetBranchAddress("integral_charge_equiv_ne", &integral_charge);
    t_validation->SetBranchAddress("observed", &vec_observed); t_validation->SetBranchAddress("residual", &vec_residual);
    TMatrixD mat_wave_sum(6, mat_a[0]->GetNrows()), mat_wave_square(6, mat_a[0]->GetNrows());
    TTree t_strip_corrections("strip_corrections", "Selected validation strips, quintic evaluated once from original Q");
    double predicted_amplitude = 0.; std::vector<double> vec_corrected_residual;
    t_strip_corrections.Branch("event", &event_id); t_strip_corrections.Branch("direction", &axis); t_strip_corrections.Branch("strip_id", &strip_id);
    t_strip_corrections.Branch("integral_charge_equiv_ne", &integral_charge); t_strip_corrections.Branch("predicted_amplitude", &predicted_amplitude);
    t_strip_corrections.Branch("quintic_waveform_residual", &vec_corrected_residual);
    for (Long64_t i_entry = 0; i_entry < t_validation->GetEntries(); ++i_entry) {
        if (t_validation->GetEntry(i_entry) <= 0) throw std::runtime_error("Cannot read validation strip");
        if (!events_by_id.count(event_id) && n_validation_events > 0 && int(events_by_id.size()) >= n_validation_events) break;
        auto& event_entry = events_by_id[event_id]; ++event_entry.n_stored[axis];
        if (integral_charge < 0.) { ++excluded_count[axis]; continue; }
        ++event_entry.n_selected[axis]; ++selected_count[axis];
        below_range_count[axis] += integral_charge < fitted_range[axis][0]; above_range_count[axis] += integral_charge > fitted_range[axis][1];
        predicted_amplitude = vec_polynomial[axis](5);
        for (int i_power = 4; i_power >= 0; --i_power) predicted_amplitude = predicted_amplitude * integral_charge + vec_polynomial[axis](i_power);
        vec_corrected_residual.resize(vec_observed->size());
        for (int i_corr = 0; i_corr < 3; ++i_corr) {
            TVectorD vec_wave(vec_observed->size());
            for (size_t i_sample = 0; i_sample < vec_observed->size(); ++i_sample) {
                const double correction = i_corr == 0 ? 0. : i_corr == 1 ? (*fixed_mean[axis])(i_sample) : vec_shape[axis](i_sample) * predicted_amplitude;
                vec_wave(i_sample) = vec_observed->at(i_sample) - correction;
                const double residual_value = vec_residual->at(i_sample) - correction;
                mat_wave_sum(axis * 3 + i_corr, i_sample) += residual_value; mat_wave_square(axis * 3 + i_corr, i_sample) += residual_value * residual_value;
                if (i_corr == 2) vec_corrected_residual[i_sample] = residual_value;
            }
            TVectorD charge_ne = (*mat_m[axis]) * vec_wave;
            if (SimAnalysis::Finite(charge_ne)) {
                event_entry.vec_sums[axis][i_corr][0] += charge_ne;
                for (int i_layer = 0; i_layer < 5; ++i_layer) charge_ne(i_layer) = std::max(0., charge_ne(i_layer));
                event_entry.vec_sums[axis][i_corr][1] += charge_ne;
            } else { event_entry.is_solved[axis][0] = false; event_entry.is_solved[axis][1] = false; }
            try {
                const auto nnls_result = SimAnalysis::SolveNNLSLawHanson(vec_wave, *mat_a[axis]);
                if (SimAnalysis::Finite(nnls_result.first)) event_entry.vec_sums[axis][i_corr][2] += nnls_result.first;
                else event_entry.is_solved[axis][2] = false;
            } catch (const std::runtime_error&) { event_entry.is_solved[axis][2] = false; }
        }
        t_strip_corrections.Fill();
    }
    t_validation->ResetBranchAddresses(); delete vec_observed; delete vec_residual;

    // ===== 4. 逐事件保存电荷与真实事件电荷的残差，三种方案成功状态配对 =====
    TTree t_corrected_charges("corrected_charges", "Validation, same Q>=0 strips in all corrections; layer index 5 total");
    int correction = 0, method_id = 0, n_events = 0, n_used_strips = 0, n_stored_strips = 0;
    bool is_success = false;
    double charge_ne[6]{}, residual_ne[6]{};
    t_corrected_charges.Branch("event", &event_id); t_corrected_charges.Branch("direction", &axis);
    t_corrected_charges.Branch("correction", &correction); t_corrected_charges.Branch("method", &method_id); t_corrected_charges.Branch("success", &is_success);
    t_corrected_charges.Branch("used_strips", &n_used_strips); t_corrected_charges.Branch("stored_strips", &n_stored_strips);
    t_corrected_charges.Branch("charge_ne", charge_ne, "charge_ne[6]/D"); t_corrected_charges.Branch("residual_ne", residual_ne, "residual_ne[6]/D");
    std::vector<std::array<double, 6>> vec_charge_residuals[2][3][3], vec_truth_samples[2][3];
    int failed_counts[2][3]{};
    for (const auto& map_entry : events_by_id) {
        event_id = map_entry.first; const auto& vec_values = map_entry.second;
        for (axis = 0; axis < 2; ++axis) {
            n_used_strips = vec_values.n_selected[axis]; n_stored_strips = vec_values.n_stored[axis];
            for (method_id = 0; method_id < 3; ++method_id) {
                is_success = vec_values.is_solved[axis][method_id];
                if (!is_success) ++failed_counts[axis][method_id];
                if (is_success) {
                    std::array<double, 6> truth_ne{};
                    for (int i_layer = 0; i_layer < 5; ++i_layer) { truth_ne[i_layer] = truth_by_event.at(event_id)[i_layer]; truth_ne[5] += truth_ne[i_layer]; }
                    vec_truth_samples[axis][method_id].push_back(truth_ne);
                }
                for (correction = 0; correction < 3; ++correction) {
                    charge_ne[5] = residual_ne[5] = 0.;
                    for (int i_layer = 0; i_layer < 5; ++i_layer) {
                        charge_ne[i_layer] = is_success ? vec_values.vec_sums[axis][correction][method_id](i_layer) : std::numeric_limits<double>::quiet_NaN();
                        residual_ne[i_layer] = charge_ne[i_layer] - truth_by_event.at(event_id)[i_layer]; charge_ne[5] += charge_ne[i_layer]; residual_ne[5] += residual_ne[i_layer];
                    }
                    t_corrected_charges.Fill();
                    if (is_success) {
                        std::array<double, 6> res_row; std::copy(residual_ne, residual_ne + 6, res_row.begin()); vec_charge_residuals[axis][correction][method_id].push_back(res_row);
                    }
                }
            }
        }
    }
    // ===== 5. 逐层及总电荷统计，Gaussian核心宽度与全样本标准差分别记录 =====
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
    const char* correction_labels[]{"Raw", "Fixed mean", "Quintic single-strip mean"};
    const int correction_colors[]{kGray + 2, kBlue + 1, kRed + 1};
    for (axis = 0; axis < 2; ++axis)
        for (method_id = 0; method_id < 3; ++method_id) {
            c_comparison.cd(axis * 3 + method_id + 1);
            double value_low = std::numeric_limits<double>::infinity(), value_high = -value_low;
            // 显示核心与常见尾部；极端外推事件仍计入全部统计，画布范围外数量另存。
            for (int i_corr = 0; i_corr < 3; ++i_corr) {
                std::vector<double> vec_values;
                for (const auto& vec_row : vec_charge_residuals[axis][i_corr][method_id]) vec_values.push_back(vec_row[5]);
                double probabilities[]{.16, .5, .84}, quantiles[3]{};
                TMath::Quantiles(vec_values.size(), 3, vec_values.data(), quantiles, probabilities, false);
                const double scale = .5 * (quantiles[2] - quantiles[0]);
                value_low = std::min(value_low, quantiles[1] - 5. * scale); value_high = std::max(value_high, quantiles[1] + 5. * scale);
            }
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
                    for (double residual_value : vec_residuals) centered_sum += (residual_value - bias) * (residual_value - bias);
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
                TParameter<int>(Form("display_outside_%d_%d_%d", axis, method_id, correction),
                    int(h_distribution.GetBinContent(0) + h_distribution.GetBinContent(h_distribution.GetNbinsX() + 1))).Write();
                auto* shown_object = h_distribution.DrawCopy(correction == 0 ? "HIST" : "HIST SAME"); legend_curves.AddEntry(shown_object, correction_labels[correction], "l");
            }
            legend_curves.DrawClone();
        }
    output.cd(); t_corrected_charges.Write(); t_correction_summary.Write(); c_comparison.Write();
    // ===== 6. 保存波形残差及模型外推计数 =====
    TTree t_waveform_summary("waveform_residual_summary", "Pooled selected-strip waveform residuals, before/fixed/quintic; no per-event strip normalization");
    int i_sample = 0, strip_count = 0;
    double time_value = 0., wave_bias = 0., wave_sd = 0., wave_rmse = 0.;
    t_waveform_summary.Branch("direction", &axis); t_waveform_summary.Branch("correction", &correction); t_waveform_summary.Branch("sample", &i_sample);
    t_waveform_summary.Branch("time_ns", &time_value); t_waveform_summary.Branch("strip_observations", &strip_count);
    t_waveform_summary.Branch("mean", &wave_bias); t_waveform_summary.Branch("std", &wave_sd); t_waveform_summary.Branch("rmse", &wave_rmse);
    const auto json_configuration = nlohmann::json::parse(named_configuration->GetTitle());
    std::vector<double> vec_wave_times(mat_a[0]->GetNrows()), vec_wave_curves[2][3][3];
    for (axis = 0; axis < 2; ++axis) {
        for (correction = 0; correction < 3; ++correction)
            for (i_sample = 0; i_sample < mat_a[axis]->GetNrows(); ++i_sample) {
                strip_count = selected_count[axis]; time_value = i_sample * json_configuration.at("electronics").at("sampleInterval").get<double>();
                wave_bias = mat_wave_sum(axis * 3 + correction, i_sample) / strip_count;
                wave_rmse = std::sqrt(mat_wave_square(axis * 3 + correction, i_sample) / strip_count);
                wave_sd = std::sqrt(std::max(0., mat_wave_square(axis * 3 + correction, i_sample) - strip_count * wave_bias * wave_bias) / (strip_count - 1));
                vec_wave_times[i_sample] = time_value; vec_wave_curves[axis][correction][0].push_back(wave_bias);
                vec_wave_curves[axis][correction][1].push_back(wave_sd); vec_wave_curves[axis][correction][2].push_back(wave_rmse); t_waveform_summary.Fill();
            }
        TParameter<int>(Form("excluded_negative_%c", 'X' + axis), excluded_count[axis]).Write();
        TParameter<int>(Form("selected_strips_%c", 'X' + axis), selected_count[axis]).Write();
        TParameter<int>(Form("below_fit_range_%c", 'X' + axis), below_range_count[axis]).Write();
        TParameter<int>(Form("above_fit_range_%c", 'X' + axis), above_range_count[axis]).Write();
        TParameter<double>(Form("training_chi2_%c", 'X' + axis), training_chi2[axis]).Write();
    }
    TCanvas c_waveform("quintic_waveform_residual_comparison", "Selected single-strip waveform residual before/after correction", 1650, 900);
    c_waveform.Divide(3, 2);
    const char* wave_metric_labels[]{"Mean waveform residual", "Waveform residual standard deviation", "Waveform residual RMSE"};
    for (int i_axis = 0; i_axis < 2; ++i_axis)
        for (int i_metric = 0; i_metric < 3; ++i_metric) {
            c_waveform.cd(i_axis * 3 + i_metric + 1);
            double value_low = 0., value_high = 0.;
            for (int i_corr = 0; i_corr < 3; ++i_corr)
                for (double residual_value : vec_wave_curves[i_axis][i_corr][i_metric]) { value_low = std::min(value_low, residual_value); value_high = std::max(value_high, residual_value); }
            const double margin = .12 * (value_high - value_low);
            TH1D h_frame(Form("quintic_wave_frame_%d_%d", i_axis, i_metric),
                       Form("%c %s;Sample time [ns];Single-strip residual amplitude", 'X' + i_axis, wave_metric_labels[i_metric]),
                       vec_wave_times.size(), -.5 * json_configuration.at("electronics").at("sampleInterval").get<double>(),
                       vec_wave_times.back() + .5 * json_configuration.at("electronics").at("sampleInterval").get<double>());
            h_frame.SetDirectory(nullptr); h_frame.SetStats(false); h_frame.SetLineColor(kGray + 1); h_frame.SetMinimum(value_low - margin); h_frame.SetMaximum(value_high + margin); h_frame.DrawCopy("HIST");
            TLegend legend_curves(.46, .71, .89, .89); legend_curves.SetBorderSize(0); legend_curves.SetTextSize(.028);
            for (int i_corr = 0; i_corr < 3; ++i_corr) {
                TGraph g_training(vec_wave_times.size(), vec_wave_times.data(), vec_wave_curves[i_axis][i_corr][i_metric].data());
                g_training.SetName(Form("quintic_wave_%d_%d_%d", i_axis, i_metric, i_corr)); g_training.SetLineColor(correction_colors[i_corr]); g_training.SetLineWidth(2);
                auto* shown_object = g_training.DrawClone("L SAME"); legend_curves.AddEntry(shown_object, correction_labels[i_corr], "l");
            }
            legend_curves.DrawClone();
        }
    c_waveform.Write();
    TNamed("display_definition", "Total charge histogram display is union of each correction median +/- 5*(q84-q16)/2; under/overflow counts saved as display_outside_direction_method_correction; all finite paired events retained in statistics and corrected_charges").Write();
    t_strip_corrections.Write(); t_waveform_summary.Write();
    TParameter<int>("validation_events", events_by_id.size()).Write(); TParameter<int>("training_amplitude_ndf", 6).Write();
    TNamed("source_file", input_file).Write(); TNamed("configuration", named_configuration->GetTitle()).Write();
    TNamed("definition", "Train only: each direction s=mean(selected training strip residual)/L2 norm; Q>=0, 12 training charge-quantile groups, last bin includes maximum; grouped amplitude c=s dot group mean, full event-cluster covariance, quintic GLS. Validation correction y'=y-s*pol5(Qstrip), raw Q computed once, no source-category input, no clipping/extrapolation cutoff; count outside group-mean fit range. Paired raw/fixed/quintic reconstructions use identical selected Q>=0 strip observations, original A/M and unweighted NNLS. layer 5=total. Stored observed noise reused exactly; event truth only for residual evaluation.").Write();
    output.Close();
    std::cout << "Saved train-only quintic strip correction: " << output_file << std::endl;
}
