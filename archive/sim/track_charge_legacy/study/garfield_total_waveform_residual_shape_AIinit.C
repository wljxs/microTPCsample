#include "../../../../analysis/sim/public/RootPlotUtils.h"
#include <TGraphErrors.h>
#include <TF1.h>
#include <TLegend.h>
#include <TPaveText.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <nlohmann/json.hpp>
#include <algorithm>
#include <array>
#include <iostream>

// 输入要求：总波形电荷分析ROOT，waveforms含observed/truth_ne/calibration，A为全条响应。
// r=y_total-A_total*QMC，不除条数。X/Y独立；训练积分标定和分组边界，验证分组画图。
// 只保留Qint>=0，12组；二次曲线对验证分组点作描述性拟合，不用于修正。
void garfield_total_waveform_residual_shape_AIinit(const char* input_file = "result/sim/microtpc/charge/track/shaped_replay/total/normal/tau50ns/dt25ns/normal_n1_tau50_25ns_wave_residual_mean.root",
                                                 const char* output_file = "result/sim/microtpc/charge/track/total/study/residual_integral/normal/tau50ns/dt25ns/total_waveform_residual_shape_quadratic.root") {
    constexpr int kGroups = 12;
    // ===== 1. 读取总波形及全条模型，构造MC波形残差 =====
    TFile file_input(input_file, "READ");
    auto* t_events = file_input.Get<TTree>("waveforms"); auto* named_configuration = file_input.Get<TNamed>("configuration");
    if (file_input.IsZombie() || !t_events || !named_configuration || file_input.Get<TTree>("strip_charges"))
        throw std::runtime_error("Cannot read total-waveform analysis");
    const auto config = nlohmann::json::parse(named_configuration->GetTitle());
    TMatrixD* mat_response[]{file_input.Get<TMatrixD>("A_X"), file_input.Get<TMatrixD>("A_Y")}; // 总响应，Nsample×5。
    TVectorD* vec_training_mean[]{file_input.Get<TVectorD>("wave_residual_mean_X"), file_input.Get<TVectorD>("wave_residual_mean_Y")};
    if (!mat_response[0] || !mat_response[1] || !vec_training_mean[0] || !vec_training_mean[1]) throw std::runtime_error("Missing total response or mean");
    struct TotalResidualEvent {
        int event = 0;
        bool is_training = false;
        double integral = 0., charge_truth = 0., charge_reco = 0.;
        std::vector<double> vec_residual;
    };
    std::vector<TotalResidualEvent> vec_samples[2];
    int event = 0, direction = 0; bool is_calibration = false;
    double truth_ne[5]{}; std::vector<double>* vec_observed = nullptr;
    t_events->SetBranchAddress("event", &event); t_events->SetBranchAddress("direction", &direction);
    t_events->SetBranchAddress("calibration", &is_calibration); t_events->SetBranchAddress("truth_ne", truth_ne); t_events->SetBranchAddress("observed", &vec_observed);
    double sum_iq[2]{}, sum_ii[2]{}, vec_gain[2]{};
    for (Long64_t i_entry = 0; i_entry < t_events->GetEntries(); ++i_entry) {
        if (t_events->GetEntry(i_entry) <= 0) throw std::runtime_error("Cannot read total waveform");
        TotalResidualEvent event_row; event_row.event = event; event_row.is_training = is_calibration; event_row.vec_residual.resize(vec_observed->size());
        for (double q : truth_ne) event_row.charge_truth += q;
        for (size_t i_sample = 0; i_sample < vec_observed->size(); ++i_sample) {
            double model = 0.;
            for (int i_layer = 0; i_layer < 5; ++i_layer) model += (*mat_response[direction])(i_sample, i_layer) * truth_ne[i_layer];
            event_row.vec_residual[i_sample] = vec_observed->at(i_sample) - model;
            event_row.integral += config.at("electronics").at("sampleInterval").get<double>() * vec_observed->at(i_sample);
        }
        if (is_calibration) { sum_iq[direction] += event_row.integral * event_row.charge_truth; sum_ii[direction] += event_row.integral * event_row.integral; }
        vec_samples[direction].push_back(std::move(event_row));
    }
    t_events->ResetBranchAddresses(); delete vec_observed;

    // ===== 2. 仅训练样本标定积分电荷，确定残差形状和12组边界 =====
    TVectorD vec_shape[2]; std::array<double, kGroups + 1> vec_edges[2];
    std::vector<const TotalResidualEvent*> vec_groups[2][kGroups];
    int n_excluded[2]{}, n_outside[2]{};
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        if (!(sum_ii[i_axis] > 0.) || !(vec_training_mean[i_axis]->Norm2Sqr() > 0.)) throw std::runtime_error("Cannot calibrate total integral or shape");
        vec_gain[i_axis] = sum_iq[i_axis] / sum_ii[i_axis];
        vec_shape[i_axis].ResizeTo(*vec_training_mean[i_axis]); vec_shape[i_axis] = *vec_training_mean[i_axis]; vec_shape[i_axis] *= 1. / std::sqrt(vec_shape[i_axis].Norm2Sqr());
        std::vector<double> vec_charges;
        for (auto& event_row : vec_samples[i_axis]) { event_row.charge_reco = vec_gain[i_axis] * event_row.integral; if (event_row.is_training && event_row.charge_reco >= 0.) vec_charges.push_back(event_row.charge_reco); }
        std::sort(vec_charges.begin(), vec_charges.end());
        for (int i_group = 0; i_group <= kGroups; ++i_group) vec_edges[i_axis][i_group] = vec_charges[(vec_charges.size() - 1) * i_group / kGroups];
        for (const auto& event_row : vec_samples[i_axis]) {
            if (event_row.is_training) continue;
            if (event_row.charge_reco < 0.) { ++n_excluded[i_axis]; continue; }
            int i_position = 0;
            while (i_position < static_cast<int>(vec_edges[i_axis].size()) && !(event_row.charge_reco < vec_edges[i_axis][i_position]))
                ++i_position;
            const int i_group = i_position - 1;
            if (i_group < 0 || i_group >= kGroups) { ++n_outside[i_axis]; continue; }
            vec_groups[i_axis][i_group].push_back(&event_row);
        }
    }

    // ===== 3. 总波形分组平均残差及归一化形状 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_output(output_file, "RECREATE"); if (file_output.IsZombie()) throw std::runtime_error("Cannot create total residual output");
    TCanvas c_shapes("residual_shape_comparison", "Total waveform residual shape by integral charge", 1800, 1100); c_shapes.Divide(2, 2);
    TCanvas c_amplitudes("amplitude_vs_integral_charge", "Total waveform residual amplitude versus integral charge", 1400, 600); c_amplitudes.Divide(2, 1);
    TTree t_summary("shape_summary", "Independent validation total waveform group mean and unit-L2 shape amplitude");
    int group = 0, events = 0; double charge_low = 0., charge_high = 0., charge_mean = 0., amplitude = 0., amplitude_error = 0., relative_residual = 0.; bool is_normalization_valid = false;
    std::vector<double> vec_times, vec_mean_values, vec_mean_errors, vec_normalized, vec_normalized_errors;
    t_summary.Branch("direction", &direction); t_summary.Branch("group", &group); t_summary.Branch("events", &events);
    t_summary.Branch("charge_low_ne", &charge_low); t_summary.Branch("charge_high_ne", &charge_high); t_summary.Branch("charge_mean_ne", &charge_mean);
    t_summary.Branch("amplitude", &amplitude); t_summary.Branch("amplitude_error", &amplitude_error); t_summary.Branch("relative_shape_residual", &relative_residual);
    t_summary.Branch("normalization_valid", &is_normalization_valid); t_summary.Branch("time_ns", &vec_times); t_summary.Branch("mean", &vec_mean_values); t_summary.Branch("mean_error", &vec_mean_errors);
    t_summary.Branch("normalized", &vec_normalized); t_summary.Branch("normalized_error", &vec_normalized_errors);
    TTree t_fits("amplitude_fit_summary", "Descriptive quadratic GLS fit of 12 validation total-waveform group amplitudes");
    double coefficient[3]{}, coefficient_error[3]{}, chi2 = 0.; int ndf = 0;
    t_fits.Branch("direction", &direction); t_fits.Branch("coefficient", coefficient, "coefficient[3]/D"); t_fits.Branch("coefficient_error", coefficient_error, "coefficient_error[3]/D"); t_fits.Branch("chi2", &chi2); t_fits.Branch("ndf", &ndf);
    const int colors[]{kAzure + 2, kBlue + 1, kCyan + 2, kTeal + 3, kGreen + 2, kSpring + 5, kOrange - 3, kOrange + 7, kRed + 1, kPink + 7, kMagenta + 1, kViolet + 2};
    for (direction = 0; direction < 2; ++direction) {
        const int n_samples = mat_response[direction]->GetNrows(); vec_times.resize(n_samples);
        for (int i_sample = 0; i_sample < n_samples; ++i_sample) vec_times[i_sample] = i_sample * config.at("electronics").at("sampleInterval").get<double>();
        TGraphErrors g_mean_graphs[kGroups], g_normalized[kGroups]; bool is_normalized_shown[kGroups]{};
        TVectorD vec_charges(kGroups), vec_amplitudes(kGroups), vec_errors(kGroups); TMatrixD mat_v_amplitude(kGroups, kGroups);
        double mean_low = 0., mean_high = 0., shape_low = 0., shape_high = 0.;
        for (int i_sample = 0; i_sample < n_samples; ++i_sample) { shape_low = std::min(shape_low, vec_shape[direction](i_sample)); shape_high = std::max(shape_high, vec_shape[direction](i_sample)); }
        for (group = 0; group < kGroups; ++group) {
            events = vec_groups[direction][group].size(); if (events < 2) throw std::runtime_error("Too few events in total charge group");
            TMatrixD mat_rows(events, n_samples); charge_mean = 0.;
            for (int i_entry = 0; i_entry < events; ++i_entry) {
                const auto& event_row = *vec_groups[direction][group][i_entry]; charge_mean += event_row.charge_reco / events;
                for (int i_sample = 0; i_sample < n_samples; ++i_sample) mat_rows(i_entry, i_sample) = event_row.vec_residual[i_sample];
            }
            const TVectorD vec_mean = SimAnalysis::Mean(mat_rows); TMatrixD mat_v_mean = SimAnalysis::Covariance(mat_rows); mat_v_mean *= 1. / events;
            const TVectorD vec_covariance_shape = mat_v_mean * vec_shape[direction]; amplitude = vec_shape[direction] * vec_mean;
            const double amplitude_variance = vec_shape[direction] * vec_covariance_shape; amplitude_error = std::sqrt(std::max(0., amplitude_variance));
            is_normalization_valid = std::abs(amplitude) > 3. * amplitude_error; is_normalized_shown[group] = is_normalization_valid;
            const TVectorD vec_orthogonal = vec_mean - amplitude * vec_shape[direction]; relative_residual = std::sqrt(vec_orthogonal.Norm2Sqr() / vec_mean.Norm2Sqr());
            vec_mean_values.resize(n_samples); vec_mean_errors.resize(n_samples); vec_normalized.resize(n_samples); vec_normalized_errors.resize(n_samples);
            for (int i_sample = 0; i_sample < n_samples; ++i_sample) {
                vec_mean_values[i_sample] = vec_mean(i_sample); vec_mean_errors[i_sample] = std::sqrt(std::max(0., mat_v_mean(i_sample, i_sample)));
                vec_normalized[i_sample] = amplitude != 0. ? vec_mean(i_sample) / amplitude : std::numeric_limits<double>::quiet_NaN();
                const double variance = mat_v_mean(i_sample, i_sample) - 2. * vec_normalized[i_sample] * vec_covariance_shape(i_sample) + vec_normalized[i_sample] * vec_normalized[i_sample] * amplitude_variance;
                vec_normalized_errors[i_sample] = amplitude != 0. ? std::sqrt(std::max(0., variance)) / std::abs(amplitude) : std::numeric_limits<double>::quiet_NaN();
                mean_low = std::min(mean_low, vec_mean_values[i_sample] - vec_mean_errors[i_sample]); mean_high = std::max(mean_high, vec_mean_values[i_sample] + vec_mean_errors[i_sample]);
                if (is_normalization_valid) { shape_low = std::min(shape_low, vec_normalized[i_sample] - vec_normalized_errors[i_sample]); shape_high = std::max(shape_high, vec_normalized[i_sample] + vec_normalized_errors[i_sample]); }
            }
            charge_low = vec_edges[direction][group]; charge_high = vec_edges[direction][group + 1]; t_summary.Fill();
            vec_charges(group) = charge_mean; vec_amplitudes(group) = amplitude; vec_errors(group) = amplitude_error; mat_v_amplitude(group, group) = amplitude_variance;
            g_mean_graphs[group] = TGraphErrors(n_samples, vec_times.data(), vec_mean_values.data(), nullptr, vec_mean_errors.data());
            g_normalized[group] = TGraphErrors(n_samples, vec_times.data(), vec_normalized.data(), nullptr, vec_normalized_errors.data());
        }
        for (int i_panel = 0; i_panel < 2; ++i_panel) {
            c_shapes.cd(direction * 2 + i_panel + 1);
            const double minimum = i_panel == 0 ? mean_low : shape_low, maximum = i_panel == 0 ? mean_high : shape_high;
            TH1D h_frame(Form("total_frame_%d_%d", direction, i_panel), Form("%c total %s;Sample time [ns];%s", 'X' + direction, i_panel == 0 ? "group mean residual" : "normalized residual", i_panel == 0 ? "Total residual amplitude" : "Unit-L2 shape"), n_samples, -.5 * config.at("electronics").at("sampleInterval").get<double>(), vec_times.back() + .5 * config.at("electronics").at("sampleInterval").get<double>());
            h_frame.SetDirectory(nullptr); h_frame.SetStats(false); h_frame.SetLineColor(kGray + 1); h_frame.SetMinimum(minimum - .12 * (maximum - minimum)); h_frame.SetMaximum(maximum + .25 * (maximum - minimum)); h_frame.DrawCopy("HIST");
            TLegend legend_curves(.54, .48, .9, .89); legend_curves.SetBorderSize(0); legend_curves.SetTextSize(.025);
            for (int i_group = 0; i_group < kGroups; ++i_group) {
                if (i_panel == 1 && !is_normalized_shown[i_group]) continue;
                auto& g_graph = i_panel == 0 ? g_mean_graphs[i_group] : g_normalized[i_group]; g_graph.SetName(Form("total_group_%d_%d_%d", direction, i_panel, i_group));
                g_graph.SetLineColor(colors[i_group]); g_graph.SetMarkerColor(colors[i_group]); g_graph.SetMarkerStyle(20); g_graph.SetMarkerSize(.35); g_graph.SetLineWidth(2); g_graph.SetLineStyle(i_group < kGroups / 2 ? 1 : 2);
                auto* shown_object = g_graph.DrawClone("LP SAME"); legend_curves.AddEntry(shown_object, Form("Q %.0f-%.0f e", vec_edges[direction][i_group], vec_edges[direction][i_group + 1]), "l");
            }
            if (i_panel == 1) {
                TGraph g_reference(n_samples, vec_times.data(), vec_shape[direction].GetMatrixArray()); g_reference.SetLineColor(kBlack); g_reference.SetLineWidth(3); g_reference.SetLineStyle(2);
                auto* shown_object = g_reference.DrawClone("L SAME"); legend_curves.AddEntry(shown_object, "Training total shape", "l");
            }
            legend_curves.DrawClone();
        }

        // ===== 4. 总积分电荷与残差幅度的二次描述性拟合 =====
        // 各组含不同事件，条件于固定训练形状时组均值独立，Vamplitude为对角阵。
        TMatrixD mat_design(kGroups, 3);
        for (int i_group = 0; i_group < kGroups; ++i_group) { mat_design(i_group, 0) = 1.; for (int i_power = 1; i_power < 3; ++i_power) mat_design(i_group, i_power) = mat_design(i_group, i_power - 1) * (vec_charges(i_group) / 1000.); }
        const auto fit_result = SimAnalysis::FitGLS(mat_design, mat_v_amplitude, vec_amplitudes); if (!SimAnalysis::Finite(fit_result.charge)) throw std::runtime_error("Total amplitude fit failed");
        TMatrixD mat_v_coefficient(fit_result.Vcharge);
        for (int i_power = 0; i_power < 3; ++i_power) { coefficient[i_power] = fit_result.charge(i_power) / std::pow(1000., i_power); for (int i_col = 0; i_col < 3; ++i_col) mat_v_coefficient(i_power, i_col) /= std::pow(1000., i_power + i_col); coefficient_error[i_power] = std::sqrt(std::max(0., mat_v_coefficient(i_power, i_power))); }
        chi2 = fit_result.chi2; ndf = fit_result.degreesOfFreedom; t_fits.Fill();
        c_amplitudes.cd(direction + 1); TGraphErrors g_graph(kGroups, vec_charges.GetMatrixArray(), vec_amplitudes.GetMatrixArray(), nullptr, vec_errors.GetMatrixArray());
        g_graph.SetName(Form("total_amplitude_groups_%c", 'X' + direction)); g_graph.SetMarkerStyle(20); g_graph.SetTitle(Form("%c total residual amplitude;Total waveform integral charge Q [electrons];Projection amplitude c", 'X' + direction));
        const auto limits = std::minmax_element(vec_amplitudes.GetMatrixArray(), vec_amplitudes.GetMatrixArray() + kGroups); double minimum = std::min(0., *limits.first), maximum = std::max(0., *limits.second), span = maximum - minimum;
        g_graph.SetMinimum(minimum - .15 * span); g_graph.SetMaximum(maximum + .65 * span); g_graph.DrawClone("AP");
        TF1 f_curve(Form("total_amplitude_fit_%c", 'X' + direction), "pol2", vec_charges(0), vec_charges(kGroups - 1)); f_curve.SetParameters(coefficient); for (int i_power = 0; i_power < 3; ++i_power) f_curve.SetParError(i_power, coefficient_error[i_power]); f_curve.SetChisquare(chi2); f_curve.SetNDF(ndf); f_curve.SetLineColor(kRed + 1); f_curve.DrawClone("SAME");
        TPaveText pave_label(.13, .71, .78, .89, "NDC"); pave_label.SetFillColor(kWhite); pave_label.SetBorderSize(0); pave_label.SetTextAlign(12); pave_label.SetTextSize(.025); pave_label.AddText("12-group fit: c = #Sigma_{k=0}^{2} a_{k} Q^{k}");
        for (int i_power = 0; i_power < 3; ++i_power) pave_label.AddText(Form("a_{%d} = %.4g #pm %.2g", i_power, coefficient[i_power], coefficient_error[i_power])); pave_label.AddText(Form("#chi^{2}/ndf = %.2f / %d", chi2, ndf)); pave_label.DrawClone();
        vec_shape[direction].Write(Form("training_shape_%c", 'X' + direction)); mat_v_coefficient.Write(Form("amplitude_fit_covariance_%c", 'X' + direction));
        TParameter<double>(Form("integral_gain_%c", 'X' + direction), vec_gain[direction]).Write(); TParameter<int>(Form("excluded_negative_%c", 'X' + direction), n_excluded[direction]).Write(); TParameter<int>(Form("outside_charge_range_%c", 'X' + direction), n_outside[direction]).Write();
    }
    TParameter<int>("amplitude_fit_degree", 2).Write();
    c_shapes.Write(); c_amplitudes.Write(); t_summary.Write(); t_fits.Write();
    TNamed("source_file", input_file).Write(); TNamed("configuration", named_configuration->GetTitle()).Write();
    TNamed("definition", "True total-waveform analysis input: full-strip A, ADC noise once on total observation. Residual=original observed-A*QMC before subtraction, no strip-count division. Training integral gain and charge quantile edges, 12 groups, Q>=0. Training MC residual mean normalized to unit L2 shape. Validation group means and SEM; normalization error includes amplitude covariance, training shape treated fixed; normalized curves only abs(c)>3SE. Quadratic curve is descriptive fit of validation group amplitudes, not a correction or independent validation of that curve.").Write();
    file_output.Close(); std::cout << "Saved total waveform residual plots: " << output_file << std::endl;
}
