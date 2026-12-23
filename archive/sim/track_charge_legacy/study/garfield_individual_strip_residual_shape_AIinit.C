#include "../../../../analysis/sim/public/RootPlotUtils.h"
#include <TGraphErrors.h>
#include <TFitResultPtr.h>
#include <TPaveText.h>
#include <map>
#include <TF1.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <nlohmann/json.hpp>
#include <algorithm>
#include <array>
#include <iostream>

// 输入要求：单条研究ROOT含training_strip_residuals与strip_residuals，事件训练/验证互斥。
// 残差r_s=y_s-Acentral*Qinitial_source,s；积分电荷取同一条，电子等效尺度。
// minIntegralCharge>=0，单位为电子等效电荷；训练和验证采用相同下限，分组边界由筛选后的训练样本确定。
// 调用者保证筛选后各方向训练样本充足，12个验证组各至少有两个事件簇。
// selection=0全部条，1初始源电荷非零，2初始源电荷为零；后两项仅为MC诊断标签。
// amplitudeDegree当前使用2（二次斜入射对照）或5（保留已有五次结果）。
void garfield_individual_strip_residual_shape_AIinit(const char* input_file = "result/sim/microtpc/charge/track/strip/study/residual_integral/normal/tau50ns/dt25ns/individual_strip_residual.root",
                                                    const char* output_file = "result/sim/microtpc/charge/track/strip/study/residual_integral/normal/tau50ns/dt25ns/individual_strip_shape.root",
                                                    int selection = 0, int amplitude_degree = 5,
                                                    double min_integral_charge = 0.) {
    constexpr int kChargeGroups = 12;
    const int n_amplitude_parameters = amplitude_degree + 1;

    // ===== 1. 读取单条训练及验证数据，X/Y独立 =====
    TFile file_input(input_file, "READ");
    TTree* t_trees[]{file_input.Get<TTree>("training_strip_residuals"), file_input.Get<TTree>("strip_residuals")};
    auto* named_configuration = file_input.Get<TNamed>("configuration");
    if (file_input.IsZombie() || !t_trees[0] || !t_trees[1] || !named_configuration) throw std::runtime_error("Cannot read individual strip training/validation");
    const auto json_configuration = nlohmann::json::parse(named_configuration->GetTitle());
    struct StripSignal {
        int event_id = 0;
        double charge_ne = 0.;
        std::vector<double> vec_residual;
    };
    std::vector<StripSignal> vec_samples[2][2]; // 训练/验证，X/Y；每行是一条观测，不除事件条数。
    int excluded_negative[2][2]{};
    int excluded_below_minimum[2][2]{};
    int event_id = 0, axis = 0, category = 0;
    double integral_charge = 0.;
    std::vector<double>* vec_residual = nullptr;
    for (int i_split = 0; i_split < 2; ++i_split) {
        t_trees[i_split]->SetBranchAddress("event", &event_id); t_trees[i_split]->SetBranchAddress("direction", &axis);
        t_trees[i_split]->SetBranchAddress("category", &category); t_trees[i_split]->SetBranchAddress("integral_charge_equiv_ne", &integral_charge);
        t_trees[i_split]->SetBranchAddress("residual", &vec_residual);
        for (Long64_t i_entry = 0; i_entry < t_trees[i_split]->GetEntries(); ++i_entry) {
            if (t_trees[i_split]->GetEntry(i_entry) <= 0) throw std::runtime_error("Cannot read individual strip residual");
            if (selection != 0 && category != selection - 1) continue;
            if (integral_charge < 0.) ++excluded_negative[i_split][axis];
            if (integral_charge < min_integral_charge) { ++excluded_below_minimum[i_split][axis]; continue; }
            vec_samples[i_split][axis].push_back({event_id, integral_charge, *vec_residual});
        }
        t_trees[i_split]->ResetBranchAddresses(); delete vec_residual; vec_residual = nullptr;
    }

    // ===== 2. 训练每个采样点的条件均值，确定固定残差形状 =====
    TVectorD vec_shape[2], vec_mean_store[2];
    TVectorD* training_mean[]{&vec_mean_store[0], &vec_mean_store[1]};
    TMatrixD mat_coefficient_store[2];
    TMatrixD* mat_coefficients[]{&mat_coefficient_store[0], &mat_coefficient_store[1]};
    double amplitude_intercept[2]{}, amplitude_slope[2]{};
    std::array<double, kChargeGroups + 1> charge_edges[2];
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        const auto& vec_train = vec_samples[0][i_axis];
        const int n_samples = vec_train.front().vec_residual.size();
        TMatrixD mat_rows(vec_train.size(), n_samples);
        std::vector<double> vec_charge_values;
        for (size_t i_strip = 0; i_strip < vec_train.size(); ++i_strip) {
            vec_charge_values.push_back(vec_train[i_strip].charge_ne);
            for (int i_sample = 0; i_sample < n_samples; ++i_sample) mat_rows(i_strip, i_sample) = vec_train[i_strip].vec_residual[i_sample];
        }
        vec_mean_store[i_axis].ResizeTo(n_samples); vec_mean_store[i_axis] = SimAnalysis::Mean(mat_rows);
        if (!(vec_mean_store[i_axis].Norm2Sqr() > 0.)) throw std::runtime_error("Zero training residual shape");
        vec_shape[i_axis].ResizeTo(vec_mean_store[i_axis]); vec_shape[i_axis] = vec_mean_store[i_axis]; vec_shape[i_axis] *= 1. / std::sqrt(vec_shape[i_axis].Norm2Sqr());
        mat_coefficients[i_axis]->ResizeTo(n_samples, 2);
        const auto charge_range = std::minmax_element(vec_charge_values.begin(), vec_charge_values.end());
        for (int i_sample = 0; i_sample < n_samples; ++i_sample) {
            TVectorD vec_values = TMatrixDColumn_const(mat_rows, i_sample);
            TGraph g_fit(vec_train.size(), vec_charge_values.data(), vec_values.GetMatrixArray());
            TF1 f_line(Form("single_train_%d_%d", i_axis, i_sample), "pol1", *charge_range.first, *charge_range.second);
            TFitResultPtr fit_result = g_fit.Fit(&f_line, "QSN");
            if (int(fit_result) != 0) throw std::runtime_error("Single-strip conditional training failed");
            (*mat_coefficients[i_axis])(i_sample, 0) = f_line.GetParameter(0); (*mat_coefficients[i_axis])(i_sample, 1) = f_line.GetParameter(1);
            amplitude_intercept[i_axis] += vec_shape[i_axis](i_sample) * f_line.GetParameter(0); amplitude_slope[i_axis] += vec_shape[i_axis](i_sample) * f_line.GetParameter(1);
        }
        std::sort(vec_charge_values.begin(), vec_charge_values.end());
        for (int i_group = 0; i_group <= kChargeGroups; ++i_group) charge_edges[i_axis][i_group] = vec_charge_values[(vec_charge_values.size() - 1) * i_group / kChargeGroups];
    }

    // ===== 3. 用训练电荷边界对单条验证样本分组 =====
    std::vector<std::vector<double>> vec_groups[2][kChargeGroups];
    std::vector<int> group_events[2][kChargeGroups];
    std::vector<double> group_charge[2][kChargeGroups];
    int outside_count[2]{}, validation_count[2]{};
    double squared_residual[2][3]{};
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        for (const auto& vec_row : vec_samples[1][i_axis]) {
            ++validation_count[i_axis];
            for (size_t i_sample = 0; i_sample < vec_row.vec_residual.size(); ++i_sample) {
                const double fixed = vec_row.vec_residual[i_sample] - (*training_mean[i_axis])(i_sample);
                const double factorized = vec_row.vec_residual[i_sample] - vec_shape[i_axis](i_sample) * (amplitude_intercept[i_axis] + amplitude_slope[i_axis] * vec_row.charge_ne);
                const double linear = vec_row.vec_residual[i_sample] - (*mat_coefficients[i_axis])(i_sample, 0) - (*mat_coefficients[i_axis])(i_sample, 1) * vec_row.charge_ne;
                squared_residual[i_axis][0] += fixed * fixed; squared_residual[i_axis][1] += factorized * factorized; squared_residual[i_axis][2] += linear * linear;
            }
            int i_position = 0;
            while (i_position < static_cast<int>(charge_edges[i_axis].size()) && !(vec_row.charge_ne < charge_edges[i_axis][i_position]))
                ++i_position;
            const int i_group = i_position - 1;
            if (i_group < 0 || i_group >= kChargeGroups) { ++outside_count[i_axis]; continue; }
            vec_groups[i_axis][i_group].push_back(vec_row.vec_residual); group_events[i_axis][i_group].push_back(vec_row.event_id); group_charge[i_axis][i_group].push_back(vec_row.charge_ne);
        }
    }

    // ===== 4. 拟合各组幅度，检验归一化形状和峰位 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_output(output_file, "RECREATE");
    if (file_output.IsZombie()) throw std::runtime_error("Cannot create residual shape study");
    int group_id = 0, n_observations = 0, n_event_clusters = 0;
    bool is_normalization_valid = false;
    double charge_low = 0., charge_high = 0., charge_mean = 0., amplitude = 0., amplitude_error = 0.;
    double relative_shape_residual = 0., shape_correlation = 0., peak_time = 0., template_peak_time = 0.;
    TTree t_summary("shape_summary", "Validation charge-group mean m(t)=amplitude*s(t)+shape residual; train-only s");
    t_summary.Branch("direction", &axis); t_summary.Branch("group", &group_id); t_summary.Branch("strip_observations", &n_observations);
    t_summary.Branch("event_clusters", &n_event_clusters); t_summary.Branch("normalization_valid", &is_normalization_valid);
    t_summary.Branch("charge_low_ne", &charge_low); t_summary.Branch("charge_high_ne", &charge_high); t_summary.Branch("charge_mean_ne", &charge_mean);
    t_summary.Branch("amplitude", &amplitude); t_summary.Branch("amplitude_error", &amplitude_error);
    t_summary.Branch("relative_shape_residual", &relative_shape_residual); t_summary.Branch("shape_pearson", &shape_correlation);
    t_summary.Branch("extremum_time_ns", &peak_time); t_summary.Branch("template_extremum_time_ns", &template_peak_time);
    TTree t_grouped("group_mean_waveforms", "Validation group means; shape-normalization error includes amplitude covariance, training s treated fixed");
    std::vector<double> vec_times, vec_group_mean, vec_group_mean_error, vec_normalized, vec_normalized_error;
    t_grouped.Branch("normalization_valid", &is_normalization_valid);
    t_grouped.Branch("direction", &axis); t_grouped.Branch("group", &group_id); t_grouped.Branch("time_ns", &vec_times);
    t_grouped.Branch("mean", &vec_group_mean); t_grouped.Branch("mean_error", &vec_group_mean_error);
    t_grouped.Branch("normalized", &vec_normalized); t_grouped.Branch("normalized_error", &vec_normalized_error);
    TCanvas c_shapes("residual_shape_comparison", "Single-strip charge-group residuals and normalized shapes", 1800, 1100);
    c_shapes.Divide(2, 2);
    TCanvas c_trends("residual_shape_trends", "Shape residual and dominant extremum time", 1400, 900);
    c_trends.Divide(2, 2);
    TCanvas c_amplitude("amplitude_vs_integral_charge", "Single-strip integral charge versus residual waveform amplitude", 1400, 600);
    c_amplitude.Divide(2, 1);
    TTree t_amplitude_summary("amplitude_fit_summary", "Polynomial descriptive GLS fit to 12 validation group amplitudes; full event-cluster group covariance; training shape fixed");
    int n_amplitude_observations = 0, n_amplitude_event_clusters = 0, amplitude_fit_points = kChargeGroups, amplitude_fit_ndf = 0;
    double amplitude_fit_chi2 = 0.;
    TVectorD vec_amplitude_coefficient(n_amplitude_parameters), vec_amplitude_coefficient_error(n_amplitude_parameters);
    t_amplitude_summary.Branch("direction", &axis); t_amplitude_summary.Branch("validation_strip_observations", &n_amplitude_observations);
    t_amplitude_summary.Branch("validation_event_clusters", &n_amplitude_event_clusters);
    t_amplitude_summary.Branch("fit_points", &amplitude_fit_points); t_amplitude_summary.Branch("chi2", &amplitude_fit_chi2); t_amplitude_summary.Branch("ndf", &amplitude_fit_ndf);
    t_amplitude_summary.Branch("coefficient", vec_amplitude_coefficient.GetMatrixArray(), Form("coefficient[%d]/D", n_amplitude_parameters));
    t_amplitude_summary.Branch("coefficient_cluster_error", vec_amplitude_coefficient_error.GetMatrixArray(), Form("coefficient_cluster_error[%d]/D", n_amplitude_parameters));
    const int group_colors[]{kAzure + 2, kBlue + 1, kCyan + 2, kTeal + 3, kGreen + 2, kSpring + 5,
                       kOrange - 3, kOrange + 7, kRed + 1, kPink + 7, kMagenta + 1, kViolet + 2};
    for (axis = 0; axis < 2; ++axis) {
        const int n_samples = vec_shape[axis].GetNrows();
        vec_times.resize(n_samples);
        for (int i_sample = 0; i_sample < n_samples; ++i_sample) vec_times[i_sample] = i_sample * json_configuration.at("electronics").at("sampleInterval").get<double>();
        int i_template_peak = 0;
        for (int i_sample = 1; i_sample < n_samples; ++i_sample) if (std::abs(vec_shape[axis](i_sample)) > std::abs(vec_shape[axis](i_template_peak))) i_template_peak = i_sample;
        template_peak_time = vec_times[i_template_peak];
        TGraphErrors g_mean_groups[kChargeGroups], g_normalized_groups[kChargeGroups];
        bool is_normalized_shown[kChargeGroups]{};
        std::vector<double> vec_charges, vec_amplitudes, vec_amplitude_errors, vec_shape_residuals, vec_peaks;
        double mean_low = 0., mean_high = 0., shape_low = 0., shape_high = std::max(0., vec_shape[axis](i_template_peak));
        shape_low = std::min(0., vec_shape[axis](i_template_peak));
        for (group_id = 0; group_id < kChargeGroups; ++group_id) {
            n_observations = vec_groups[axis][group_id].size();
            if (n_observations < 2) throw std::runtime_error("Fewer than two validation strip observations in charge group");
            TMatrixD mat_rows(n_observations, n_samples);
            for (int i_obs = 0; i_obs < n_observations; ++i_obs)
                for (int i_sample = 0; i_sample < n_samples; ++i_sample) mat_rows(i_obs, i_sample) = vec_groups[axis][group_id][i_obs][i_sample];
            const TVectorD vec_mean = SimAnalysis::Mean(mat_rows);
            // 同一事件内的多条信号相关，组均值协方差按事件聚类估计。
            std::map<int, std::vector<double>> scores_by_event;
            for (int i_obs = 0; i_obs < n_observations; ++i_obs) {
                auto& vec_score = scores_by_event[group_events[axis][group_id][i_obs]];
                if (vec_score.empty()) vec_score.resize(n_samples);
                for (int i_sample = 0; i_sample < n_samples; ++i_sample) vec_score[i_sample] += mat_rows(i_obs, i_sample) - vec_mean(i_sample);
            }
            n_event_clusters = scores_by_event.size();
            if (n_event_clusters < 2) throw std::runtime_error("Fewer than two event clusters in group");
            TMatrixD mat_v_mean(n_samples, n_samples);
            for (const auto& map_entry : scores_by_event) mat_v_mean.Rank1Update(TVectorD(n_samples, map_entry.second.data()), 1.);
            mat_v_mean *= double(n_event_clusters) / (n_event_clusters - 1) / (double(n_observations) * n_observations);
            const TVectorD vec_covariance_shape = mat_v_mean * vec_shape[axis];
            amplitude = vec_shape[axis] * vec_mean;
            const double amplitude_variance = vec_shape[axis] * vec_covariance_shape;
            amplitude_error = std::sqrt(std::max(0., amplitude_variance));
            is_normalization_valid = std::abs(amplitude) > 3. * amplitude_error && std::isfinite(amplitude_error);
            is_normalized_shown[group_id] = is_normalization_valid;
            double orthogonal_square = 0.;
            int i_peak = 0;
            vec_group_mean.resize(n_samples); vec_group_mean_error.resize(n_samples); vec_normalized.resize(n_samples); vec_normalized_error.resize(n_samples);
            for (int i_sample = 0; i_sample < n_samples; ++i_sample) {
                const double residual_value = vec_mean(i_sample) - amplitude * vec_shape[axis](i_sample); orthogonal_square += residual_value * residual_value;
                if (std::abs(vec_mean(i_sample)) > std::abs(vec_mean(i_peak))) i_peak = i_sample;
                vec_group_mean[i_sample] = vec_mean(i_sample); vec_group_mean_error[i_sample] = std::sqrt(std::max(0., mat_v_mean(i_sample, i_sample)));
                vec_normalized[i_sample] = amplitude != 0. ? vec_mean(i_sample) / amplitude : std::numeric_limits<double>::quiet_NaN();
                // 比值误差传播含均值与拟合幅度的协方差；训练模板不确定度未计入。
                const double variance = mat_v_mean(i_sample, i_sample) - 2. * vec_normalized[i_sample] * vec_covariance_shape(i_sample) + vec_normalized[i_sample] * vec_normalized[i_sample] * amplitude_variance;
                vec_normalized_error[i_sample] = amplitude != 0. ? std::sqrt(std::max(0., variance)) / std::abs(amplitude) : std::numeric_limits<double>::quiet_NaN();
                mean_low = std::min(mean_low, vec_mean(i_sample) - vec_group_mean_error[i_sample]); mean_high = std::max(mean_high, vec_mean(i_sample) + vec_group_mean_error[i_sample]);
                if (is_normalization_valid) { shape_low = std::min(shape_low, vec_normalized[i_sample] - vec_normalized_error[i_sample]); shape_high = std::max(shape_high, vec_normalized[i_sample] + vec_normalized_error[i_sample]); }
            }
            relative_shape_residual = std::sqrt(orthogonal_square / vec_mean.Norm2Sqr());
            TGraph g_correlation(n_samples, vec_shape[axis].GetMatrixArray(), vec_mean.GetMatrixArray());
            shape_correlation = g_correlation.GetCorrelationFactor(); peak_time = vec_times[i_peak];
            charge_low = charge_edges[axis][group_id]; charge_high = charge_edges[axis][group_id + 1]; charge_mean = 0.;
            for (double value : group_charge[axis][group_id]) charge_mean += value / n_observations;
            t_summary.Fill(); t_grouped.Fill();
            g_mean_groups[group_id] = TGraphErrors(n_samples, vec_times.data(), vec_group_mean.data(), nullptr, vec_group_mean_error.data());
            g_normalized_groups[group_id] = TGraphErrors(n_samples, vec_times.data(), vec_normalized.data(), nullptr, vec_normalized_error.data());
            vec_charges.push_back(charge_mean); vec_amplitudes.push_back(amplitude); vec_amplitude_errors.push_back(amplitude_error);
            vec_shape_residuals.push_back(relative_shape_residual); vec_peaks.push_back(peak_time);
            std::cout << "Shape " << "XY"[axis] << " group=" << group_id << " N=" << n_observations << " Q=" << charge_mean
                      << " relative residual=" << relative_shape_residual << " correlation=" << shape_correlation << " peak=" << peak_time << std::endl;
        }
        for (int i_panel = 0; i_panel < 2; ++i_panel) {
            c_shapes.cd(axis * 2 + i_panel + 1);
            const double value_low = i_panel == 0 ? mean_low : shape_low, value_high = i_panel == 0 ? mean_high : shape_high;
            TH1D h_frame(Form("shape_frame_%d_%d", axis, i_panel),
                       Form("%c %s;Sample time [ns];%s", 'X' + axis, i_panel == 0 ? "Group mean residual" : "Normalized residual (|c| > 3 SE)",
                            i_panel == 0 ? "Amplitude / strip" : "Unit-L2 shape"),
                       n_samples, vec_times.front() - .5 * json_configuration.at("electronics").at("sampleInterval").get<double>(), vec_times.back() + .5 * json_configuration.at("electronics").at("sampleInterval").get<double>());
            h_frame.SetDirectory(nullptr); h_frame.SetStats(false); h_frame.SetLineColor(kGray + 1); h_frame.SetMinimum(value_low - .12 * (value_high - value_low)); h_frame.SetMaximum(value_high + .25 * (value_high - value_low));
            h_frame.DrawCopy("HIST");
            TLegend legend_curves(.54, .48, .90, .89); legend_curves.SetBorderSize(0); legend_curves.SetTextSize(.025);
            for (int i_group = 0; i_group < kChargeGroups; ++i_group) {
                if (i_panel == 1 && !is_normalized_shown[i_group]) continue;
                auto& g_group = i_panel == 0 ? g_mean_groups[i_group] : g_normalized_groups[i_group];
                g_group.SetName(Form("group_%d_%d_%d", axis, i_panel, i_group)); g_group.SetLineColor(group_colors[i_group]); g_group.SetMarkerColor(group_colors[i_group]);
                g_group.SetMarkerStyle(20); g_group.SetMarkerSize(.35); g_group.SetLineWidth(2); g_group.SetLineStyle(i_group < kChargeGroups / 2 ? 1 : 2);
                auto* shown_object = g_group.DrawClone("LP SAME");
                legend_curves.AddEntry(shown_object, Form("Q %.0f-%.0f e", charge_edges[axis][i_group], charge_edges[axis][i_group + 1]), "l");
            }
            if (i_panel == 1) {
                TGraph g_reference(n_samples, vec_times.data(), vec_shape[axis].GetMatrixArray());
                g_reference.SetName(Form("training_shape_%c", 'X' + axis)); g_reference.SetLineColor(kBlack); g_reference.SetLineStyle(2); g_reference.SetLineWidth(3);
                auto* shown_object = g_reference.DrawClone("L SAME"); legend_curves.AddEntry(shown_object, "Training shape", "l");
            }
            legend_curves.DrawClone();
        }
        // 用当前12个验证组均值作描述性多项式拟合，不再视为独立验证的训练模型。
        // 不同电荷组可能含同一事件的不同条，保留组间的事件聚类协方差。
        std::map<int, TVectorD> scores_by_amplitude;
        n_amplitude_observations = 0;
        for (int i_group = 0; i_group < kChargeGroups; ++i_group) {
            const auto& mat_rows = vec_groups[axis][i_group]; n_amplitude_observations += mat_rows.size();
            std::map<int, double> group_scores;
            for (size_t i_obs = 0; i_obs < mat_rows.size(); ++i_obs) {
                double value = 0.;
                for (int i_sample = 0; i_sample < n_samples; ++i_sample) value += vec_shape[axis](i_sample) * mat_rows[i_obs][i_sample];
                group_scores[group_events[axis][i_group][i_obs]] += (value - vec_amplitudes[i_group]) / mat_rows.size();
            }
            const double correction = std::sqrt(double(group_scores.size()) / (group_scores.size() - 1));
            for (const auto& map_entry : group_scores) {
                auto insert_result = scores_by_amplitude.emplace(map_entry.first, TVectorD(kChargeGroups));
                insert_result.first->second(i_group) = correction * map_entry.second;
            }
        }
        n_amplitude_event_clusters = scores_by_amplitude.size();
        TMatrixD mat_v_amplitude(kChargeGroups, kChargeGroups); // 12个组均值幅度的协方差，包含跨组事件相关。
        for (const auto& map_entry : scores_by_amplitude) mat_v_amplitude.Rank1Update(map_entry.second, 1.);
        const double amplitude_charge_scale = vec_charges.back(); // 以当前电荷组范围缩放，避免低电荷对照的高次幂病态。
        TMatrixD mat_design(kChargeGroups, n_amplitude_parameters); TVectorD vec_grouped_amplitude(kChargeGroups);
        for (int i_group = 0; i_group < kChargeGroups; ++i_group) {
            mat_design(i_group, 0) = 1.; vec_grouped_amplitude(i_group) = vec_amplitudes[i_group];
            for (int i_power = 1; i_power < n_amplitude_parameters; ++i_power) mat_design(i_group, i_power) = mat_design(i_group, i_power - 1) * (vec_charges[i_group] / amplitude_charge_scale);
        }
        const auto amplitude_fit = SimAnalysis::FitGLS(mat_design, mat_v_amplitude, vec_grouped_amplitude);
        if (!SimAnalysis::Finite(amplitude_fit.charge)) throw std::runtime_error("Grouped polynomial fit failed");
        TMatrixD mat_v_coefficient(amplitude_fit.Vcharge);
        for (int i_power = 0; i_power < n_amplitude_parameters; ++i_power) {
            vec_amplitude_coefficient[i_power] = amplitude_fit.charge(i_power) / std::pow(amplitude_charge_scale, i_power);
            for (int i_col = 0; i_col < n_amplitude_parameters; ++i_col) mat_v_coefficient(i_power, i_col) /= std::pow(amplitude_charge_scale, i_power + i_col);
            vec_amplitude_coefficient_error[i_power] = std::sqrt(std::max(0., mat_v_coefficient(i_power, i_power)));
        }
        amplitude_fit_chi2 = amplitude_fit.chi2; amplitude_fit_ndf = amplitude_fit.degreesOfFreedom;
        TParameter<double>(Form("amplitude_charge_scale_%c", 'X' + axis), amplitude_charge_scale).Write();
        mat_v_amplitude.Write(Form("group_amplitude_covariance_%c", 'X' + axis));
        mat_v_coefficient.Write(Form("amplitude_fit_covariance_%c", 'X' + axis)); t_amplitude_summary.Fill();
        TF1 f_amplitude(Form("amplitude_fit_%c", 'X' + axis), Form("pol%d", amplitude_degree), vec_charges.front(), vec_charges.back());
        f_amplitude.SetParameters(vec_amplitude_coefficient.GetMatrixArray());
        for (int i_power = 0; i_power < n_amplitude_parameters; ++i_power) f_amplitude.SetParError(i_power, vec_amplitude_coefficient_error[i_power]);
        c_amplitude.cd(axis + 1);
        TGraphErrors g_amplitude(kChargeGroups, vec_charges.data(), vec_amplitudes.data(), nullptr, vec_amplitude_errors.data());
        g_amplitude.SetName(Form("amplitude_groups_%c", 'X' + axis)); g_amplitude.SetMarkerStyle(20); g_amplitude.SetMarkerSize(.9);
        g_amplitude.SetTitle(Form("%c residual waveform amplitude;Same-strip integral charge Q [electron equivalent];Projection amplitude c", 'X' + axis));
        double amplitude_low = 0., amplitude_high = 0.;
        for (size_t i_point = 0; i_point < vec_amplitudes.size(); ++i_point) {
            amplitude_low = std::min(amplitude_low, vec_amplitudes[i_point] - vec_amplitude_errors[i_point]);
            amplitude_high = std::max(amplitude_high, vec_amplitudes[i_point] + vec_amplitude_errors[i_point]);
            amplitude_low = std::min(amplitude_low, f_amplitude.Eval(vec_charges[i_point]));
            amplitude_high = std::max(amplitude_high, f_amplitude.Eval(vec_charges[i_point]));
        }
        for (int i_sample = 0; i_sample <= 100; ++i_sample) {
            const double charge_value = vec_charges.front() + (vec_charges.back() - vec_charges.front()) * i_sample / 100.;
            amplitude_low = std::min(amplitude_low, f_amplitude.Eval(charge_value)); amplitude_high = std::max(amplitude_high, f_amplitude.Eval(charge_value));
        }
        const double amplitude_range = amplitude_high - amplitude_low;
        g_amplitude.SetMinimum(amplitude_low - .1 * amplitude_range); g_amplitude.SetMaximum(amplitude_high + 1.0 * amplitude_range);
        g_amplitude.DrawClone("AP");
        f_amplitude.SetLineColor(kRed + 1); f_amplitude.SetLineWidth(2); f_amplitude.DrawClone("SAME");
        TPaveText pave_label(.13, .64, .78, .89, "NDC"); pave_label.SetFillColor(kWhite); pave_label.SetBorderSize(0); pave_label.SetTextAlign(12); pave_label.SetTextSize(.025);
        pave_label.AddText(Form("12-group fit: c = #Sigma_{k=0}^{%d} a_{k} Q^{k}", amplitude_degree));
        for (int i_power = 0; i_power < n_amplitude_parameters; ++i_power) pave_label.AddText(Form("a_{%d} = %.4g #pm %.2g", i_power, vec_amplitude_coefficient[i_power], vec_amplitude_coefficient_error[i_power]));
        pave_label.AddText(Form("#chi^{2}/ndf = %.2f / %d", amplitude_fit_chi2, amplitude_fit_ndf));
        pave_label.DrawClone();
        TLegend legend_amplitude(.14, .54, .73, .64); legend_amplitude.SetBorderSize(0); legend_amplitude.SetTextSize(.03);
        legend_amplitude.AddEntry(Form("amplitude_groups_%c", 'X' + axis), "12 charge-group means", "p");
        legend_amplitude.AddEntry(Form("amplitude_fit_%c", 'X' + axis), Form("Degree-%d group-mean fit", amplitude_degree), "l"); legend_amplitude.DrawClone();
        for (int i_metric = 1; i_metric < 3; ++i_metric) {
            c_trends.cd(axis * 2 + i_metric);
            const auto& vec_values = i_metric == 1 ? vec_shape_residuals : vec_peaks;
            TGraph g_metric(kChargeGroups, vec_charges.data(), vec_values.data()); g_metric.SetName(Form("shape_metric_%d_%d", axis, i_metric)); g_metric.SetMarkerStyle(20);
            g_metric.SetTitle(Form("%c %s;Mean same-strip integral charge [electron equivalent];%s", 'X' + axis,
                i_metric == 1 ? "Relative shape residual" : "Sampled dominant extremum", i_metric == 1 ? "||m-cs|| / ||m||" : "Dominant extremum time [ns]"));
            g_metric.DrawClone("AP");
        }
        vec_shape[axis].Write(Form("training_shape_%c", 'X' + axis));
        training_mean[axis]->Write(Form("training_mean_%c", 'X' + axis));
        mat_coefficients[axis]->Write(Form("conditional_coefficients_%c", 'X' + axis));
        TParameter<double>(Form("amplitude_intercept_%c", 'X' + axis), amplitude_intercept[axis]).Write();
        TParameter<double>(Form("amplitude_slope_%c", 'X' + axis), amplitude_slope[axis]).Write();
        TParameter<int>(Form("outside_charge_range_%c", 'X' + axis), outside_count[axis]).Write();
    }

    // ===== 5. 全部验证事件比较三种模型的波形RMSE =====
    TTree t_model_summary("shape_model_summary", "Waveform RMS over all validation strip observations and sample points, amplitude");
    int model_id = 0, n_count_events = 0;
    double waveform_rmse = 0.;
    t_model_summary.Branch("direction", &axis); t_model_summary.Branch("model", &model_id);
    t_model_summary.Branch("strip_observations", &n_count_events); t_model_summary.Branch("waveform_rmse", &waveform_rmse);
    for (axis = 0; axis < 2; ++axis)
        for (model_id = 0; model_id < 3; ++model_id) {
            n_count_events = validation_count[axis];
            waveform_rmse = std::sqrt(squared_residual[axis][model_id] / (n_count_events * vec_shape[axis].GetNrows())); t_model_summary.Fill();
        }
    TParameter<int>("charge_groups", kChargeGroups).Write();
    TParameter<int>("amplitude_fit_degree", amplitude_degree).Write();
    TParameter<int>("selection", selection).Write();
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        TParameter<int>(Form("excluded_negative_train_%c", 'X' + i_axis), excluded_negative[0][i_axis]).Write();
        TParameter<int>(Form("excluded_negative_validation_%c", 'X' + i_axis), excluded_negative[1][i_axis]).Write();
        TParameter<int>(Form("excluded_below_qmin_train_%c", 'X' + i_axis), excluded_below_minimum[0][i_axis]).Write();
        TParameter<int>(Form("excluded_below_qmin_validation_%c", 'X' + i_axis), excluded_below_minimum[1][i_axis]).Write();
        TParameter<int>(Form("selected_train_strips_%c", 'X' + i_axis), vec_samples[0][i_axis].size()).Write();
        TParameter<int>(Form("selected_validation_strips_%c", 'X' + i_axis), vec_samples[1][i_axis].size()).Write();
    }
    TParameter<double>("minimum_integral_charge_ne", min_integral_charge).Write();
    TNamed("charge_selection", Form("integral_charge_equiv_ne >= %.17g in training and validation; charge bins and training shape recomputed after selection", min_integral_charge)).Write();
    t_summary.Write(); t_grouped.Write(); t_model_summary.Write(); c_shapes.Write(); c_trends.Write(); t_amplitude_summary.Write(); c_amplitude.Write();
    TNamed("amplitude_fit_definition", "Descriptive polynomial GLS fit to the 12 displayed validation group amplitude means, not a train-only correction model. Full group amplitude covariance is estimated from shared event clusters and matches plotted diagonal errors. Internal basis (Q/Qscale)^k, Qscale=largest group mean charge; saved coefficients/covariance in raw Q powers. Group-mean Q treated fixed, training shape uncertainty excluded. Curve shown only between group-mean Q endpoints. Existing waveform RMSE comparison still uses original train-only linear waveform models; no polynomial correction applied.").Write();
    TNamed("source_file", input_file).Write(); TNamed("configuration", named_configuration->GetTitle()).Write();
    TNamed("definition", "Single-strip residual and same-strip Qint, no event strip-count division. Train-only mean s=mu/||mu|| and per-sample OLS; charge edges=12 train-quantile groups; selection 0 all,1 positive initial-source,2 zero initial-source. Validation group m; c=s dot m; normalized=m/c displayed only abs(c)>3 cluster-SE. Event-cluster mean covariance; normalization propagation includes c covariance; training s uncertainty excluded. Dominant extremum uses absolute amplitude and sample grid. Relative shape residual is descriptive, not a significance test. All-strip waveform RMSE models 0 fixed,1 s*(alpha+beta*Qint),2 per-sample OLS. These are diagnostic residual models; no charge reconstruction correction applied. Zero-source r=y makes charge correlation algebraic.").Write();
    file_output.Close();
    std::cout << "Saved waveform residual shape study: " << output_file << std::endl;
}
