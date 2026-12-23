#include "../../../../analysis/sim/public/RootPlotUtils.h"
#include <TGraphErrors.h>
#include <TF1.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <nlohmann/json.hpp>
#include <algorithm>
#include <array>
#include <iostream>

// 输入要求：residual_integral_correction研究ROOT，events只含独立验证样本。
// 含训练残差均值、逐采样点OLS系数、积分标定和source_file；源文件保留训练标记。
// 每条平均残差为(y-A*QMC)/n_strips，不假设有逐条MC真值。X/Y分别处理。
void garfield_strip_residual_shape_AIinit(const char* input_file = "result/sim/microtpc/charge/track/strip/study/residual_integral/normal/tau50ns/dt25ns/residual_integral_correction.root",
                                         const char* output_file = "result/sim/microtpc/charge/track/strip/study/residual_integral/normal/tau50ns/dt25ns/residual_shape.root") {
    // ===== 1. 读取已训练的波形形状及幅度模型 =====
    TFile file_input(input_file, "READ");
    auto* t_events = file_input.Get<TTree>("events");
    auto* named_configuration = file_input.Get<TNamed>("configuration");
    auto* named_source_file = file_input.Get<TNamed>("source_file");
    if (file_input.IsZombie() || !t_events || !named_configuration || !named_source_file)
        throw std::runtime_error("Cannot read waveform residual study");
    const auto config = nlohmann::json::parse(named_configuration->GetTitle());
    TVectorD vec_shape[2];
    double amplitude_intercept[2]{}, amplitude_slope[2]{};
    TMatrixD* mat_coefficients[2]{};
    TVectorD* vec_training_mean[2]{};
    for (int d = 0; d < 2; ++d) {
        vec_training_mean[d] = file_input.Get<TVectorD>(Form("training_residual_mean_per_strip_%c", 'X' + d));
        mat_coefficients[d] = file_input.Get<TMatrixD>(Form("conditional_mean_coefficients_%c", 'X' + d));
        if (!vec_training_mean[d] || !mat_coefficients[d] || !(vec_training_mean[d]->Norm2Sqr() > 0.))
            throw std::runtime_error("Missing or zero training shape");
        vec_shape[d].ResizeTo(*vec_training_mean[d]); vec_shape[d] = *vec_training_mean[d];
        vec_shape[d] *= 1. / std::sqrt(vec_shape[d].Norm2Sqr());
        // s归一化为sum_j s_j^2=1；投影OLS等价于对训练事件的<s,r/n>拟合a+b*Qint。
        for (int j = 0; j < vec_shape[d].GetNrows(); ++j) {
            amplitude_intercept[d] += vec_shape[d](j) * (*mat_coefficients[d])(j, 0);
            amplitude_slope[d] += vec_shape[d](j) * (*mat_coefficients[d])(j, 1);
        }
    }

    // ===== 2. 只用训练样本确定六个电荷组的边界 =====
    TFile file_source(named_source_file->GetTitle(), "READ");
    auto* t_waves = file_source.Get<TTree>("waveforms");
    if (file_source.IsZombie() || !t_waves) throw std::runtime_error("Cannot read training observations");
    int direction = 0;
    bool is_calibration = false;
    std::vector<double>* vec_observed = nullptr;
    t_waves->SetBranchAddress("direction", &direction); t_waves->SetBranchAddress("calibration", &is_calibration);
    t_waves->SetBranchAddress("observed", &vec_observed);
    std::vector<double> vec_training_charge[2];
    for (Long64_t i = 0; i < t_waves->GetEntries(); ++i) {
        if (t_waves->GetEntry(i) <= 0) throw std::runtime_error("Cannot read training waveform");
        if (!is_calibration) continue;
        double integral = 0.;
        for (double value : *vec_observed) integral += config.at("electronics").at("sampleInterval").get<double>() * value;
        vec_training_charge[direction].push_back(integral * file_input.Get<TParameter<double>>(Form("integral_gain_%c", 'X' + direction))->GetVal());
    }
    t_waves->ResetBranchAddresses(); delete vec_observed;
    std::array<double, 7> edges_by_axis[2];
    for (int d = 0; d < 2; ++d) {
        std::sort(vec_training_charge[d].begin(), vec_training_charge[d].end());
        for (int b = 0; b <= 6; ++b) edges_by_axis[d][b] = vec_training_charge[d][(vec_training_charge[d].size() - 1) * b / 6];
    }

    // ===== 3. 验证样本按电荷分组，保留完整波形协方差 =====
    double integral_charge_ne = 0.;
    std::vector<double>* vec_residual = nullptr;
    t_events->SetBranchAddress("direction", &direction); t_events->SetBranchAddress("integral_charge_ne", &integral_charge_ne);
    t_events->SetBranchAddress("residual_per_strip_waveform", &vec_residual);
    std::vector<std::vector<double>> vec_groups_by_axis[2][6];
    std::vector<double> vec_group_charge[2][6];
    int outside_count[2]{}, n_validation[2]{};
    double squared_residual[2][3]{}; // 固定均值、固定形状幅度模型、逐采样点线性模型。
    for (Long64_t i = 0; i < t_events->GetEntries(); ++i) {
        if (t_events->GetEntry(i) <= 0) throw std::runtime_error("Cannot read validation residual");
        ++n_validation[direction];
        for (size_t j = 0; j < vec_residual->size(); ++j) {
            const double raw = vec_residual->at(j);
            const double fixed = raw - (*vec_training_mean[direction])(j);
            const double factorized = raw - vec_shape[direction](j) * (amplitude_intercept[direction] + amplitude_slope[direction] * integral_charge_ne);
            const double linear = raw - (*mat_coefficients[direction])(j, 0) - (*mat_coefficients[direction])(j, 1) * integral_charge_ne;
            squared_residual[direction][0] += fixed * fixed;
            squared_residual[direction][1] += factorized * factorized;
            squared_residual[direction][2] += linear * linear;
        }
        int position = 0;
        while (position < static_cast<int>(edges_by_axis[direction].size()) && !(integral_charge_ne < edges_by_axis[direction][position]))
            ++position;
        const int i_group = position - 1;
        if (i_group < 0 || i_group >= 6) { ++outside_count[direction]; continue; }
        vec_groups_by_axis[direction][i_group].push_back(*vec_residual); vec_group_charge[direction][i_group].push_back(integral_charge_ne);
    }
    t_events->ResetBranchAddresses(); delete vec_residual;

    // ===== 4. 拟合各组幅度，检验归一化形状和峰位 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_output(output_file, "RECREATE");
    if (file_output.IsZombie()) throw std::runtime_error("Cannot create residual shape study");
    int i_group = 0, n_group_events = 0;
    double charge_low = 0., charge_high = 0., charge_mean = 0., amplitude = 0., amplitude_error = 0.;
    double relative_shape_residual = 0., shape_correlation = 0., peak_time = 0., template_peak_time = 0.;
    TTree t_summary("shape_summary", "Validation charge-group mean m(t)=amplitude*s(t)+shape residual; train-only s");
    t_summary.Branch("direction", &direction); t_summary.Branch("group", &i_group); t_summary.Branch("events", &n_group_events);
    t_summary.Branch("charge_low_ne", &charge_low); t_summary.Branch("charge_high_ne", &charge_high); t_summary.Branch("charge_mean_ne", &charge_mean);
    t_summary.Branch("amplitude", &amplitude); t_summary.Branch("amplitude_error", &amplitude_error);
    t_summary.Branch("relative_shape_residual", &relative_shape_residual); t_summary.Branch("shape_pearson", &shape_correlation);
    t_summary.Branch("peak_time_ns", &peak_time); t_summary.Branch("template_peak_time_ns", &template_peak_time);
    TTree t_grouped("group_mean_waveforms", "Validation group means; shape-normalization error includes amplitude covariance, training s treated fixed");
    std::vector<double> vec_times, vec_group_mean, vec_group_mean_error, vec_normalized, vec_normalized_error;
    t_grouped.Branch("direction", &direction); t_grouped.Branch("group", &i_group); t_grouped.Branch("time_ns", &vec_times);
    t_grouped.Branch("mean", &vec_group_mean); t_grouped.Branch("mean_error", &vec_group_mean_error);
    t_grouped.Branch("normalized", &vec_normalized); t_grouped.Branch("normalized_error", &vec_normalized_error);
    TCanvas c_shapes("residual_shape_comparison", "Charge-group mean residuals and normalized shapes", 1400, 900);
    c_shapes.Divide(2, 2);
    TCanvas c_trends("residual_shape_trends", "Amplitude, shape residual and peak time", 1650, 900);
    c_trends.Divide(3, 2);
    const int colors[]{kBlue + 1, kCyan + 2, kGreen + 2, kOrange + 7, kRed + 1, kMagenta + 1};
    for (direction = 0; direction < 2; ++direction) {
        const int n_samples = vec_shape[direction].GetNrows();
        vec_times.resize(n_samples);
        for (int j = 0; j < n_samples; ++j) vec_times[j] = j * config.at("electronics").at("sampleInterval").get<double>();
        int template_peak = 0;
        for (int j = 1; j < n_samples; ++j) if (vec_shape[direction](j) > vec_shape[direction](template_peak)) template_peak = j;
        template_peak_time = vec_times[template_peak];
        TGraphErrors g_means[6], g_normalized[6];
        std::vector<double> vec_charges, vec_amplitudes, vec_amplitude_errors, vec_shape_residuals, vec_peaks;
        double min_mean = 0., max_mean = 0., min_shape = 0., max_shape = vec_shape[direction](template_peak);
        for (i_group = 0; i_group < 6; ++i_group) {
            n_group_events = vec_groups_by_axis[direction][i_group].size();
            if (n_group_events < 2) throw std::runtime_error("Fewer than two validation events in charge group");
            TMatrixD mat_rows(n_group_events, n_samples);
            for (int i = 0; i < n_group_events; ++i)
                for (int j = 0; j < n_samples; ++j) mat_rows(i, j) = vec_groups_by_axis[direction][i_group][i][j];
            const TVectorD vec_mean = SimAnalysis::Mean(mat_rows);
            const TMatrixD mat_covariance = SimAnalysis::Covariance(mat_rows);
            const TVectorD vec_covariance_shape = mat_covariance * vec_shape[direction];
            amplitude = vec_shape[direction] * vec_mean;
            const double amplitude_variance = vec_shape[direction] * vec_covariance_shape / n_group_events;
            amplitude_error = std::sqrt(std::max(0., amplitude_variance));
            if (!(std::abs(amplitude) > 0.)) throw std::runtime_error("Zero mean-waveform projection amplitude");
            double orthogonal_square = 0.;
            int peak = 0;
            vec_group_mean.resize(n_samples); vec_group_mean_error.resize(n_samples); vec_normalized.resize(n_samples); vec_normalized_error.resize(n_samples);
            for (int j = 0; j < n_samples; ++j) {
                const double res = vec_mean(j) - amplitude * vec_shape[direction](j); orthogonal_square += res * res;
                if (vec_mean(j) > vec_mean(peak)) peak = j;
                vec_group_mean[j] = vec_mean(j); vec_group_mean_error[j] = std::sqrt(std::max(0., mat_covariance(j, j) / n_group_events));
                vec_normalized[j] = vec_mean(j) / amplitude;
                // 比值误差传播含均值与拟合幅度的协方差；训练模板不确定度未计入。
                const double variance = (mat_covariance(j, j) - 2. * vec_normalized[j] * vec_covariance_shape(j) + vec_normalized[j] * vec_normalized[j] * n_group_events * amplitude_variance) / n_group_events;
                vec_normalized_error[j] = std::sqrt(std::max(0., variance)) / std::abs(amplitude);
                min_mean = std::min(min_mean, vec_mean(j) - vec_group_mean_error[j]); max_mean = std::max(max_mean, vec_mean(j) + vec_group_mean_error[j]);
                min_shape = std::min(min_shape, vec_normalized[j] - vec_normalized_error[j]); max_shape = std::max(max_shape, vec_normalized[j] + vec_normalized_error[j]);
            }
            relative_shape_residual = std::sqrt(orthogonal_square / vec_mean.Norm2Sqr());
            TGraph g_correlation(n_samples, vec_shape[direction].GetMatrixArray(), vec_mean.GetMatrixArray());
            shape_correlation = g_correlation.GetCorrelationFactor(); peak_time = vec_times[peak];
            charge_low = edges_by_axis[direction][i_group]; charge_high = edges_by_axis[direction][i_group + 1]; charge_mean = 0.;
            for (double value : vec_group_charge[direction][i_group]) charge_mean += value / n_group_events;
            t_summary.Fill(); t_grouped.Fill();
            g_means[i_group] = TGraphErrors(n_samples, vec_times.data(), vec_group_mean.data(), nullptr, vec_group_mean_error.data());
            g_normalized[i_group] = TGraphErrors(n_samples, vec_times.data(), vec_normalized.data(), nullptr, vec_normalized_error.data());
            vec_charges.push_back(charge_mean); vec_amplitudes.push_back(amplitude); vec_amplitude_errors.push_back(amplitude_error);
            vec_shape_residuals.push_back(relative_shape_residual); vec_peaks.push_back(peak_time);
            std::cout << "Shape " << "XY"[direction] << " group=" << i_group << " N=" << n_group_events << " Q=" << charge_mean
                      << " relative residual=" << relative_shape_residual << " correlation=" << shape_correlation << " peak=" << peak_time << std::endl;
        }
        for (int i_panel = 0; i_panel < 2; ++i_panel) {
            c_shapes.cd(direction * 2 + i_panel + 1);
            const double value_low = i_panel == 0 ? min_mean : min_shape, value_high = i_panel == 0 ? max_mean : max_shape;
            TH1D h_frame(Form("shape_frame_%d_%d", direction, i_panel),
                       Form("%c %s;Sample time [ns];%s", 'X' + direction, i_panel == 0 ? "Group mean residual" : "Normalized group residual",
                            i_panel == 0 ? "Amplitude / strip" : "Unit-L2 shape"),
                       n_samples, vec_times.front() - .5 * config.at("electronics").at("sampleInterval").get<double>(), vec_times.back() + .5 * config.at("electronics").at("sampleInterval").get<double>());
            h_frame.SetDirectory(nullptr); h_frame.SetStats(false); h_frame.SetLineColor(kGray + 1); h_frame.SetMinimum(value_low - .12 * (value_high - value_low)); h_frame.SetMaximum(value_high + .25 * (value_high - value_low));
            h_frame.DrawCopy("HIST");
            TLegend legend_curves(.53, .51, .89, .89); legend_curves.SetBorderSize(0); legend_curves.SetTextSize(.028);
            for (int i_bin = 0; i_bin < 6; ++i_bin) {
                auto& g_group = i_panel == 0 ? g_means[i_bin] : g_normalized[i_bin];
                g_group.SetName(Form("group_%d_%d_%d", direction, i_panel, i_bin)); g_group.SetLineColor(colors[i_bin]); g_group.SetMarkerColor(colors[i_bin]);
                g_group.SetMarkerStyle(20); g_group.SetMarkerSize(.35); g_group.SetLineWidth(2);
                auto* graph_shown = g_group.DrawClone("LP SAME");
                legend_curves.AddEntry(graph_shown, Form("Q %.0f-%.0f e", edges_by_axis[direction][i_bin], edges_by_axis[direction][i_bin + 1]), "l");
            }
            if (i_panel == 1) {
                TGraph g_reference(n_samples, vec_times.data(), vec_shape[direction].GetMatrixArray());
                g_reference.SetName(Form("training_shape_%c", 'X' + direction)); g_reference.SetLineColor(kBlack); g_reference.SetLineStyle(2); g_reference.SetLineWidth(3);
                auto* graph_shown = g_reference.DrawClone("L SAME"); legend_curves.AddEntry(graph_shown, "Training shape", "l");
            }
            legend_curves.DrawClone();
        }
        for (int i_metric = 0; i_metric < 3; ++i_metric) {
            c_trends.cd(direction * 3 + i_metric + 1);
            const auto& vec_values = i_metric == 0 ? vec_amplitudes : i_metric == 1 ? vec_shape_residuals : vec_peaks;
            TGraphErrors g_metric(6, vec_charges.data(), vec_values.data(), nullptr, i_metric == 0 ? vec_amplitude_errors.data() : nullptr);
            g_metric.SetName(Form("shape_metric_%d_%d", direction, i_metric)); g_metric.SetMarkerStyle(20);
            g_metric.SetTitle(Form("%c %s;Mean raw integral charge [electrons];%s", 'X' + direction,
                i_metric == 0 ? "Fitted amplitude" : i_metric == 1 ? "Relative shape residual" : "Sampled peak time",
                i_metric == 0 ? "Amplitude / strip" : i_metric == 1 ? "||m-cs|| / ||m||" : "Peak time [ns]"));
            g_metric.DrawClone("AP");
            if (i_metric == 0) {
                TF1 f_prediction(Form("training_amplitude_%c", 'X' + direction), "pol1", edges_by_axis[direction][0], edges_by_axis[direction][6]);
                f_prediction.SetParameters(amplitude_intercept[direction], amplitude_slope[direction]); f_prediction.SetLineColor(kRed + 1); f_prediction.DrawClone("SAME");
            }
        }
        vec_shape[direction].Write(Form("training_shape_%c", 'X' + direction));
        TParameter<double>(Form("amplitude_intercept_%c", 'X' + direction), amplitude_intercept[direction]).Write();
        TParameter<double>(Form("amplitude_slope_%c", 'X' + direction), amplitude_slope[direction]).Write();
        TParameter<int>(Form("outside_charge_range_%c", 'X' + direction), outside_count[direction]).Write();
    }

    // ===== 5. 全部验证事件比较三种模型的波形RMSE =====
    TTree t_model_summary("shape_model_summary", "Waveform RMS over all validation events and sample points, amplitude/strip");
    int i_model = 0, n_model_events = 0;
    double waveform_rmse = 0.;
    t_model_summary.Branch("direction", &direction); t_model_summary.Branch("model", &i_model);
    t_model_summary.Branch("events", &n_model_events); t_model_summary.Branch("waveform_rmse", &waveform_rmse);
    for (direction = 0; direction < 2; ++direction)
        for (i_model = 0; i_model < 3; ++i_model) {
            n_model_events = n_validation[direction];
            waveform_rmse = std::sqrt(squared_residual[direction][i_model] / (n_model_events * vec_shape[direction].GetNrows())); t_model_summary.Fill();
        }
    t_summary.Write(); t_grouped.Write(); t_model_summary.Write(); c_shapes.Write(); c_trends.Write();
    TNamed("source_file", input_file).Write(); TNamed("configuration", named_configuration->GetTitle()).Write();
    TNamed("definition", "s=train mu/||mu||; separate X/Y; charge edges=train sextiles; validation group m; c=s dot m, normalized=m/c; SEM error propagation includes c covariance, treats training s fixed; relative shape residual=||m-cs||/||m||, not a significance test; sampled peak time has 25ns grid in current input; all-event waveform RMSE models 0 fixed,1 s*(alpha+beta*Qint),2 per-sample OLS. No charge solver changes.").Write();
    file_output.Close();
    std::cout << "Saved waveform residual shape study: " << output_file << std::endl;
}
