#ifndef GARFIELD_CHARGE_DRAWING_AIINIT_H
#define GARFIELD_CHARGE_DRAWING_AIINIT_H

#include "../../../../pubilc/RootPlotUtils.h"
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TProfile.h>
#include <TGraphErrors.h>
#include <TMath.h>
#include <TLatex.h>
#include <TNamed.h>
#include <TParameter.h>
#include <array>
#include <map>
#include <set>
#include <nlohmann/json.hpp>

namespace SimAnalysis {

// 电荷谱取 0.5%–99.5%，残差取围绕零对称的 median±5*scale 包络。
inline void IncludeGarfieldChargeBounds(std::vector<double> vec_values, bool is_spectrum, double display_scale,
                                        double& low, double& high) {
    if (vec_values.empty())
        return;
    if (is_spectrum) {
        double probabilities[]{.005, .995}, quantiles[2]{};
        TMath::Quantiles(vec_values.size(), 2, vec_values.data(), quantiles, probabilities, false);
        low = std::min(low, quantiles[0]);
        high = std::max(high, quantiles[1]);
    } else {
        double probabilities[]{.16, .5, .84}, quantiles[3]{};
        TMath::Quantiles(vec_values.size(), 3, vec_values.data(), quantiles, probabilities, false);
        const double scale = .5 * (quantiles[2] - quantiles[0]);
        const double radius = std::max(std::abs(quantiles[1] - 5. * scale),
                                       std::abs(quantiles[1] + 5. * scale)) * display_scale;
        low = std::min(low, -radius);
        high = std::max(high, radius);
    }
}

// 给显示范围留边后，用 1/2/5 乘 10 的整数次幂取整坐标边界。
inline void RoundGarfieldChargeBounds(double& low, double& high) {
    low *= 1.05;
    high *= 1.05;
    if (!(high > low)) {
        low -= 1.;
        high += 1.;
    }
    const double magnitude = std::pow(10., std::floor(std::log10((high - low) / 6.)));
    const double scaled_step = (high - low) / (6. * magnitude);
    const double step = (scaled_step <= 1. ? 1. : (scaled_step <= 2. ? 2. : (scaled_step <= 5. ? 5. : 10.))) * magnitude;
    low = std::floor(low / step) * step;
    high = std::ceil(high / step) * step;
}
// 同一事例的重建值、残差和 MC 真值，均以雪崩电子数为单位。
struct ChargeResidualPair {
    double charge;
    double residual;
    double truth;
};

// 积分/峰值共用的验证观测；换算系数只从训练样本得到。
struct WaveformChargeObservation {
    double integral; // 缩放后幅度×ns。
    double truth; // 五层 MC 雪崩电子数之和。
    double peak; // 总波形最大采样幅度。
};

struct ChargeResolution {
    int events = 0, gaussian_status = -1, gaussian_ndf = 0;
    double bias = std::numeric_limits<double>::quiet_NaN(), standard_deviation = bias, rmse = bias;
    double gaussian_mean = bias, gaussian_mean_error = bias, gaussian_sigma = bias, gaussian_sigma_error = bias, gaussian_chi2 = bias;
};

// 全部有限样本计算直接统计；Gaussian仅拟合核心，分箱及拟合区间沿用track_draw。
inline ChargeResolution FitChargeResidual(const std::vector<double>& vec_residuals, const char* name, TF1& f_gaussian) {
    ChargeResolution resolution;
    resolution.events = vec_residuals.size();
    if (vec_residuals.empty())
        return resolution;
    double sum = 0., squares = 0.;
    for (double res : vec_residuals) {
        sum += res;
        squares += res * res;
    }
    resolution.bias = sum / vec_residuals.size();
    double centered = 0.;
    for (double res : vec_residuals)
        centered += (res - resolution.bias) * (res - resolution.bias);
    if (vec_residuals.size() > 1)
        resolution.standard_deviation = std::sqrt(centered / (vec_residuals.size() - 1));
    resolution.rmse = std::sqrt(squares / vec_residuals.size());
    if (vec_residuals.size() < 30)
        return resolution;
    auto vec_residuals_copy = vec_residuals;
    double probabilities[]{.16, .5, .84}, quantiles[3]{};
    TMath::Quantiles(vec_residuals_copy.size(), 3, vec_residuals_copy.data(), quantiles, probabilities, false);
    const double median = quantiles[1], scale = .5 * (quantiles[2] - quantiles[0]);
    if (!(scale > 0.))
        return resolution;
    TH1D h_core(name, "", 180, median - 5. * scale, median + 5. * scale);
    h_core.SetDirectory(nullptr);
    for (double res : vec_residuals)
        h_core.Fill(res);
    f_gaussian.SetRange(median - 2. * scale, median + 2. * scale);
    f_gaussian.SetParameters(h_core.GetMaximum(), median, scale);
    f_gaussian.SetParLimits(0, 0., 10. * vec_residuals.size());
    f_gaussian.SetParLimits(2, .05 * scale, 10. * scale);
    TFitResultPtr fit_result = h_core.Fit(&f_gaussian, "Q0RSIN");
    resolution.gaussian_status = int(fit_result);
    resolution.gaussian_ndf = f_gaussian.GetNDF();
    resolution.gaussian_chi2 = f_gaussian.GetChisquare();
    if (resolution.gaussian_status == 0 && (fit_result->CovMatrixStatus() != 3 || resolution.gaussian_ndf <= 0 ||
        !std::isfinite(f_gaussian.GetParError(2)) || f_gaussian.GetParError(2) <= 0. ||
        f_gaussian.GetParameter(2) <= .0501 * scale || f_gaussian.GetParameter(2) >= 9.999 * scale))
        resolution.gaussian_status = -2;
    if (resolution.gaussian_status == 0) {
        resolution.gaussian_mean = f_gaussian.GetParameter(1);
        resolution.gaussian_mean_error = f_gaussian.GetParError(1);
        resolution.gaussian_sigma = f_gaussian.GetParameter(2);
        resolution.gaussian_sigma_error = f_gaussian.GetParError(2);
    }
    return resolution;
}

inline void DrawGarfieldPrimaryIonization(const char* simulation_file, const std::set<int>& validation_events,
                                           TFile& file_output) {
    constexpr int kLayers = 5, kCharges = 6;
    // ===== 5. 同一验证样本的初级电离电子数：按产生位置分层，未作漂移或雪崩成功筛选 =====
    TFile file_simulation(simulation_file, "READ");
    auto* t_initial = file_simulation.Get<TTree>("tree3");
    auto* t_metadata = file_simulation.Get<TTree>("simulation_metadata");
    if (file_simulation.IsZombie() || !t_initial || !t_metadata)
        throw std::runtime_error("Missing primary ionization data");
    std::vector<double>* lower = nullptr;
    std::vector<double>* upper = nullptr;
    t_metadata->SetBranchAddress("tierLower", &lower);
    t_metadata->SetBranchAddress("tierUpper", &upper);
    if (t_metadata->GetEntry(0) <= 0)
        throw std::runtime_error("Cannot read primary layer geometry");
    const auto layer_lower = *lower, layer_upper = *upper; // mm，与tree3.ze0一致。
    t_metadata->ResetBranchAddresses();
    delete lower;
    delete upper;
    int initial_event = 0, primary_counts[kCharges]{}, outside_layers = 0;
    std::vector<double>* initial_z = nullptr;
    t_initial->SetBranchStatus("*", 0);
    t_initial->SetBranchStatus("event", 1);
    t_initial->SetBranchStatus("ze0", 1);
    t_initial->SetBranchAddress("event", &initial_event);
    t_initial->SetBranchAddress("ze0", &initial_z);
    file_output.cd();
    TTree t_primary_data("primary_ionization", "Generated primary electron counts by initial z; same validation events, no X/Y duplication");
    t_primary_data.Branch("event", &initial_event);
    t_primary_data.Branch("layer_counts", primary_counts, "layer_counts[5]/I");
    t_primary_data.Branch("total", &primary_counts[kLayers]);
    t_primary_data.Branch("outside_layers", &outside_layers);
    std::vector<int> vec_primary_values[kCharges];
    for (Long64_t i_entry = 0; i_entry < t_initial->GetEntries(); ++i_entry) {
        if (t_initial->GetEntry(i_entry) <= 0)
            throw std::runtime_error("Cannot read initial ionization event");
        if (!validation_events.count(initial_event))
            continue;
        std::fill(primary_counts, primary_counts + kCharges, 0);
        outside_layers = 0;
        for (double z : *initial_z) {
            bool is_assigned = false;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                if (z >= layer_lower[i_layer] && (z < layer_upper[i_layer] || (i_layer == kLayers - 1 && z <= layer_upper[i_layer]))) {
                    ++primary_counts[i_layer];
                    ++primary_counts[kLayers];
                    is_assigned = true;
                    break;
                }
            if (!is_assigned)
                ++outside_layers;
        }
        t_primary_data.Fill();
        for (int i_layer = 0; i_layer < kCharges; ++i_layer)
            vec_primary_values[i_layer].push_back(primary_counts[i_layer]);
    }
    t_initial->ResetBranchAddresses();
    delete initial_z;
    TCanvas c_primary_ionization("primary_ionization_electrons", "Generated primary ionization electrons", 1500, 1000);
    c_primary_ionization.Divide(3, 2);
    int layer_primary_maximum = 0;
    for (int i_layer = 0; i_layer < kLayers; ++i_layer)
        if (!vec_primary_values[i_layer].empty())
            layer_primary_maximum = std::max(layer_primary_maximum, *std::max_element(vec_primary_values[i_layer].begin(), vec_primary_values[i_layer].end()));
    std::array<TH1D, kCharges> hist_primary;
    double primary_peaks[2]{};
    for (int i_layer = 0; i_layer < kCharges; ++i_layer) {
        const int maximum = i_layer < kLayers ? layer_primary_maximum : (vec_primary_values[i_layer].empty() ? 0 : *std::max_element(vec_primary_values[i_layer].begin(), vec_primary_values[i_layer].end()));
        const std::string title = i_layer == kLayers ? "Total primary electrons in five layers" : Form("Layer %d primary electrons", i_layer);
        auto& h_primary = hist_primary[i_layer];
        h_primary.SetNameTitle(Form("primary_k%d", i_layer), Form("%s;Primary ionization electrons;Events / electron", title.c_str()));
        h_primary.SetBins(maximum + 1, -.5, maximum + .5);
        h_primary.SetDirectory(nullptr);
        h_primary.SetStats(false);
        h_primary.SetMinimum(0.);
        h_primary.SetLineColor(kBlack);
        h_primary.SetLineWidth(2);
        for (int count : vec_primary_values[i_layer])
            h_primary.Fill(count);
        primary_peaks[i_layer == kLayers] = std::max(primary_peaks[i_layer == kLayers], h_primary.GetMaximum());
    }
    for (int i_layer = 0; i_layer < kCharges; ++i_layer) {
        c_primary_ionization.cd(i_layer + 1);
        auto& h_primary = hist_primary[i_layer];
        h_primary.SetMaximum(std::max(1., primary_peaks[i_layer == kLayers] * 1.2));
        h_primary.DrawCopy("HIST");
        TLatex tex_text;
        tex_text.SetNDC();
        tex_text.SetTextSize(.035);
        tex_text.DrawLatex(.5, .87, Form("N = %zu, mean = %.2f", vec_primary_values[i_layer].size(), h_primary.GetMean()));
        tex_text.DrawLatex(.5, .8, Form("N_{0} = %d (%.2f%%)", int(h_primary.GetBinContent(1)), vec_primary_values[i_layer].empty() ? 0. : 100. * h_primary.GetBinContent(1) / vec_primary_values[i_layer].size()));
        tex_text.DrawLatex(.5, .73, "Bin width = 1 electron");
    }
    file_output.cd();
    c_primary_ionization.Write();
    t_primary_data.Write();
    TNamed("primary_ionization_definition", "tree3.ze0 and metadata tier bounds [mm]; generated primaries before drift/gain selection; total is sum of five layers; same validation event IDs, counted once").Write();
}

// 研究目的：比较三种分层重建与积分/峰值总电荷估计，并检验独立验证样本的残差。
// 【核心答案】逐事件先求 Qtotal=sum_k Q(k)，再统计 Qtotal-QMCtotal；总量不是各层 sigma 的和。
// 要求：输入为总波形或逐条charge分析的事件汇总结果；训练样本仅用于积分/峰值标定，验证样本用于统计。
// 沿用已保存的分层电荷与协方差，不重新求解；绘图拟合为残差 Gaussian 核心拟合或残差—电荷直线拟合。
// 配置中的原始输入还需tree3.event/ze0及simulation_metadata.tierLower/tierUpper，位置单位mm。
// layer=0～4表示物理层，layer=-1表示五层总电荷；quantity=0为电子数，1为无量纲相对残差。
struct GarfieldChargeAxis {
    int bins = 0;
    double low = 0., high = 0.;
};

struct GarfieldChargeAxes {
    std::string source;
    GarfieldChargeAxis ranges[2][2][6]; // 方向、电荷谱或绝对残差谱、五层或总电荷。
};

inline void DrawGarfieldCharge(TFile& file_input, const char* analysis_file, const char* output_file,
                              const char* output_mode, const std::array<TFile*, 2>& estimator_files = {},
                              const char* single_method = nullptr, const GarfieldChargeAxes* common_axes = nullptr) {
    constexpr int kLayers = 5, kCharges = 6;
    const char* methods[]{"GLS_signed", "GLS_clipped", "NNLS", "Integral", "Peak"};
    const char* labels[]{"GLS signed", "GLS clipped", "NNLS", "Waveform integral", "Waveform peak"};
    const int colors[]{kGray + 2, kBlue + 1, kOrange + 7, kGreen + 2, kMagenta + 1};

    // ===== 1. 读取验证事例，逐事件累加五层总电荷 =====
    auto* t_observations = file_input.Get<TTree>("waveforms");
    auto* t_charges = file_input.Get<TTree>("charges");
    auto* named_configuration = file_input.Get<TNamed>("configuration");
    if (file_input.IsZombie() || !t_observations || !t_charges || !named_configuration)
        throw std::runtime_error("Missing charge analysis data");
    const auto config = nlohmann::json::parse(named_configuration->GetTitle());
    if (config.value("useGLSNNLS", false)) {
        methods[2] = "GLSNNLS";
        labels[2] = "GLS NNLS";
    }
    std::vector<int> vec_layered_methods{0, 1, 2}, vec_total_methods{0, 1, 2, 3, 4}, vec_waveform_methods{3, 4};
    if (single_method) {
        const std::string selected_methods(single_method);
        const bool is_total_only = selected_methods == "Integral" || selected_methods == "Peak";
        const int index = selected_methods == "Integral" ? 3 : (selected_methods == "Peak" ? 4 : 0);
        vec_layered_methods.clear();
        vec_waveform_methods.clear();
        vec_total_methods = {index};
        if (is_total_only)
            vec_waveform_methods.push_back(index);
        else {
            vec_layered_methods.push_back(index);
            methods[index] = single_method;
            labels[index] = single_method;
        }
    }
    const int first_layer = vec_layered_methods.empty() ? kLayers : 0;
    int event = 0, direction = 0, method = 0, layer = 0;
    bool is_calibration = false, is_success = false;
    double truth[5]{}, reconstructed[5]{}, residual[5]{}, relative[5]{};
    std::map<std::pair<int, int>, std::array<double, 5>> truth_by_event;
    std::vector<double> vec_mc_values[2][kCharges];
    t_observations->SetBranchStatus("*", 0);
    for (const char* name : {"event", "direction", "calibration", "truth_ne"})
        t_observations->SetBranchStatus(name, 1);
    t_observations->SetBranchAddress("event", &event);
    t_observations->SetBranchAddress("direction", &direction);
    t_observations->SetBranchAddress("calibration", &is_calibration);
    t_observations->SetBranchAddress("truth_ne", truth);
    for (Long64_t i_entry = 0; i_entry < t_observations->GetEntries(); ++i_entry) {
        if (t_observations->GetEntry(i_entry) <= 0)
            throw std::runtime_error("Cannot read charge observation");
        if (is_calibration)
            continue;
        auto& vec_values = truth_by_event[{event, direction}];
        std::copy(truth, truth + kLayers, vec_values.begin());
        double total_truth = 0.;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
            vec_mc_values[direction][i_layer].push_back(truth[i_layer]);
            total_truth += truth[i_layer];
        }
        vec_mc_values[direction][kLayers].push_back(total_truth);
    }
    t_observations->ResetBranchAddresses();
    std::vector<double> vec_charge_values[2][5][kCharges], vec_charge_res[2][5][kCharges][2];
    std::vector<ChargeResidualPair> vec_charge_residual_pairs[2][5][kCharges];
    std::map<std::pair<int, int>, std::array<double, kCharges>> charge_by_event[2];
    if (!vec_layered_methods.empty()) {
        t_charges->SetBranchAddress("event", &event);
        t_charges->SetBranchAddress("direction", &direction);
        t_charges->SetBranchAddress("method", &method);
        t_charges->SetBranchAddress("calibration", &is_calibration);
        t_charges->SetBranchAddress("success", &is_success);
        t_charges->SetBranchAddress("charge_ne", reconstructed);
        t_charges->SetBranchAddress("residual_ne", residual);
        t_charges->SetBranchAddress("relative_residual", relative);
        for (Long64_t i_entry = 0; i_entry < t_charges->GetEntries(); ++i_entry) {
            if (t_charges->GetEntry(i_entry) <= 0)
                throw std::runtime_error("Cannot read charge reconstruction");
            if (is_calibration || !is_success)
                continue;
            auto& event_charge = charge_by_event[direction][{event, method}];
            double total_charge = 0., total_truth = 0.;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                const double q_truth = truth_by_event.at({event, direction})[i_layer];
                event_charge[i_layer] = reconstructed[i_layer];
                vec_charge_values[direction][method][i_layer].push_back(reconstructed[i_layer]);
                if (std::isfinite(reconstructed[i_layer]) && std::isfinite(residual[i_layer]))
                    vec_charge_residual_pairs[direction][method][i_layer].push_back({reconstructed[i_layer], residual[i_layer], q_truth});
                if (std::isfinite(residual[i_layer]))
                    vec_charge_res[direction][method][i_layer][0].push_back(residual[i_layer]);
                if (std::isfinite(relative[i_layer]))
                    vec_charge_res[direction][method][i_layer][1].push_back(relative[i_layer]);
                total_charge += reconstructed[i_layer];
                total_truth += q_truth;
            }
            event_charge[kLayers] = total_charge;
            vec_charge_values[direction][method][kLayers].push_back(total_charge);
            if (std::isfinite(total_charge) && std::isfinite(total_charge - total_truth))
                vec_charge_residual_pairs[direction][method][kLayers].push_back({total_charge, total_charge - total_truth, total_truth});
            // 总残差单独逐事件形成分布和拟合；包含层间协方差，不能把各层sigma直接相加。
            vec_charge_res[direction][method][kLayers][0].push_back(total_charge - total_truth);
            if (total_truth > 0.)
                vec_charge_res[direction][method][kLayers][1].push_back((total_charge - total_truth) / total_truth);
        }
        t_charges->ResetBranchAddresses();
    }

    double integral_gain[2]{}, peak_gain[2]{};
    if (single_method) {
        // 独立方法文件已经保存换算系数和各自的验证电荷。
        for (int i_method : vec_waveform_methods) {
            const int estimator = i_method - 3;
            auto& file_source = *estimator_files[estimator];
            auto& vec_gain = estimator == 0 ? integral_gain : peak_gain;
            for (int i_dir = 0; i_dir < 2; ++i_dir) {
                const auto* value = file_source.Get<TParameter<double>>(Form("gain_%c", 'X' + i_dir));
                if (!value)
                    throw std::runtime_error("Missing waveform estimator gain");
                vec_gain[i_dir] = value->GetVal();
            }
            auto* t_values = file_source.Get<TTree>("charges");
            double q_charge = 0., total_truth = 0.;
            if (!t_values || t_values->SetBranchAddress("direction", &direction) < 0 ||
                t_values->SetBranchAddress("charge_ne", &q_charge) < 0 ||
                t_values->SetBranchAddress("truth_ne", &total_truth) < 0)
                throw std::runtime_error("Invalid waveform estimator tree");
            for (Long64_t i_entry = 0; i_entry < t_values->GetEntries(); ++i_entry) {
                if (t_values->GetEntry(i_entry) <= 0 || direction < 0 || direction > 1)
                    throw std::runtime_error("Cannot read waveform estimator result");
                const double res = q_charge - total_truth;
                vec_charge_values[direction][i_method][kLayers].push_back(q_charge);
                vec_charge_res[direction][i_method][kLayers][0].push_back(res);
                if (total_truth > 0.)
                    vec_charge_res[direction][i_method][kLayers][1].push_back(res / total_truth);
                vec_charge_residual_pairs[direction][i_method][kLayers].push_back({q_charge, res, total_truth});
            }
            t_values->ResetBranchAddresses();
        }
    } else {
        // 积分仅估计总电荷：I=采样间隔*sum(波形)，保留符号，不对采样点或积分截负值。
        // 训练半样本分别为X/Y确定过原点的OLS系数c=sum(I*QMC)/sum(I^2)，Qint=c*I。
        // 峰值P=max(总波形采样点)，不是每条峰值之和；不取绝对值、不截零、不做峰位插值。
        // 同样在训练样本中标定Qpeak=cP*P，cP=sum(P*QMC)/sum(P^2)。
        // 逐条输入已汇总为总波形；扣均值时减去本事件条数乘每条平均残差。
        // 总波形分析的平均残差按事件定义，只扣一次。换算系数不使用验证真值。
        std::vector<double>* vec_samples = nullptr;
        int n_strips = 1;
        const bool is_per_strip = file_input.Get<TTree>("strip_charges") != nullptr;
        TVectorD* vec_wave_mean[2]{};
        for (int i_dir = 0; i_dir < 2; ++i_dir)
            if (config.value("subtractWaveResidualMean", false)) {
                vec_wave_mean[i_dir] = file_input.Get<TVectorD>(Form("wave_residual_mean_%c", 'X' + i_dir));
                if (!vec_wave_mean[i_dir])
                    throw std::runtime_error("Missing waveform residual mean");
            }
        t_observations->SetBranchStatus("observed", 1);
        if (is_per_strip)
            t_observations->SetBranchStatus("n_strips", 1);
        t_observations->SetBranchAddress("event", &event);
        t_observations->SetBranchAddress("direction", &direction);
        t_observations->SetBranchAddress("calibration", &is_calibration);
        t_observations->SetBranchAddress("truth_ne", truth);
        t_observations->SetBranchAddress("observed", &vec_samples);
        if (is_per_strip)
            t_observations->SetBranchAddress("n_strips", &n_strips);
        std::vector<WaveformChargeObservation> vec_waveform_validation[2];
        double sum_iq[2]{}, sum_ii[2]{};
        double sum_pq[2]{}, sum_pp[2]{};
        for (Long64_t i_entry = 0; i_entry < t_observations->GetEntries(); ++i_entry) {
            if (t_observations->GetEntry(i_entry) <= 0)
                throw std::runtime_error("Cannot read waveform integral input");
            double integral = 0., total_truth = 0., peak = -std::numeric_limits<double>::infinity();
            for (size_t i_layer = 0; i_layer < vec_samples->size(); ++i_layer) {
                double amplitude = vec_samples->at(i_layer);
                if (config.value("subtractWaveResidualMean", false))
                    amplitude -= (is_per_strip ? n_strips : 1) * (*vec_wave_mean[direction])(i_layer);
                integral += config.at("electronics").at("sampleInterval").get<double>() * amplitude;
                peak = std::max(peak, amplitude);
            }
            for (double q_charge : truth)
                total_truth += q_charge;
            if (!std::isfinite(integral) || !std::isfinite(total_truth) || !std::isfinite(peak))
                continue;
            if (is_calibration) {
                sum_iq[direction] += integral * total_truth;
                sum_ii[direction] += integral * integral;
                sum_pq[direction] += peak * total_truth;
                sum_pp[direction] += peak * peak;
            } else
                vec_waveform_validation[direction].push_back({integral, total_truth, peak});
        }
        t_observations->ResetBranchAddresses();
        delete vec_samples;
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            if (!(sum_ii[i_dir] > 0.) || !(sum_pp[i_dir] > 0.))
                throw std::runtime_error("Cannot calibrate waveform integral/peak");
            integral_gain[i_dir] = sum_iq[i_dir] / sum_ii[i_dir];
            peak_gain[i_dir] = sum_pq[i_dir] / sum_pp[i_dir];
            for (const auto& pair : vec_waveform_validation[i_dir])
                for (int i_method = 3; i_method < 5; ++i_method) {
                    double q_charge = i_method == 3 ? integral_gain[i_dir] * pair.integral : peak_gain[i_dir] * pair.peak;
                    double res = q_charge - pair.truth;
                    vec_charge_values[i_dir][i_method][kLayers].push_back(q_charge);
                    vec_charge_res[i_dir][i_method][kLayers][0].push_back(res);
                    if (pair.truth > 0.)
                        vec_charge_res[i_dir][i_method][kLayers][1].push_back(res / pair.truth);
                    vec_charge_residual_pairs[i_dir][i_method][kLayers].push_back({q_charge, res, pair.truth});
                }
        }
    }

    // ===== 2. 各层及总电荷残差的直接统计与Gaussian核心拟合 =====
    // 各方法、方向、物理层分别拟合；积分与峰值仅有总电荷，不补造分层结果。
    TFile file_output(output_file, output_mode);
    if (file_output.IsZombie())
        throw std::runtime_error("Cannot create charge drawing output");
    ChargeResolution resolutions[2][5][kCharges][2];
    TF1 f_gaussians[2][5][kCharges][2];
    for (int i_dir = 0; i_dir < 2; ++i_dir)
        for (int i_method : vec_total_methods)
            for (int i_layer = 0; i_layer < kCharges; ++i_layer)
                for (int i_qty = 0; i_qty < 2; ++i_qty) {
                    f_gaussians[i_dir][i_method][i_layer][i_qty] = TF1(Form("core_d%d_m%d_k%d_q%d", i_dir, i_method, i_layer, i_qty), "gaus");
                    resolutions[i_dir][i_method][i_layer][i_qty] = FitChargeResidual(vec_charge_res[i_dir][i_method][i_layer][i_qty], Form("fit_d%d_m%d_k%d_q%d", i_dir, i_method, i_layer, i_qty), f_gaussians[i_dir][i_method][i_layer][i_qty]);
                }
    TTree t_summary("summary", "Validation charge residuals: layer -1 total, quantity 0 electrons / 1 relative");
    int quantity = 0;
    ChargeResolution resolution;
    t_summary.Branch("direction", &direction);
    t_summary.Branch("method", &method);
    t_summary.Branch("layer", &layer);
    t_summary.Branch("quantity", &quantity);
    t_summary.Branch("events", &resolution.events);
    t_summary.Branch("bias", &resolution.bias);
    t_summary.Branch("std", &resolution.standard_deviation);
    t_summary.Branch("rmse", &resolution.rmse);
    t_summary.Branch("gaussian_mean", &resolution.gaussian_mean);
    t_summary.Branch("gaussian_mean_error", &resolution.gaussian_mean_error);
    t_summary.Branch("gaussian_sigma", &resolution.gaussian_sigma);
    t_summary.Branch("gaussian_sigma_error", &resolution.gaussian_sigma_error);
    t_summary.Branch("gaussian_status", &resolution.gaussian_status);
    t_summary.Branch("gaussian_chi2", &resolution.gaussian_chi2);
    t_summary.Branch("gaussian_ndf", &resolution.gaussian_ndf);
    for (direction = 0; direction < 2; ++direction)
        for (int selected_methods : single_method ? vec_total_methods : vec_layered_methods)
            for (int i_layer = first_layer; i_layer < kCharges; ++i_layer)
                for (quantity = 0; quantity < 2; ++quantity) {
                    method = selected_methods;
                    layer = i_layer == kLayers ? -1 : i_layer;
                    resolution = resolutions[direction][method][i_layer][quantity];
                    t_summary.Fill();
                }

    // ===== 3. 每张画布五层加总电荷，三种方法在同一格比较 =====
    double charge_lower[2][kCharges]{}, charge_upper[2][kCharges]{};
    for (direction = 0; direction < 2; ++direction) {
        double plot_lower[3][kCharges]{}, plot_upper[3][kCharges]{};
        for (int i_plot = 0; i_plot < 3; ++i_plot) {
            const char* name = i_plot == 0 ? "charge_reconstruction" : (i_plot == 1 ? "charge_residuals" : "relative_charge_residuals");
            TCanvas c_canvas(Form("%s_%c", name, 'X' + direction), name, 1500, 1000);
            if (first_layer == 0)
                c_canvas.Divide(3, 2);
            double lower_bounds[kCharges]{}, upper_bounds[kCharges]{}, peaks[2]{};
            int bin_counts[kCharges];
            std::fill(bin_counts, bin_counts + kCharges, 150);
            if (common_axes && i_plot < 2) {
                for (int i_layer = first_layer; i_layer < kCharges; ++i_layer) {
                    const auto& axis_range = common_axes->ranges[direction][i_plot][i_layer];
                    bin_counts[i_layer] = axis_range.bins;
                    lower_bounds[i_layer] = axis_range.low;
                    upper_bounds[i_layer] = axis_range.high;
                }
            } else {
                for (int i_layer = first_layer; i_layer < kCharges; ++i_layer) {
                    double minimum = 0., maximum = 0.;
                    // 显示范围不参与统计或拟合。
                    for (int i_method : i_layer == kLayers ? vec_total_methods : vec_layered_methods) {
                        const auto& vec_values = i_plot == 0 ? vec_charge_values[direction][i_method][i_layer] : vec_charge_res[direction][i_method][i_layer][i_plot - 1];
                        IncludeGarfieldChargeBounds(vec_values, i_plot == 0, i_plot == 2 ? 100. : 1., minimum, maximum);
                    }
                    if (i_plot == 0)
                        IncludeGarfieldChargeBounds(vec_mc_values[direction][i_layer], true, 1., minimum, maximum);
                    RoundGarfieldChargeBounds(minimum, maximum);
                    lower_bounds[i_layer] = minimum;
                    upper_bounds[i_layer] = maximum;
                }
                // 前五个物理层共用坐标和分箱；总电荷单独确定范围。
                const double layer_minimum = *std::min_element(lower_bounds, lower_bounds + kLayers);
                const double layer_maximum = *std::max_element(upper_bounds, upper_bounds + kLayers);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                    lower_bounds[i_layer] = layer_minimum;
                    upper_bounds[i_layer] = layer_maximum;
                }
            }
            for (int i_layer = first_layer; i_layer < kCharges; ++i_layer) {
                const auto& selected_methods = i_layer == kLayers ? vec_total_methods : vec_layered_methods;
                const int first_curve = i_plot == 0 ? -1 : 0;
                for (int i_curve = first_curve; i_curve < int(selected_methods.size()); ++i_curve) {
                    TH1D h_axis_peak("axis_peak", "", bin_counts[i_layer], lower_bounds[i_layer], upper_bounds[i_layer]);
                    h_axis_peak.SetDirectory(nullptr);
                    const auto& vec_values = i_curve < 0 ? vec_mc_values[direction][i_layer] :
                                         (i_plot == 0 ? vec_charge_values[direction][selected_methods[i_curve]][i_layer]
                                                    : vec_charge_res[direction][selected_methods[i_curve]][i_layer][i_plot - 1]);
                    for (double value : vec_values)
                        h_axis_peak.Fill(value * (i_plot == 2 ? 100. : 1.));
                    peaks[i_layer == kLayers] = std::max(peaks[i_layer == kLayers], h_axis_peak.GetMaximum());
                }
            }
            for (int i_layer = first_layer; i_layer < kCharges; ++i_layer) {
                c_canvas.cd(first_layer ? 0 : i_layer + 1);
                const auto& selected_methods = i_layer == kLayers ? vec_total_methods : vec_layered_methods;
                const std::string title = i_layer == kLayers ? Form("%c total charge", 'X' + direction) : Form("%c layer %d", 'X' + direction, i_layer);
                const double minimum = lower_bounds[i_layer], maximum = upper_bounds[i_layer];
                plot_lower[i_plot][i_layer] = minimum;
                plot_upper[i_plot][i_layer] = maximum;
                if (i_plot == 0) {
                    charge_lower[direction][i_layer] = minimum;
                    charge_upper[direction][i_layer] = maximum;
                }
                int outside[5]{}, mc_outside = 0;
                if (i_plot == 0) {
                    // MC与各方法使用相同bin和原始事例数；总电荷另加训练标定的波形积分和峰值。
                    std::array<TH1D, 6> h_bundle;
                    for (int i_curve = 0; i_curve <= int(selected_methods.size()); ++i_curve) {
                        auto& h_curve = h_bundle[i_curve];
                        h_curve.SetNameTitle(Form("charge_d%d_c%d_k%d", direction, i_curve, i_layer),
                            Form("%s;Charge [avalanche electrons];Events / %.3g electrons", title.c_str(), (maximum - minimum) / bin_counts[i_layer]));
                        h_curve.SetBins(bin_counts[i_layer], minimum, maximum);
                        h_curve.SetDirectory(nullptr);
                        h_curve.SetStats(false);
                        h_curve.SetMinimum(0.);
                        h_curve.SetLineColor(i_curve ? colors[selected_methods[i_curve - 1]] : kBlack);
                        h_curve.SetLineStyle(i_curve ? 1 : 2);
                        h_curve.SetLineWidth(i_curve ? 2 : 3);
                        const auto& vec_values = i_curve ? vec_charge_values[direction][selected_methods[i_curve - 1]][i_layer] : vec_mc_values[direction][i_layer];
                        for (double q_charge : vec_values)
                            h_curve.Fill(q_charge);
                        const int count = h_curve.GetBinContent(0) + h_curve.GetBinContent(h_curve.GetNbinsX() + 1);
                        if (i_curve)
                            outside[selected_methods[i_curve - 1]] = count;
                        else
                            mc_outside = count;
                    }
                    TLegend legend_curves(.55, .61, .97, .92);
                    legend_curves.SetBorderSize(0);
                    legend_curves.SetFillStyle(0);
                    legend_curves.SetTextSize(.03);
                    for (int i_curve = 0; i_curve <= int(selected_methods.size()); ++i_curve) {
                        h_bundle[i_curve].SetMaximum(std::max(1., peaks[i_layer == kLayers] * 1.2));
                        legend_curves.AddEntry(h_bundle[i_curve].DrawCopy(i_curve ? "HIST SAME" : "HIST"), i_curve ? labels[selected_methods[i_curve - 1]] : "MC truth", "l");
                    }
                    legend_curves.DrawClone();
                } else {
                    std::array<TH1D, 5> h_bundle;
                    for (int i_method : i_layer == kLayers ? vec_total_methods : vec_layered_methods) {
                        auto& h_curve = h_bundle[i_method];
                        h_curve.SetNameTitle(Form("res_d%d_m%d_k%d_p%d", direction, i_method, i_layer, i_plot),
                            Form("%s;%s;Events", title.c_str(), i_plot == 1 ? "Q_{reco}-Q_{MC} [electrons]" : "(Q_{reco}-Q_{MC})/Q_{MC} [%]"));
                        h_curve.SetBins(bin_counts[i_layer], minimum, maximum);
                        h_curve.SetDirectory(nullptr);
                        h_curve.SetStats(false);
                        h_curve.SetMinimum(0.);
                        h_curve.SetLineColor(colors[i_method]);
                        h_curve.SetLineWidth(2);
                        for (double res : vec_charge_res[direction][i_method][i_layer][i_plot - 1])
                            h_curve.Fill(res * (i_plot == 1 ? 1. : 100.));
                        outside[i_method] = h_curve.GetBinContent(0) + h_curve.GetBinContent(h_curve.GetNbinsX() + 1);
                    }
                    TLegend legend_curves(.47, .59, .98, .92);
                    legend_curves.SetBorderSize(0);
                    legend_curves.SetFillStyle(0);
                    legend_curves.SetTextSize(.027);
                    for (int i_method : i_layer == kLayers ? vec_total_methods : vec_layered_methods) {
                        h_bundle[i_method].SetMaximum(std::max(1., peaks[i_layer == kLayers] * 1.15));
                        auto* drawn = h_bundle[i_method].DrawCopy(i_method == selected_methods.front() ? "HIST" : "HIST SAME");
                        const auto& resolution_point = resolutions[direction][i_method][i_layer][i_plot - 1];
                        const double display_scale = i_plot == 1 ? 1. : 100.;
                        if (resolution_point.gaussian_status == 0) {
                            TF1 f_curve(f_gaussians[direction][i_method][i_layer][i_plot - 1]);
                            const double fit_bin_width = (f_curve.GetXmax() - f_curve.GetXmin()) * 2.5 / 180.;
                            f_curve.SetRange(f_curve.GetXmin() * display_scale, f_curve.GetXmax() * display_scale);
                            f_curve.SetParameter(0, f_curve.GetParameter(0) * h_bundle[i_method].GetBinWidth(1) / (display_scale * fit_bin_width));
                            f_curve.SetParameter(1, resolution_point.gaussian_mean * display_scale);
                            f_curve.SetParameter(2, resolution_point.gaussian_sigma * display_scale);
                            f_curve.SetLineColor(colors[i_method]);
                            f_curve.SetLineStyle(2);
                            f_curve.DrawCopy("SAME");
                            legend_curves.AddEntry(drawn, Form("%s: #mu=%.2g, #sigma=%.2g", labels[i_method], resolution_point.gaussian_mean * display_scale, resolution_point.gaussian_sigma * display_scale), "l");
                        } else legend_curves.AddEntry(drawn, Form("%s: fit status %d", labels[i_method], resolution_point.gaussian_status), "l");
                    }
                    legend_curves.AddEntry(static_cast<TObject*>(nullptr), "Dashed: Gaussian core fit", "");
                    legend_curves.DrawClone();
                }
                TLatex tex_text;
                tex_text.SetNDC();
                tex_text.SetTextSize(.025);
                if (single_method) {
                    if (i_plot == 0)
                        tex_text.DrawLatex(.48, .52, Form("Outside MC / %s: %d / %d", single_method, mc_outside, outside[selected_methods.front()]));
                    else
                        tex_text.DrawLatex(.48, .52, Form("Outside: %d", outside[selected_methods.front()]));
                } else if (i_plot == 0) {
                    tex_text.DrawLatex(.48, .55, Form("Outside MC / signed / clipped / %s", labels[2]));
                    tex_text.DrawLatex(.48, .51, Form("%d / %d / %d / %d", mc_outside, outside[0], outside[1], outside[2]));
                } else {
                    tex_text.DrawLatex(.48, .55, Form("Outside: %d / %d / %d", outside[0], outside[1], outside[2]));
                    tex_text.DrawLatex(.48, .51, Form("signed / clipped / %s", labels[2]));
                }
                if (i_layer == kLayers && !single_method) {
                    tex_text.DrawLatex(.48, .47, Form("Integral / peak outside: %d / %d", outside[3], outside[4]));
                    tex_text.DrawLatex(.48, .43, Form("Q_{int} = %.5g #times I (training OLS)", integral_gain[direction]));
                    tex_text.DrawLatex(.48, .39, Form("Q_{peak} = %.5g #times P (training OLS)", peak_gain[direction]));
                }
            }
            c_canvas.Write();
        }
        // 重建电荷与残差按同一事例配对；沿用一维图的共同显示范围，范围外样本保留在溢出格。
        // 三种方法使用相同坐标、分箱和色标；前五层共用色标，总电荷单独确定。
        for (int i_plot = 0; i_plot < 2; ++i_plot) {
            const char* name = i_plot == 0 ? "charge_vs_residual" : "truth_charge_vs_residual";
            double density_peaks[2]{};
            for (int i_method : vec_layered_methods)
                for (int i_layer = 0; i_layer < kCharges; ++i_layer) {
                    TH2D h2_density("charge_residual_peak", "", 100, i_plot == 0 ? plot_lower[0][i_layer] : 0., plot_upper[0][i_layer],
                                   100, plot_lower[1][i_layer], plot_upper[1][i_layer]);
                    h2_density.SetDirectory(nullptr);
                    for (const auto& pair : vec_charge_residual_pairs[direction][i_method][i_layer]) {
                        const double charge = i_plot == 0 ? pair.charge : pair.truth;
                        h2_density.Fill(charge, pair.residual);
                    }
                    density_peaks[i_layer == kLayers] = std::max(density_peaks[i_layer == kLayers], h2_density.GetMaximum());
                }
            for (int i_method : vec_layered_methods) {
                TCanvas c_canvas(Form("%s_%c_%s", name, 'X' + direction, methods[i_method]),
                               i_plot == 0 ? "Reconstructed charge vs charge residual" : "MC charge vs charge residual", 1500, 1000);
                c_canvas.Divide(3, 2);
                for (int i_layer = 0; i_layer < kCharges; ++i_layer) {
                    c_canvas.cd(i_layer + 1);
                    gPad->SetRightMargin(.16);
                    const std::string title = i_layer == kLayers ? Form("%c total charge: %s", 'X' + direction, labels[i_method])
                                                           : Form("%c layer %d: %s", 'X' + direction, i_layer, labels[i_method]);
                    TH2D h2_charge_vs_res(Form("%s_d%d_m%d_k%d", i_plot == 0 ? "charge_vs_res" : "truth_charge_vs_res", direction, i_method, i_layer),
                                   Form("%s;%s [avalanche electrons];Q_{reco}-Q_{MC} [electrons];Events / bin", title.c_str(), i_plot == 0 ? "Q_{reco}" : "Q_{MC}"),
                                   100, i_plot == 0 ? plot_lower[0][i_layer] : 0., plot_upper[0][i_layer], 100, plot_lower[1][i_layer], plot_upper[1][i_layer]);
                    h2_charge_vs_res.SetDirectory(nullptr);
                    h2_charge_vs_res.SetStats(false);
                    h2_charge_vs_res.SetMinimum(0.);
                    h2_charge_vs_res.SetMaximum(std::max(1., density_peaks[i_layer == kLayers]));
                    // Profile不限制残差范围，均值包含纵轴显示范围外的样本；误差采用ROOT默认均值误差。
                    TProfile p_mean_residual(Form("mean_res_d%d_m%d_k%d_p%d", direction, i_method, i_layer, i_plot), "",
                                          20, 0., plot_upper[0][i_layer]);
                    p_mean_residual.SetDirectory(nullptr);
                    int outside = 0;
                    for (const auto& pair : vec_charge_residual_pairs[direction][i_method][i_layer]) {
                        const double charge = i_plot == 0 ? pair.charge : pair.truth;
                        h2_charge_vs_res.Fill(charge, pair.residual);
                        if (i_plot == 1)
                            p_mean_residual.Fill(pair.truth, pair.residual);
                        if (charge < (i_plot == 0 ? plot_lower[0][i_layer] : 0.) || charge >= plot_upper[0][i_layer] ||
                            pair.residual < plot_lower[1][i_layer] || pair.residual >= plot_upper[1][i_layer])
                            ++outside;
                    }
                    h2_charge_vs_res.DrawCopy("COLZ");
                    if (i_plot == 1) {
                        TGraphErrors g_means;
                        g_means.SetName(Form("truth_charge_mean_res_d%d_m%d_k%d", direction, i_method, i_layer));
                        g_means.SetMarkerStyle(20);
                        g_means.SetMarkerSize(.55);
                        g_means.SetMarkerColor(kBlack);
                        g_means.SetLineColor(kBlack);
                        for (int i_bin = 1; i_bin <= p_mean_residual.GetNbinsX(); ++i_bin) {
                            if (p_mean_residual.GetBinEntries(i_bin) == 0.)
                                continue;
                            const int i_point = g_means.GetN();
                            g_means.SetPoint(i_point, p_mean_residual.GetBinCenter(i_bin), p_mean_residual.GetBinContent(i_bin));
                            g_means.SetPointError(i_point, 0., p_mean_residual.GetBinError(i_bin));
                        }
                        g_means.DrawClone("P SAME");
                        TLegend legend_curves(.38, .79, .82, .89);
                        legend_curves.SetBorderSize(0);
                        legend_curves.SetFillStyle(0);
                        legend_curves.SetTextSize(.027);
                        legend_curves.AddEntry(gPad->GetPrimitive(g_means.GetName()), "Mean residual #pm mean error", "pe");
                        legend_curves.DrawClone();
                    }
                    TGraph g_points;
                    for (const auto& pair : vec_charge_residual_pairs[direction][i_method][i_layer]) {
                        const double charge = i_plot == 0 ? pair.charge : pair.truth;
                        g_points.SetPoint(g_points.GetN(), charge, pair.residual);
                    }
                    // 对全部配对事例拟合 r=a+bQ，包含显示范围外样本；只把拟合结果画在当前子图。
                    const int line_events = g_points.GetN();
                    if (line_events > 2 && g_points.GetRMS(1) > 0.) {
                        double low = *std::min_element(g_points.GetX(), g_points.GetX() + line_events);
                        double high = *std::max_element(g_points.GetX(), g_points.GetX() + line_events);
                        TF1 f_line(Form("res_line_d%d_m%d_k%d_p%d", direction, i_method, i_layer, i_plot), "pol1", low, high);
                        TFitResultPtr fit_result = g_points.Fit(&f_line, "QSN");
                        if (int(fit_result) == 0) {
                            double intercept = f_line.GetParameter(0), slope = f_line.GetParameter(1);
                            double slope_error = f_line.GetParError(1);
                            f_line.SetRange(i_plot == 0 ? plot_lower[0][i_layer] : 0., plot_upper[0][i_layer]);
                            f_line.SetLineColor(kRed + 1);
                            f_line.SetLineWidth(2);
                            f_line.DrawClone("SAME");
                            TLatex tex_fit;
                            tex_fit.SetNDC();
                            tex_fit.SetTextSize(.03);
                            tex_fit.SetTextColor(kRed + 1);
                            tex_fit.DrawLatex(.16, .73, Form("b = %.4f #pm %.4f", slope, slope_error));
                            tex_fit.DrawLatex(.16, .68, Form("a = %.1f electrons", intercept));
                        }
                    }
                    TLine line_zero(i_plot == 0 ? plot_lower[0][i_layer] : 0., 0., plot_upper[0][i_layer], 0.);
                    line_zero.SetLineStyle(2);
                    line_zero.DrawClone();
                    TLatex tex_text;
                    tex_text.SetNDC();
                    tex_text.SetTextSize(.028);
                    tex_text.DrawLatex(.13, .94, Form("N = %zu, outside = %d", vec_charge_residual_pairs[direction][i_method][i_layer].size(), outside));
                }
                c_canvas.Write();
            }
        }
        // 积分和峰值均不提供分层信息，各用两个pad显示总电荷残差与MC/估计电荷的关系。
        for (int i_method : vec_waveform_methods) {
            TCanvas c_estimator(Form("%s_total_residual_%c", i_method == 3 ? "integral" : "peak", 'X' + direction), labels[i_method], 1100, 500);
            c_estimator.Divide(2, 1);
            for (int i_plot = 0; i_plot < 2; ++i_plot) {
                c_estimator.cd(i_plot + 1);
                TGraph g_points;
                for (const auto& pair : vec_charge_residual_pairs[direction][i_method][kLayers]) {
                    const double charge = i_plot == 0 ? pair.truth : pair.charge;
                    g_points.SetPoint(g_points.GetN(), charge, pair.residual);
                }
                g_points.SetTitle(Form("%c total: %s;Q_{%s} [avalanche electrons];Q_{%s}-Q_{MC} [electrons]",
                                     'X' + direction, labels[i_method], i_plot == 0 ? "MC" : (i_method == 3 ? "int" : "peak"), i_method == 3 ? "int" : "peak"));
                g_points.SetMarkerStyle(7);
                g_points.SetMarkerColor(colors[i_method]);
                if (g_points.GetN() > 2 && g_points.GetRMS(1) > 0.) {
                    double low = *std::min_element(g_points.GetX(), g_points.GetX() + g_points.GetN());
                    double high = *std::max_element(g_points.GetX(), g_points.GetX() + g_points.GetN());
                    TF1 f_line(Form("%s_res_line_d%d_p%d", i_method == 3 ? "integral" : "peak", direction, i_plot), "pol1", low, high);
                    f_line.SetLineColor(kRed + 1);
                    TFitResultPtr fit_result = g_points.Fit(&f_line, "QS");
                    g_points.DrawClone("AP");
                    TLatex tex_text;
                    tex_text.SetNDC();
                    tex_text.SetTextSize(.032);
                    if (int(fit_result) == 0) {
                        tex_text.DrawLatex(.16, .85, Form("b = %.4f #pm %.4f", f_line.GetParameter(1), f_line.GetParError(1)));
                        tex_text.DrawLatex(.16, .80, Form("a = %.1f electrons", f_line.GetParameter(0)));
                    }
                    const auto& resolution = resolutions[direction][i_method][kLayers][0];
                    tex_text.DrawLatex(.16, .75, Form("N=%d; bias=%.1f; SD=%.1f; RMSE=%.1f", resolution.events, resolution.bias, resolution.standard_deviation, resolution.rmse));
                    tex_text.DrawLatex(.16, .70, Form("Q_{%s}=%.6g #times %s; training only", i_method == 3 ? "int" : "peak", i_method == 3 ? integral_gain[direction] : peak_gain[direction], i_method == 3 ? "I" : "P"));
                } else g_points.DrawClone("AP");
            }
            c_estimator.Write();
        }
        // 上排协方差，下排相关系数；每列对应一种方法，矩阵只包含五个物理层。
        if (!vec_layered_methods.empty()) {
            TCanvas c_matrices(Form("charge_residual_matrices_%c", 'X' + direction), "Charge residual covariance and correlation", 1500, 950);
            const int columns = vec_layered_methods.size();
            c_matrices.Divide(columns, 2);
            for (int i_method : vec_layered_methods) {
                auto* covariance = file_input.Get<TMatrixD>(Form("VchargeRes_%c_%s", 'X' + direction, methods[i_method]));
                auto* correlation = file_input.Get<TMatrixD>(Form("RchargeRes_%c_%s", 'X' + direction, methods[i_method]));
                if (!covariance || !correlation)
                    throw std::runtime_error("Missing charge residual matrices");
                c_matrices.cd(i_method + 1);
                DrawMatrix(*covariance, Form("Vres_d%d_m%d", direction, i_method), Form("%s residual covariance [electrons^{2}];Layer;Layer", labels[i_method]), ".3g");
                c_matrices.cd(i_method + 1 + columns);
                DrawMatrix(*correlation, Form("Rres_d%d_m%d", direction, i_method), Form("%s residual correlation;Layer;Layer", labels[i_method]), ".2f", true);
            }
            c_matrices.Write();
        }
    }
    // ===== 4. 同一事件的X/Y重建电荷相关图 =====
    // 只配对同一方法中X和Y均成功且电荷有限的验证事件，不以树行号或向量下标配对。
    std::vector<std::array<double, 2>> vec_charge_xy_pairs[3][kCharges];
    for (const auto& entry : charge_by_event[0]) {
        const auto found = charge_by_event[1].find(entry.first);
        if (found == charge_by_event[1].end())
            continue;
        for (int i_layer = 0; i_layer < kCharges; ++i_layer)
            if (std::isfinite(entry.second[i_layer]) && std::isfinite(found->second[i_layer]))
                vec_charge_xy_pairs[entry.first.second][i_layer].push_back({entry.second[i_layer], found->second[i_layer]});
    }
    double xy_lower[kCharges]{}, xy_upper[kCharges]{}, xy_peaks[2]{};
    // 两轴取X/Y一维电荷谱范围的包络；五个物理层及三种方法共用坐标和色标，总电荷单独确定。
    for (int i_layer = 0; i_layer < kCharges; ++i_layer) {
        xy_lower[i_layer] = std::min(charge_lower[0][i_layer], charge_lower[1][i_layer]);
        xy_upper[i_layer] = std::max(charge_upper[0][i_layer], charge_upper[1][i_layer]);
        for (int i_method : vec_layered_methods) {
            TH2D h2_xy_peak("charge_xy_peak", "", 100, xy_lower[i_layer], xy_upper[i_layer], 100, xy_lower[i_layer], xy_upper[i_layer]);
            h2_xy_peak.SetDirectory(nullptr);
            for (const auto& pair : vec_charge_xy_pairs[i_method][i_layer])
                h2_xy_peak.Fill(pair[0], pair[1]);
            xy_peaks[i_layer == kLayers] = std::max(xy_peaks[i_layer == kLayers], h2_xy_peak.GetMaximum());
        }
    }
    for (int i_method : vec_layered_methods) {
        TCanvas c_canvas(Form("charge_X_vs_Y_%s", methods[i_method]), "X vs Y reconstructed charge", 1500, 1000);
        c_canvas.Divide(3, 2);
        for (int i_layer = 0; i_layer < kCharges; ++i_layer) {
            c_canvas.cd(i_layer + 1);
            gPad->SetLeftMargin(.16);
            gPad->SetRightMargin(.17);
            gPad->SetBottomMargin(.13);
            const std::string title = i_layer == kLayers ? Form("Total charge: %s", labels[i_method]) : Form("Layer %d: %s", i_layer, labels[i_method]);
            TH2D h2_charge_xy(Form("charge_xy_m%d_k%d", i_method, i_layer),
                           Form("%s;Q_{reco,X} [avalanche electrons];Q_{reco,Y} [avalanche electrons];Events / bin", title.c_str()),
                           100, xy_lower[i_layer], xy_upper[i_layer], 100, xy_lower[i_layer], xy_upper[i_layer]);
            h2_charge_xy.SetDirectory(nullptr);
            h2_charge_xy.SetStats(false);
            h2_charge_xy.GetXaxis()->SetTitleSize(.035);
            h2_charge_xy.GetYaxis()->SetTitleSize(.035);
            h2_charge_xy.GetYaxis()->SetTitleOffset(1.6);
            h2_charge_xy.GetZaxis()->SetTitleSize(.03);
            h2_charge_xy.SetMinimum(0.);
            h2_charge_xy.SetMaximum(std::max(1., xy_peaks[i_layer == kLayers]));
            int outside = 0;
            for (const auto& pair : vec_charge_xy_pairs[i_method][i_layer]) {
                h2_charge_xy.Fill(pair[0], pair[1]);
                if (pair[0] < xy_lower[i_layer] || pair[0] >= xy_upper[i_layer] ||
                    pair[1] < xy_lower[i_layer] || pair[1] >= xy_upper[i_layer])
                    ++outside;
            }
            h2_charge_xy.DrawCopy("COLZ");
            TLine line_diagonal(xy_lower[i_layer], xy_lower[i_layer], xy_upper[i_layer], xy_upper[i_layer]);
            line_diagonal.SetLineStyle(2);
            line_diagonal.DrawClone();
            TLatex tex_text;
            tex_text.SetNDC();
            tex_text.SetTextSize(.028);
            tex_text.DrawLatex(.14, .84, Form("N = %zu, outside = %d", vec_charge_xy_pairs[i_method][i_layer].size(), outside));
        }
        c_canvas.Write();
    }

    if (!single_method) {
        std::set<int> validation_events;
        for (const auto& entry : truth_by_event)
            if (entry.first.second == 0)
                validation_events.insert(entry.first.first);
        DrawGarfieldPrimaryIonization(config.at("inputFile").get<std::string>().c_str(), validation_events, file_output);
    }
    t_summary.Write();
    TNamed("residual_line_fit_definition", "r=Qreco-QMC=a+bQ; unweighted OLS of all finite successful validation event pairs, including display overflow; axis 0 MC / 1 reco; slope dimensionless; line and coefficients stored only inside existing canvases; parameter errors assume independent homoscedastic residuals").Write();
    if (auto* delta = file_input.Get<TParameter<int>>("delta_electron_transport"))
        delta->Write("delta_electron_transport");
    TNamed("source_file", analysis_file).Write();
    if (single_method)
        TNamed("method", single_method).Write();
    if (common_axes)
        TNamed("common_binning_file", common_axes->source.c_str()).Write();
    TNamed("configuration", named_configuration->GetTitle()).Write();
    TNamed("display_range", "Charge spectra: union of MC and reconstructed 0.5%-99.5% ranges; residual: symmetric union of median +/- 5*scale, rounded axes; five physical layers share x/y ranges and bins, total separate; out-of-range samples retained").Write();
    TNamed("charge_vs_residual_definition", "x=Qreco, y=Qreco-QMC [electrons]; paired finite successful validation samples; 100x100 bins; ranges match 1D charge/residual plots; common axes and linear color scale across methods and five layers, total separate; out-of-range pairs retained in underflow/overflow").Write();
    TNamed("truth_charge_vs_residual_definition", "x=QMC, y=Qreco-QMC [electrons]; finite successful validation pairs; x range 0 to charge spectrum upper limit, y range matches residual plot; 100x100 bins; black points: mean residual in 20 equal QMC bins, ROOT TProfile mean errors, includes residuals outside displayed y range; total uses event sums").Write();
    TNamed("charge_xy_definition", "x=Qreco_X, y=Qreco_Y [avalanche electrons]; match by event and method, both directions successful validation only; finite paired layer charges; total=sum of five layers per direction; 100x100 bins; common X/Y axes from union of charge spectrum ranges; common color scale across methods and physical layers, total separate; dashed line X=Y; overflow pairs retained").Write();
    TNamed("waveform_integral_definition", "Total charge only: I=sampleInterval*sum(observed); preserve sign; apply same configured wave residual mean subtraction as solvers (n_strips times per-strip mean, once for total-wave input); calibrate c=sum_train(I*QMC)/sum_train(I^2) separately for each direction and input condition; Qint=c*I; validation events excluded from calibration; curves and fit parameters saved only in canvases").Write();
    TNamed("waveform_peak_definition", "Total charge only: P=max sampled summed waveform, after same configured wave mean subtraction; not sum of strip maxima, no absolute value, no clipping, no interpolation; cP=sum_train(P*QMC)/sum_train(P^2) per direction and input condition; Qpeak=cP*P; independent validation; curves and coefficients only in canvases").Write();
    TNamed("total_charge_definition", "layer=-1: sum of 5 reconstructed charges minus sum of MC charges, fitted event by event").Write();
    TNamed("gaussian_definition", "Core fit: median +/- 2*(q84-q16)/2; 180 bins across median +/- 5*scale; direct statistics keep all finite residuals").Write();
    file_output.Close();
}

} // namespace SimAnalysis

#endif
