#include "../../../analysis/sim/public/SimulationResponse.h"
#include <TSystem.h>
#include <TNamed.h>
#include <TParameter.h>
#include <array>
#include <fstream>
#include <iostream>
#include <nlohmann/json.hpp>
#include <random>

// 研究目的：先按方向合并各条波形，再求解事件五层电荷，检验重建相对 MC 真值的偏差与涨落。
// 【求解目标】每个方向的五层总量向量 Q；全事例总电荷标量 Qtotal=sum_k Q(k) 由绘图宏统计。
// 输入要求：五层、140点、5 ns；types=0/1，波形与 types 等长。
// usePreShapedWaveforms=true 时读取细网格整形后保存的 waveforms_conv 及同源整形模板。
// tier_avalanche_ne 为五层真实雪崩电子数；模板使用全条原始单位雪崩电子响应。
// simulation_metadata 含 theta/phi 和 bool 类型的 deltaElectron。
// 配置字段见同目录 README；至少读取4个事件，前半训练，后半独立评价。
// 时间单位 ns，原始窗口 700 ns；输入波形乘 waveformScale，Y 翻转极性后与模板一致。
// ADC噪声加在全条求和、整形采样后的总波形上，每个采样点仅加一次，不是逐条加噪再求和。
void garfield_total_charge_analysis(const char* config_file) {
    using namespace SimAnalysis;
    using SimWaveform::nLayers;
    using SimWaveform::nRawPoints;
    // 共同输入为同一含噪观测：GLS_signed 不限制电荷正负，GLS_clipped 对其逐层截零，NNLS 独立非负求解。
    const char* methods[]{"GLS_signed", "GLS_clipped", "NNLS"};

    // ===== 1. 读取配置、全条模板与模拟事件 =====
    std::ifstream file_configuration(config_file);
    if (!file_configuration)
        throw std::runtime_error("Cannot read charge configuration");
    auto config = nlohmann::json::parse(file_configuration);
    if (!config.contains("subtractWaveResidualMean"))
        config["subtractWaveResidualMean"] = false;
    TFile file_input(config.at("inputFile").get<std::string>().c_str(), "READ");
    auto* t_events = file_input.Get<TTree>("tree");
    auto* t_metadata = file_input.Get<TTree>("simulation_metadata");
    if (file_input.IsZombie() || !t_events || !t_metadata)
        throw std::runtime_error("Cannot read charge events");
    double theta = 0., phi = 0.;
    bool is_delta_electron = false;
    t_metadata->SetBranchAddress("theta", &theta);
    t_metadata->SetBranchAddress("phi", &phi);
    t_metadata->SetBranchAddress("deltaElectron", &is_delta_electron);
    if (t_metadata->GetEntry(0) <= 0)
        throw std::runtime_error("Cannot read charge geometry");
    t_metadata->ResetBranchAddresses();
    const int n_entries = config.at("nEvents").get<int>() > 0
        ? std::min<Long64_t>(config.at("nEvents").get<int>(), t_events->GetEntries()) : t_events->GetEntries();
    const int n_training = n_entries / 2;
    const auto total_templates = ReadMeanTemplates(config.at("templateDirectory").get<std::string>(), nLayers,
                                         true, config.at("waveformScale").get<double>(), true);
    SimWaveform::ShapingSetting electronics;
    electronics.sampleDt = config.at("electronics").at("sampleInterval").get<double>();
    for (const auto& component : config.at("electronics").at("components"))
        electronics.components.push_back({component.at("n").get<int>(), component.at("tau").get<double>(),
                                           component.at("weight").get<double>()});
    const bool use_pre_shaped_waveforms = config.value("usePreShapedWaveforms", false);
    const char* waveform_branch = use_pre_shaped_waveforms ? "waveforms_conv" : "waveforms";
    if (use_pre_shaped_waveforms &&
        (!file_input.Get<TNamed>("shaped_waveform_source") || !t_events->GetBranch(waveform_branch) ||
         electronics.components.size() != 1 || electronics.components.front().n != 1 ||
         electronics.components.front().tau != 50. || electronics.components.front().weight != 1.))
        throw std::runtime_error("Pre-shaped replay requires n=1, tau=50 ns and validated waveforms_conv");
    auto response = SimWaveform::BuildResponse(electronics, total_templates);
    // 预整形输入只取 ADC 时刻。原始输入沿用 H 做整形与采样。
    const TMatrixD mat_waveform_sampling = use_pre_shaped_waveforms
        ? SimWaveform::BuildShapedSampling(electronics.sampleDt) : response.H;
    const auto& mat_unit_response = use_pre_shaped_waveforms ? total_templates.AunitConv : total_templates.Aunit;
    // 总波形按雪崩电子数展开：A 是 Nsample×5，Q 的单位为电子数，而非平均模板的幅度系数。
    for (int i_axis = 0; i_axis < 2; ++i_axis)
        response.A[i_axis] = mat_waveform_sampling * mat_unit_response[i_axis];

    int event = 0;
    std::vector<int>* vec_types = nullptr;
    std::vector<std::vector<double>>* vec_waveforms = nullptr;
    std::vector<Long64_t>* vec_avalanche = nullptr;
    t_events->SetBranchStatus("*", 0);
    for (const char* name : {"event", "types", waveform_branch, "tier_avalanche_ne"})
        t_events->SetBranchStatus(name, 1);
    t_events->SetBranchAddress("event", &event);
    t_events->SetBranchAddress("types", &vec_types);
    t_events->SetBranchAddress(waveform_branch, &vec_waveforms);
    t_events->SetBranchAddress("tier_avalanche_ne", &vec_avalanche);

    // ===== 2. 用训练样本构建总波形残差协方差及 GLS 矩阵 =====
    // 【已知条件】训练事件的五层 MC 雪崩电子数；X/Y 分别统计，不混合两个方向。
    // waveResiduals[d]：Ntraining×140，每行是 sum_strips(inputWaveform)-Aunit*QMC。
    TMatrixD mat_wave_residuals[2]{TMatrixD(n_training, nRawPoints), TMatrixD(n_training, nRawPoints)};
    TVectorD vec_input_waveform[2]{TVectorD(nRawPoints), TVectorD(nRawPoints)};
    for (int i_entry = 0; i_entry < n_training; ++i_entry) {
        if (t_events->GetEntry(i_entry) <= 0)
            throw std::runtime_error("Cannot read charge training event");
        for (auto& vec_wave : vec_input_waveform)
            vec_wave.Zero();
        for (size_t i_strip = 0; i_strip < vec_types->size(); ++i_strip)
            for (int i_sample = 0; i_sample < nRawPoints; ++i_sample)
                vec_input_waveform[vec_types->at(i_strip)](i_sample) += vec_waveforms->at(i_strip)[i_sample] *
                    config.at("waveformScale").get<double>() * (vec_types->at(i_strip) ? -1. : 1.);
        for (int i_axis = 0; i_axis < 2; ++i_axis)
            for (int i_sample = 0; i_sample < nRawPoints; ++i_sample) {
                mat_wave_residuals[i_axis](i_entry, i_sample) = vec_input_waveform[i_axis](i_sample);
                for (int i_layer = 0; i_layer < nLayers; ++i_layer)
                    mat_wave_residuals[i_axis](i_entry, i_sample) -= mat_unit_response[i_axis](i_sample, i_layer) * vec_avalanche->at(i_layer);
            }
    }
    // Vwave[d]：Nsample×Nsample，模型残差协方差加 ADC 方差；M[d]：5×Nsample，Q=M*y。
    TMatrixD mat_v_wave[2];
    TVectorD vec_wave_residual_mean[2];
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        const TMatrixD mat_shaped_residuals = mat_wave_residuals[i_axis] * TMatrixD(TMatrixD::kTransposed, mat_waveform_sampling);
        // 均值和协方差均来自前半训练样本的MC波形残差，单位为缩放后整形采样幅度。
        // ADC噪声均值为零；这里只估计模型残差均值，不把训练时的随机ADC噪声均值扣入修正。
        const TVectorD vec_mean = Mean(mat_shaped_residuals);
        vec_wave_residual_mean[i_axis].ResizeTo(vec_mean);
        vec_wave_residual_mean[i_axis] = vec_mean;
        const TMatrixD mat_covariance = Covariance(mat_shaped_residuals);
        response.Vwave[i_axis].ResizeTo(mat_covariance);
        response.Vwave[i_axis] = mat_covariance; // 模板涨落的波形残差协方差，不含人为ADC噪声。
        mat_v_wave[i_axis].ResizeTo(mat_covariance);
        mat_v_wave[i_axis] = mat_covariance;
        for (int i_sample = 0; i_sample < mat_v_wave[i_axis].GetNrows(); ++i_sample)
            mat_v_wave[i_axis](i_sample, i_sample) += std::pow(config.at("adcSigma").get<double>(), 2);
        const auto gls = StableWhiten(response.A[i_axis], mat_v_wave[i_axis]);
        response.M[i_axis].ResizeTo(gls.M);
        response.M[i_axis] = gls.M;
    }

    // ===== 3. 同一总波形重建三种电荷，逐事件保存真值与残差 =====
    const std::string output_path = config.at("outputFile").get<std::string>();
    gSystem->mkdir(gSystem->DirName(output_path.c_str()), true);
    TFile file_output(output_path.c_str(), "RECREATE");
    if (file_output.IsZombie())
        throw std::runtime_error("Cannot create charge output");
    TTree t_observations("waveforms", "One summed observation per event/direction; truth in avalanche electrons");
    TTree t_charges("charges", "Three methods on the same summed waveform; reconstructed minus MC truth");
    int direction = 0, method = 0;
    bool is_calibration = false, is_success = false;
    double truth[nLayers]{}, charge[nLayers]{}, residual[nLayers]{}, relative_residual[nLayers]{}, wave_res_rms = 0.;
    std::vector<double> vec_observed_samples;
    t_observations.Branch("event", &event);
    t_observations.Branch("direction", &direction);
    t_observations.Branch("calibration", &is_calibration);
    t_observations.Branch("truth_ne", truth, "truth_ne[5]/D");
    t_observations.Branch("observed", &vec_observed_samples);
    t_charges.Branch("event", &event);
    t_charges.Branch("direction", &direction);
    t_charges.Branch("method", &method);
    t_charges.Branch("calibration", &is_calibration);
    t_charges.Branch("success", &is_success);
    t_charges.Branch("charge_ne", charge, "charge_ne[5]/D");
    t_charges.Branch("residual_ne", residual, "residual_ne[5]/D");
    t_charges.Branch("relative_residual", relative_residual, "relative_residual[5]/D");
    t_charges.Branch("wave_residual_rms", &wave_res_rms);
    TMatrixD mat_charge_samples[2][3], mat_truth_samples[2][3];
    int counts[2][3]{}, failures[2][3]{};
    for (int i_axis = 0; i_axis < 2; ++i_axis)
        for (int i_method = 0; i_method < 3; ++i_method) {
            mat_charge_samples[i_axis][i_method].ResizeTo(n_entries - n_training, nLayers);
            mat_truth_samples[i_axis][i_method].ResizeTo(n_entries - n_training, nLayers);
        }
    std::array<std::mt19937_64, 2> random_engines{{std::mt19937_64(config.at("noiseSeed").at(0).get<unsigned long long>()),
                                         std::mt19937_64(config.at("noiseSeed").at(1).get<unsigned long long>())}};
    std::normal_distribution<double> adc_noise[2];
    int example_event = 0;
    for (int i_entry = 0; i_entry < n_entries; ++i_entry) {
        if (i_entry % 1000 == 0)
            std::cout << "Charge reconstruction " << i_entry << "/" << n_entries << std::endl;
        if (t_events->GetEntry(i_entry) <= 0)
            throw std::runtime_error("Cannot read charge reconstruction event");
        is_calibration = i_entry < n_training;
        for (int i_layer = 0; i_layer < nLayers; ++i_layer)
            truth[i_layer] = vec_avalanche->at(i_layer);
        for (auto& vec_wave : vec_input_waveform)
            vec_wave.Zero();
        for (size_t i_strip = 0; i_strip < vec_types->size(); ++i_strip)
            for (int i_sample = 0; i_sample < nRawPoints; ++i_sample)
                vec_input_waveform[vec_types->at(i_strip)](i_sample) += vec_waveforms->at(i_strip)[i_sample] *
                    config.at("waveformScale").get<double>() * (vec_types->at(i_strip) ? -1. : 1.);
        for (direction = 0; direction < 2; ++direction) {
            TVectorD vec_observed = mat_waveform_sampling * vec_input_waveform[direction];
            for (int i_sample = 0; i_sample < vec_observed.GetNrows(); ++i_sample)
                vec_observed(i_sample) += config.at("adcSigma").get<double>() * adc_noise[direction](random_engines[direction]);
            vec_observed_samples.assign(vec_observed.GetMatrixArray(), vec_observed.GetMatrixArray() + vec_observed.GetNrows());
            t_observations.Fill();
            // 保留原始加噪观测；三种重建统一使用 y-mu_train，验证样本不参与mu_train估计。
            if (config.at("subtractWaveResidualMean").get<bool>())
                vec_observed -= vec_wave_residual_mean[direction];
            // 【核心答案】同一总波形分别得到三种五层电荷向量，不做逐条求解。
            TVectorD vec_reconstructed[3];
            vec_reconstructed[0].ResizeTo(nLayers);
            vec_reconstructed[0] = response.M[direction] * vec_observed;
            vec_reconstructed[1].ResizeTo(nLayers);
            vec_reconstructed[1] = vec_reconstructed[0];
            for (int i_layer = 0; i_layer < nLayers; ++i_layer)
                vec_reconstructed[1](i_layer) = std::max(0., vec_reconstructed[1](i_layer));
            bool is_nnls_success = true;
            try {
                const auto nnls_result = SolveNNLSLawHanson(vec_observed, response.A[direction]);
                vec_reconstructed[2].ResizeTo(nLayers);
                vec_reconstructed[2] = nnls_result.first; // 沿用现有无权NNLS，不使用Vwave白化。
            } catch (const std::runtime_error&) {
                is_nnls_success = false;
            }
            if (i_entry == n_training)
                example_event = event;
            // 三种方法分别处理与保存；同一方法的结果才参与后续统计。
            for (method = 0; method < 3; ++method) {
                is_success = (method != 2 || is_nnls_success) && Finite(vec_reconstructed[method]);
                wave_res_rms = std::numeric_limits<double>::quiet_NaN();
                for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                    charge[i_layer] = is_success ? vec_reconstructed[method](i_layer) : std::numeric_limits<double>::quiet_NaN();
                    residual[i_layer] = charge[i_layer] - truth[i_layer];
                    relative_residual[i_layer] = truth[i_layer] > 0. ? residual[i_layer] / truth[i_layer] : std::numeric_limits<double>::quiet_NaN();
                    if (!is_calibration && is_success) {
                        mat_charge_samples[direction][method](counts[direction][method], i_layer) = charge[i_layer];
                        mat_truth_samples[direction][method](counts[direction][method], i_layer) = truth[i_layer];
                    }
                }
                if (is_success) {
                    const TVectorD vec_wave_res = vec_observed - response.A[direction] * vec_reconstructed[method];
                    // Norm2Sqr() 等价于各采样点波形残差的平方和，不修改 waveRes。
                    wave_res_rms = std::sqrt(vec_wave_res.Norm2Sqr() / vec_wave_res.GetNrows());
                }
                if (!is_calibration) {
                    if (is_success)
                        ++counts[direction][method];
                    else ++failures[direction][method];
                }
                t_charges.Fill();
            }
        }
    }
    t_events->ResetBranchAddresses();
    delete vec_types;
    delete vec_waveforms;
    delete vec_avalanche;

    // ===== 4. 独立验证样本的逐层残差统计与层间协方差 =====
    TTree t_summary("summary", "Validation charge statistics, charge in avalanche electrons");
    int layer = 0, events = 0, failed_events = 0, relative_events = 0, negative_events = 0, zero_events = 0;
    double bias = 0., sd = 0., rmse = 0., relative_bias = 0., relative_sd = 0., relative_rmse = 0.;
    t_summary.Branch("direction", &direction);
    t_summary.Branch("method", &method);
    t_summary.Branch("layer", &layer);
    t_summary.Branch("events", &events);
    t_summary.Branch("failed_events", &failed_events);
    t_summary.Branch("negative_events", &negative_events);
    t_summary.Branch("zero_events", &zero_events);
    t_summary.Branch("bias_ne", &bias);
    t_summary.Branch("std_ne", &sd);
    t_summary.Branch("rmse_ne", &rmse);
    t_summary.Branch("relative_events", &relative_events);
    t_summary.Branch("relative_bias", &relative_bias);
    t_summary.Branch("relative_std", &relative_sd);
    t_summary.Branch("relative_rmse", &relative_rmse);
    // 【检验答案】验证事件的逐层重建减 MC 真值；此处协方差来自 MC 残差，不是波形拟合残差。
    ErrorStatistics statistics[2][3];
    TMatrixD mat_v_truth[2][3], mat_v_charge[2][3];
    for (direction = 0; direction < 2; ++direction)
        for (method = 0; method < 3; ++method) {
            if (counts[direction][method] < 2)
                throw std::runtime_error("Fewer than two successful charge validation events");
            mat_charge_samples[direction][method].ResizeTo(counts[direction][method], nLayers);
            mat_truth_samples[direction][method].ResizeTo(counts[direction][method], nLayers);
            const auto error_stats = SummarizeErrors(mat_charge_samples[direction][method], mat_truth_samples[direction][method]);
            auto& saved_stats = statistics[direction][method];
            saved_stats.bias.ResizeTo(error_stats.bias);
            saved_stats.bias = error_stats.bias;
            saved_stats.stddev.ResizeTo(error_stats.stddev);
            saved_stats.stddev = error_stats.stddev;
            saved_stats.rmse.ResizeTo(error_stats.rmse);
            saved_stats.rmse = error_stats.rmse;
            saved_stats.covariance.ResizeTo(error_stats.covariance);
            saved_stats.covariance = error_stats.covariance;
            saved_stats.correlation.ResizeTo(error_stats.correlation);
            saved_stats.correlation = error_stats.correlation;
            const auto mat_truth_covariance = Covariance(mat_truth_samples[direction][method]);
            const auto mat_charge_covariance = Covariance(mat_charge_samples[direction][method]);
            mat_v_truth[direction][method].ResizeTo(mat_truth_covariance);
            mat_v_truth[direction][method] = mat_truth_covariance;
            mat_v_charge[direction][method].ResizeTo(mat_charge_covariance);
            mat_v_charge[direction][method] = mat_charge_covariance;
            for (layer = 0; layer < nLayers; ++layer) {
                events = counts[direction][method];
                failed_events = failures[direction][method];
                negative_events = zero_events = relative_events = 0;
                bias = saved_stats.bias(layer);
                sd = saved_stats.stddev(layer);
                rmse = saved_stats.rmse(layer);
                double sum = 0., square = 0.;
                for (int i_event = 0; i_event < events; ++i_event) {
                    const double q = mat_charge_samples[direction][method](i_event, layer), q_truth = mat_truth_samples[direction][method](i_event, layer);
                    negative_events += q < 0.;
                    zero_events += q == 0.;
                    if (q_truth > 0.) {
                        const double res = (q - q_truth) / q_truth;
                        sum += res;
                        square += res * res;
                        ++relative_events;
                    }
                }
                relative_bias = relative_sd = relative_rmse = std::numeric_limits<double>::quiet_NaN();
                if (relative_events) {
                    relative_bias = sum / relative_events;
                    relative_rmse = std::sqrt(square / relative_events);
                    if (relative_events > 1)
                        relative_sd = std::sqrt(std::max(0., square - sum * sum / relative_events) / (relative_events - 1));
                }
                t_summary.Fill();
            }
        }

    // ===== 5. 保存数据树、数值矩阵和完整分析条件 =====
    t_observations.Write();
    t_charges.Write();
    t_summary.Write();
    response.H.Write("H");
    if (use_pre_shaped_waveforms)
        mat_waveform_sampling.Write("shaped_sampling");
    for (direction = 0; direction < 2; ++direction) {
        response.A[direction].Write(Form("A_%c", 'X' + direction));
        response.M[direction].Write(Form("M_%c", 'X' + direction));
        response.Vwave[direction].Write(Form("Vwave_model_%c", 'X' + direction));
        mat_v_wave[direction].Write(Form("Vwave_%c", 'X' + direction));
        vec_wave_residual_mean[direction].Write(Form("wave_residual_mean_%c", 'X' + direction));
        for (method = 0; method < 3; ++method) {
            mat_v_truth[direction][method].Write(Form("Vtruth_%c_%s", 'X' + direction, methods[method]));
            mat_v_charge[direction][method].Write(Form("Vcharge_%c_%s", 'X' + direction, methods[method]));
            statistics[direction][method].covariance.Write(Form("VchargeRes_%c_%s", 'X' + direction, methods[method]));
            Correlation(mat_v_truth[direction][method]).Write(Form("Rtruth_%c_%s", 'X' + direction, methods[method]));
            Correlation(mat_v_charge[direction][method]).Write(Form("Rcharge_%c_%s", 'X' + direction, methods[method]));
            statistics[direction][method].correlation.Write(Form("RchargeRes_%c_%s", 'X' + direction, methods[method]));
        }
    }
    TNamed("configuration", config.dump().c_str()).Write();
    TNamed("charge_definition", use_pre_shaped_waveforms
        ? "Total fine-grid shaped unit templates sampled at ADC times; Y flipped; Q in avalanche electrons"
        : "Avalanche electron count; total raw unit templates, Y flipped; no direct charge/bias calibration; optional training waveform residual mean subtraction in configuration").Write();
    TNamed("wave_residual_mean_definition", use_pre_shaped_waveforms
        ? "Training mean of sampled (summed shaped waveform - shaped unit response*QMC), before ADC noise"
        : "Mean of H*(summed raw waveform - Aunit*QMC) over training events only, before ADC noise; waveforms.observed retains original noisy waveform; all solvers optionally use observed-mean; A/M/Vwave unchanged").Write();
    TNamed("noise_definition", "Independent Gaussian noise on summed shaped waveform, once per sample; adcSigma is total RMS").Write();
    TNamed("methods", "0=GLS_signed, 1=GLS_clipped, 2=unweighted NNLS; charge residual=reco-MC; wave residual=solver input-fit; solver input=observed minus training mean when enabled").Write();
    TParameter<int>("analyzed_events", n_entries).Write();
    TParameter<int>("training_events", n_training).Write();
    TParameter<int>("delta_electron_transport", is_delta_electron).Write();
    TParameter<int>("example_event", example_event).Write();
    TParameter<double>("theta_deg", theta).Write();
    TParameter<double>("phi_deg", phi).Write();
    file_output.Close();
    std::cout << "Saved charge analysis: " << output_path << std::endl;
}
