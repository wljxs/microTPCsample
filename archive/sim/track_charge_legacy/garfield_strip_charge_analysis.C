#include "../../../analysis/sim/public/SimulationResponse.h"
#include <TSystem.h>
#include <TNamed.h>
#include <TParameter.h>
#include <array>
#include <fstream>
#include <iostream>
#include <nlohmann/json.hpp>
#include <random>

// 研究目的：先逐条求解五层电荷，再按事件和方向相加，检验重建相对 MC 真值的偏差与涨落。
// 【求解目标】每个方向的五层总量向量 Q；全事例总电荷标量 Qtotal=sum_k Q(k) 由绘图宏统计。
// 输入要求：五层、140点、5 ns；types=0/1，波形与 types 等长。
// usePreShapedWaveforms=true 时读取细网格整形后保存的 waveforms_conv 及同源整形模板。
// stripIDs与types对应；tier_avalanche_ne为事件五层真值，不假设有逐条MC真值。
// 中心条模板和mean_total的source_entries/total_ne必须来自同一批源事件。
// simulation_metadata 含 theta/phi 和 bool 类型的 deltaElectron。
// 配置字段见同目录 README；至少读取4个事件，前半训练，后半独立评价。
// 时间单位 ns，原始窗口 700 ns；输入波形乘 waveformScale，Y 翻转极性后与模板一致。
// 每条独立整形、采样、加ADC噪声并重建，再将各条电荷相加与事件真值比较。
void garfield_strip_charge_analysis(const char* config_file) {
    using namespace SimAnalysis;
    using SimWaveform::nLayers;
    using SimWaveform::nRawPoints;
    // 共同输入为同一含噪观测：GLS_signed 不限制电荷正负，GLS_clipped 对其逐层截零，NNLS 独立非负求解。
    const char* methods[]{"GLS_signed", "GLS_clipped", "NNLS"};

    // ===== 1. 读取配置、中心条模板与模拟事件 =====
    std::ifstream file_configuration(config_file);
    if (!file_configuration)
        throw std::runtime_error("Cannot read charge configuration");
    auto config = nlohmann::json::parse(file_configuration);
    if (config.value("useGLSNNLS", false))
        methods[2] = "GLSNNLS";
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
    const bool use_pre_shaped_waveforms = config.value("usePreShapedWaveforms", false);
    auto central_templates = ReadMeanTemplates(config.at("templateDirectory").get<std::string>(), nLayers,
                                     false, config.at("waveformScale").get<double>(), true);
    const auto& mat_central_mean = use_pre_shaped_waveforms ? central_templates.Aconv : central_templates.A;
    TVectorD vec_template_gain(nLayers);
    for (int i_axis = 0; i_axis < 2; ++i_axis)
        central_templates.Aunit[i_axis].ResizeTo(central_templates.A[i_axis]);
    for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
        const std::string path = config.at("templateDirectory").get<std::string>() + "/mean_total/mean_total" + std::to_string(i_layer) + ".root";
        TFile file_template(path.c_str(), "READ");
        auto* t_counts = file_template.Get<TTree>("tree_mean_total");
        if (file_template.IsZombie() || !t_counts)
            throw std::runtime_error("Cannot read template counts");
        Long64_t source_entries = 0, total_ne = 0;
        t_counts->SetBranchAddress("source_entries", &source_entries);
        t_counts->SetBranchAddress("total_ne", &total_ne);
        if (t_counts->GetEntry(0) <= 0)
            throw std::runtime_error("Cannot read template gain");
        // 中心条均值包含ne=0事件；这里只取计数，A的波形仍完全来自中心条。
        vec_template_gain(i_layer) = double(total_ne) / source_entries;
        // A/Aunit 均为 140×5；读取 A 的第 k 列只读视图并复制为独立向量，再除以该层平均雪崩电子数。
        // 可写列视图把 140 个归一化值写入 Aunit(:,k)，等价于 Aunit(i,k)=A(i,k)/templateGain(k)，A 保持原值。
        for (int i_axis = 0; i_axis < 2; ++i_axis) {
            TVectorD vec_unit_response(TMatrixDColumn_const(mat_central_mean[i_axis], i_layer));
            // 保留逐点除法顺序，避免改乘倒数的舍入差异影响后续小样本 Gaussian 拟合。
            for (int i_sample = 0; i_sample < nRawPoints; ++i_sample)
                vec_unit_response(i_sample) /= vec_template_gain(i_layer);
            TMatrixDColumn(central_templates.Aunit[i_axis], i_layer) = vec_unit_response;
        }
    }
    SimWaveform::ShapingSetting electronics;
    electronics.sampleDt = config.at("electronics").at("sampleInterval").get<double>();
    for (const auto& component : config.at("electronics").at("components"))
        electronics.components.push_back({component.at("n").get<int>(), component.at("tau").get<double>(),
                                           component.at("weight").get<double>()});
    const char* waveform_branch = use_pre_shaped_waveforms ? "waveforms_conv" : "waveforms";
    if (use_pre_shaped_waveforms &&
        (!file_input.Get<TNamed>("shaped_waveform_source") || !t_events->GetBranch(waveform_branch) ||
         electronics.components.size() != 1 || electronics.components.front().n != 1 ||
         electronics.components.front().tau != 50. || electronics.components.front().weight != 1.))
        throw std::runtime_error("Pre-shaped replay requires n=1, tau=50 ns and validated waveforms_conv");
    auto response = SimWaveform::BuildResponse(electronics, central_templates);
    // 预整形输入只取 ADC 时刻。原始输入沿用 H 做整形与采样。
    const TMatrixD mat_waveform_sampling = use_pre_shaped_waveforms
        ? SimWaveform::BuildShapedSampling(electronics.sampleDt) : response.H;
    // A为Nsample×5的中心条单位电子响应，各条Q均为雪崩电子数。
    for (int i_axis = 0; i_axis < 2; ++i_axis)
        response.A[i_axis] = mat_waveform_sampling * central_templates.Aunit[i_axis];

    int event = 0;
    std::vector<int>* vec_types = nullptr;
    std::vector<int>* vec_strip_ids = nullptr;
    std::vector<std::vector<double>>* vec_waveforms = nullptr;
    std::vector<Long64_t>* vec_avalanche = nullptr;
    t_events->SetBranchStatus("*", 0);
    for (const char* name : {"event", "types", "stripIDs", waveform_branch, "tier_avalanche_ne"})
        t_events->SetBranchStatus(name, 1);
    t_events->SetBranchAddress("event", &event);
    t_events->SetBranchAddress("types", &vec_types);
    t_events->SetBranchAddress("stripIDs", &vec_strip_ids);
    t_events->SetBranchAddress(waveform_branch, &vec_waveforms);
    t_events->SetBranchAddress("tier_avalanche_ne", &vec_avalanche);

    // ===== 2. 用训练样本估计平均每条残差和 GLS 权重 =====
    // 【已知条件】训练事件的五层 MC 雪崩电子数；X/Y 分别统计，不混合两个方向。
    // waveResiduals[d]：Ntraining×140，每行是 sum_strips(inputWaveform)-Aunit*QMC。
    TMatrixD mat_wave_residuals[2]{TMatrixD(n_training, nRawPoints), TMatrixD(n_training, nRawPoints)};
    TVectorD vec_input_waveform[2]{TVectorD(nRawPoints), TVectorD(nRawPoints)};
    Long64_t training_strips[2]{};
    for (int i_entry = 0; i_entry < n_training; ++i_entry) {
        if (t_events->GetEntry(i_entry) <= 0)
            throw std::runtime_error("Cannot read charge training event");
        for (auto& vec_wave : vec_input_waveform)
            vec_wave.Zero();
        for (size_t i_strip = 0; i_strip < vec_types->size(); ++i_strip) {
            ++training_strips[vec_types->at(i_strip)];
            for (int i_sample = 0; i_sample < nRawPoints; ++i_sample)
                vec_input_waveform[vec_types->at(i_strip)](i_sample) += vec_waveforms->at(i_strip)[i_sample] *
                    config.at("waveformScale").get<double>() * (vec_types->at(i_strip) ? -1. : 1.);
        }
        for (int i_axis = 0; i_axis < 2; ++i_axis)
            for (int i_sample = 0; i_sample < nRawPoints; ++i_sample) {
                mat_wave_residuals[i_axis](i_entry, i_sample) = vec_input_waveform[i_axis](i_sample);
                for (int i_layer = 0; i_layer < nLayers; ++i_layer)
                    mat_wave_residuals[i_axis](i_entry, i_sample) -= central_templates.Aunit[i_axis](i_sample, i_layer) * vec_avalanche->at(i_layer);
            }
    }
    // Vwave[d]：Nsample×Nsample，模型残差协方差加 ADC 方差；M[d]：5×Nsample，Q=M*y。
    TMatrixD mat_v_wave[2];
    TVectorD vec_wave_residual_mean[2];
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        const TMatrixD mat_shaped_residuals = mat_wave_residuals[i_axis] * TMatrixD(TMatrixD::kTransposed, mat_waveform_sampling);
        // mu_strip 是采样后事件总残差的训练集累加值除以训练条数。
        // 只需各条真值之和，不虚构逐条真值，也不将总波形均值给每根条各扣一次。
        const TVectorD vec_mean = (double(n_training) / training_strips[i_axis]) * Mean(mat_shaped_residuals);
        vec_wave_residual_mean[i_axis].ResizeTo(vec_mean);
        vec_wave_residual_mean[i_axis] = vec_mean;
        const TMatrixD mat_covariance = Covariance(mat_shaped_residuals);
        response.Vwave[i_axis].ResizeTo(mat_covariance);
        response.Vwave[i_axis] = mat_covariance;
        // 沿用track：总残差协方差复用为逐条权重，不称为逐条实测协方差。
        mat_v_wave[i_axis].ResizeTo(mat_covariance);
        mat_v_wave[i_axis] = mat_covariance;
        for (int i_sample = 0; i_sample < mat_v_wave[i_axis].GetNrows(); ++i_sample)
            mat_v_wave[i_axis](i_sample, i_sample) += std::pow(config.at("adcSigma").get<double>(), 2);
        const auto gls = StableWhiten(response.A[i_axis], mat_v_wave[i_axis]);
        response.M[i_axis].ResizeTo(gls.M);
        response.M[i_axis] = gls.M;
    }

    // ===== 3. 逐条重建三种电荷，再按事件和方向汇总 =====
    const std::string output_path = config.at("outputFile").get<std::string>();
    gSystem->mkdir(gSystem->DirName(output_path.c_str()), true);
    TFile file_output(output_path.c_str(), "RECREATE");
    if (file_output.IsZombie())
        throw std::runtime_error("Cannot create charge output");
    TTree t_observations("waveforms", "One summed observation per event/direction; truth in avalanche electrons");
    TTree t_charges("charges", "Sum of separate strip reconstructions minus event MC truth");
    TTree t_strip_observations("strip_waveforms", "Noisy strips of the first validation event");
    TTree t_strip_charges("strip_charges", "Separate strip charge reconstruction; no per-strip truth assigned");
    int direction = 0, method = 0;
    bool is_calibration = false, is_success = false;
    double truth[nLayers]{}, charge[nLayers]{}, residual[nLayers]{}, relative_residual[nLayers]{}, wave_res_rms = 0.;
    std::vector<double> vec_observed_samples;
    std::vector<double> vec_strip_samples;
    int strip_id = 0, n_strips = 0;
    t_observations.Branch("event", &event);
    t_observations.Branch("direction", &direction);
    t_observations.Branch("calibration", &is_calibration);
    t_observations.Branch("truth_ne", truth, "truth_ne[5]/D");
    t_observations.Branch("observed", &vec_observed_samples);
    t_observations.Branch("n_strips", &n_strips);
    t_strip_observations.Branch("event", &event);
    t_strip_observations.Branch("direction", &direction);
    t_strip_observations.Branch("strip_id", &strip_id);
    t_strip_observations.Branch("observed", &vec_strip_samples);
    t_strip_charges.Branch("event", &event);
    t_strip_charges.Branch("direction", &direction);
    t_strip_charges.Branch("strip_id", &strip_id);
    t_strip_charges.Branch("method", &method);
    t_strip_charges.Branch("calibration", &is_calibration);
    t_strip_charges.Branch("success", &is_success);
    t_strip_charges.Branch("charge_ne", charge, "charge_ne[5]/D");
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
        TVectorD vec_observed_sum[2]{TVectorD(response.H.GetNrows()), TVectorD(response.H.GetNrows())};
        TVectorD vec_reconstructed_sum[2][3];
        bool is_solved[2][3]{{true, true, true}, {true, true, true}};
        int strip_counts[2]{};
        for (auto& vec_sum : vec_reconstructed_sum)
            for (auto& vec_q : vec_sum) {
                vec_q.ResizeTo(nLayers);
                vec_q.Zero();
            }
        for (size_t i_strip = 0; i_strip < vec_types->size(); ++i_strip) {
            direction = vec_types->at(i_strip);
            strip_id = vec_strip_ids->at(i_strip);
            ++strip_counts[direction];
            TVectorD vec_strip_input_waveform(nRawPoints);
            for (int i_sample = 0; i_sample < nRawPoints; ++i_sample)
                vec_strip_input_waveform(i_sample) = vec_waveforms->at(i_strip)[i_sample] * config.at("waveformScale").get<double>() * (direction ? -1. : 1.);
            TVectorD vec_observed = mat_waveform_sampling * vec_strip_input_waveform;
            for (int i_sample = 0; i_sample < vec_observed.GetNrows(); ++i_sample)
                vec_observed(i_sample) += config.at("adcSigma").get<double>() * adc_noise[direction](random_engines[direction]);
            vec_observed_sum[direction] += vec_observed;
            if (i_entry == n_training) {
                vec_strip_samples.assign(vec_observed.GetMatrixArray(), vec_observed.GetMatrixArray() + vec_observed.GetNrows());
                t_strip_observations.Fill();
            }
            // 每条只扣训练样本估计的平均每条残差；先逐条截零/NNLS，再相加。
            if (config.at("subtractWaveResidualMean").get<bool>())
                vec_observed -= vec_wave_residual_mean[direction];
            TVectorD vec_reconstructed[3];
            vec_reconstructed[0].ResizeTo(nLayers);
            vec_reconstructed[0] = response.M[direction] * vec_observed;
            vec_reconstructed[1].ResizeTo(nLayers);
            vec_reconstructed[1] = vec_reconstructed[0];
            for (int i_layer = 0; i_layer < nLayers; ++i_layer)
                vec_reconstructed[1](i_layer) = std::max(0., vec_reconstructed[1](i_layer));
            bool is_nnls_success = true;
            try {
                const auto nnls_result = config.value("useGLSNNLS", false)
                    ? SolveGLSNNLS(vec_observed, response.A[direction], mat_v_wave[direction])
                    : SolveNNLSLawHanson(vec_observed, response.A[direction]);
                vec_reconstructed[2].ResizeTo(nLayers);
                vec_reconstructed[2] = nnls_result.first; // 按配置选择无权NNLS或使用同一Vwave白化的非负GLS。
            } catch (const std::runtime_error&) {
                is_nnls_success = false;
            }
            // 三种方法分别处理与保存；同一方法的结果才参与后续统计。
            for (method = 0; method < 3; ++method) {
                is_success = (method != 2 || is_nnls_success) && Finite(vec_reconstructed[method]);
                if (is_success)
                    vec_reconstructed_sum[direction][method] += vec_reconstructed[method];
                else is_solved[direction][method] = false;
                for (int i_layer = 0; i_layer < nLayers; ++i_layer)
                    charge[i_layer] = is_success ? vec_reconstructed[method](i_layer) : std::numeric_limits<double>::quiet_NaN();
                t_strip_charges.Fill();
            }
        }
        if (i_entry == n_training)
            example_event = event;
        // 【核心答案】各方法分别得到 sum_strips(Qstrip)；截零/非负求解在相加之前完成。
        for (direction = 0; direction < 2; ++direction) {
            n_strips = strip_counts[direction];
            vec_observed_samples.assign(vec_observed_sum[direction].GetMatrixArray(),
                                   vec_observed_sum[direction].GetMatrixArray() + vec_observed_sum[direction].GetNrows());
            t_observations.Fill();
            TVectorD vec_solver_input_sum = vec_observed_sum[direction];
            if (config.at("subtractWaveResidualMean").get<bool>())
                vec_solver_input_sum -= double(n_strips) * vec_wave_residual_mean[direction];
            for (method = 0; method < 3; ++method) {
                is_success = is_solved[direction][method] && Finite(vec_reconstructed_sum[direction][method]);
                wave_res_rms = std::numeric_limits<double>::quiet_NaN();
                for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                    charge[i_layer] = is_success ? vec_reconstructed_sum[direction][method](i_layer) : std::numeric_limits<double>::quiet_NaN();
                    residual[i_layer] = charge[i_layer] - truth[i_layer];
                    relative_residual[i_layer] = truth[i_layer] > 0. ? residual[i_layer] / truth[i_layer] : std::numeric_limits<double>::quiet_NaN();
                    if (!is_calibration && is_success) {
                        mat_charge_samples[direction][method](counts[direction][method], i_layer) = charge[i_layer];
                        mat_truth_samples[direction][method](counts[direction][method], i_layer) = truth[i_layer];
                    }
                }
                if (is_success) {
                    const TVectorD vec_wave_res = vec_solver_input_sum - response.A[direction] * vec_reconstructed_sum[direction][method];
                    // Norm2Sqr() 等价于各采样点波形残差的平方和，不修改 vec_wave_res。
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
    delete vec_strip_ids;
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
    t_strip_observations.Write();
    t_strip_charges.Write();
    t_summary.Write();
    response.H.Write("H");
    if (use_pre_shaped_waveforms)
        mat_waveform_sampling.Write("shaped_sampling");
    vec_template_gain.Write("central_template_gain");
    for (direction = 0; direction < 2; ++direction) {
        response.A[direction].Write(Form("A_%c", 'X' + direction));
        response.M[direction].Write(Form("M_%c", 'X' + direction));
        response.Vwave[direction].Write(Form("Vwave_model_%c", 'X' + direction));
        mat_v_wave[direction].Write(Form("Vwave_%c", 'X' + direction));
        vec_wave_residual_mean[direction].Write(Form("wave_residual_mean_%c", 'X' + direction));
        TParameter<Long64_t>(Form("training_strips_%c", 'X' + direction), training_strips[direction]).Write();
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
        ? "Central-strip shaped unit response; each stored strip sampled, noised and solved; charges sum by direction; MC truth available only for event totals"
        : "Central-strip unit response; each stored strip independently shaped, sampled, noised and solved; charges sum by event/direction; event MC in avalanche electrons, no per-strip MC truth assigned").Write();
    TNamed("template_definition", use_pre_shaped_waveforms
        ? "Central shaped means divided by total_ne/source_entries from the same source events; A is the ADC-sampled unit response"
        : "Central raw means divided by total_ne/source_entries from same source events including ne=0; full-strip metadata used only for gain counts; A=H*central_unit").Write();
    TNamed("wave_residual_mean_definition", use_pre_shaped_waveforms
        ? "mu_strip=sum_train[sample(sum_strips shaped - central shaped unit response*QMC)]/N_train_strips, before ADC noise"
        : "mu_strip=sum_train[H*(sum_strips raw-central_unit*QMC)]/N_train_strips, before ADC noise; subtract once per input strip; signed event shift=-n_strips*M*mu_strip, event covariance can change").Write();
    TNamed("wave_covariance_definition", "Centered event-summed model residual covariance reused as strip GLS weight, as in track_analysis; not empirical individual-strip covariance; add per-strip ADC variance").Write();
    TNamed("noise_definition", "Independent ADC Gaussian noise per stored strip/sample; adcSigma is per-strip RMS; zero-signal hardware channels not added").Write();
    TNamed("methods", config.value("useGLSNNLS", false)
        ? "0=GLS_signed, 1=GLS_clipped per strip, 2=GLSNNLS per strip using Vwave; failed strip invalidates method/direction event"
        : "0=GLS_signed, 1=GLS_clipped per strip, 2=unweighted NNLS per strip; event residual=sum_strip_reco-event_MC; failed strip invalidates method/direction event").Write();
    TParameter<int>("analyzed_events", n_entries).Write();
    TParameter<int>("training_events", n_training).Write();
    TParameter<int>("delta_electron_transport", is_delta_electron).Write();
    TParameter<int>("example_event", example_event).Write();
    TParameter<double>("theta_deg", theta).Write();
    TParameter<double>("phi_deg", phi).Write();
    file_output.Close();
    std::cout << "Saved charge analysis: " << output_path << std::endl;
}
