#include "../../../../../../pubilc/SimulationResponse.h"
#include <TNamed.h>
#include <TParameter.h>
#include <array>
#include <fstream>
#include <iostream>
#include <nlohmann/json.hpp>
#include <random>
#include <TSystem.h>

// 准备共用的逐条含噪观测和训练标定，保留原始事例与条顺序。
// 输入要求：五层、140点、5 ns；types=0/1，波形与 types 等长。
// usePreShapedWaveforms=true 时读取细网格整形后保存的 waveforms_conv 及同源整形模板。
// stripIDs与types对应；tier_avalanche_ne为事件五层真值，不假设有逐条MC真值。
// 中心条模板和mean_total的source_entries/total_ne必须来自同一批源事件。
// simulation_metadata 含 theta/phi 和 bool 类型的 deltaElectron。
// 配置字段见 track README；至少读取4个事件，前半训练，后半独立评价。
// 时间单位 ns，原始窗口 700 ns；输入波形乘 waveformScale，Y 翻转极性后与模板一致。
// 每条独立整形、采样、加ADC噪声，保存扣除训练均值之前的观测。
// outputFile 指定一个新的结果文件；配置里的历史输出路径只用于原入口。
void garfield_strip_charge_prepare_AIinit(const char* config_file, const char* output_file) {
    using namespace SimAnalysis;
    constexpr int kLayers = SimWaveform::nLayers;
    constexpr int kRawPoints = SimWaveform::nRawPoints;

    // ===== 1. 读取配置、中心条模板与模拟事件 =====
    std::ifstream configuration(config_file);
    if (!configuration)
        throw std::runtime_error("Cannot read charge configuration");
    auto config = nlohmann::json::parse(configuration);
    config["outputFile"] = output_file;
    config.erase("useGLSNNLS"); // 求解方法由下游选择。
    if (!config.contains("subtractWaveResidualMean"))
        config["subtractWaveResidualMean"] = false;
    TFile input(config.at("inputFile").get<std::string>().c_str(), "READ");
    auto* tree = input.Get<TTree>("tree");
    auto* metadata = input.Get<TTree>("simulation_metadata");
    if (input.IsZombie() || !tree || !metadata)
        throw std::runtime_error("Cannot read charge events");
    double theta = 0., phi = 0.;
    bool has_delta_electron = false;
    if (metadata->SetBranchAddress("theta", &theta) < 0 || metadata->SetBranchAddress("phi", &phi) < 0 ||
        metadata->SetBranchAddress("deltaElectron", &has_delta_electron) < 0 || metadata->GetEntry(0) <= 0)
        throw std::runtime_error("Cannot read charge geometry");
    metadata->ResetBranchAddresses();
    const int n_entries = config.at("nEvents").get<int>() > 0
        ? std::min<Long64_t>(config.at("nEvents").get<int>(), tree->GetEntries()) : tree->GetEntries();
    if (n_entries < 4)
        throw std::runtime_error("At least four charge events are required");
    const int n_training = n_entries / 2;
    const bool use_pre_shaped_waveforms = config.value("usePreShapedWaveforms", false);
    auto central = ReadMeanTemplates(config.at("templateDirectory").get<std::string>(), kLayers,
                                     false, config.at("waveformScale").get<double>(), true);
    const auto& central_mean = use_pre_shaped_waveforms ? central.Aconv : central.A;
    TVectorD template_gain(kLayers);
    for (int i_dir = 0; i_dir < 2; ++i_dir)
        central.Aunit[i_dir].ResizeTo(central.A[i_dir]);
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        const std::string path = config.at("templateDirectory").get<std::string>() + "/mean_total/mean_total" + std::to_string(i_layer) + ".root";
        TFile template_input(path.c_str(), "READ");
        auto* counts = template_input.Get<TTree>("tree_mean_total");
        if (template_input.IsZombie() || !counts)
            throw std::runtime_error("Cannot read template counts");
        Long64_t source_entries = 0, total_ne = 0;
        if (counts->SetBranchAddress("source_entries", &source_entries) < 0 ||
            counts->SetBranchAddress("total_ne", &total_ne) < 0 || counts->GetEntry(0) <= 0 ||
            source_entries <= 0 || total_ne <= 0)
            throw std::runtime_error("Cannot read template gain");
        // 中心条均值包含ne=0事件；这里只取计数，A的波形仍完全来自中心条。
        template_gain(i_layer) = double(total_ne) / source_entries;
        // A/Aunit 均为 140×5；读取 A 的第 k 列只读视图并复制为独立向量，再除以该层平均雪崩电子数。
        // 可写列视图把 140 个归一化值写入 Aunit(:,k)，等价于 Aunit(i,k)=A(i,k)/templateGain(k)，A 保持原值。
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            TVectorD unit_response(TMatrixDColumn_const(central_mean[i_dir], i_layer));
            // 保留逐点除法顺序，避免改乘倒数的舍入差异影响后续小样本 Gaussian 拟合。
            for (int i_sample = 0; i_sample < kRawPoints; ++i_sample)
                unit_response(i_sample) /= template_gain(i_layer);
            TMatrixDColumn(central.Aunit[i_dir], i_layer) = unit_response;
        }
    }
    SimWaveform::ShapingSetting electronics;
    electronics.sampleDt = config.at("electronics").at("sampleInterval").get<double>();
    for (const auto& component : config.at("electronics").at("components"))
        electronics.components.push_back({component.at("n").get<int>(), component.at("tau").get<double>(),
                                           component.at("weight").get<double>()});
    const char* waveform_branch = use_pre_shaped_waveforms ? "waveforms_conv" : "waveforms";
    if (use_pre_shaped_waveforms &&
        (!input.Get<TNamed>("shaped_waveform_source") || !tree->GetBranch(waveform_branch) ||
         electronics.components.size() != 1 || electronics.components.front().n != 1 ||
         electronics.components.front().tau != 50. || electronics.components.front().weight != 1.))
        throw std::runtime_error("Pre-shaped replay requires n=1, tau=50 ns and validated waveforms_conv");
    auto response = SimWaveform::BuildResponse(electronics, central);
    // 预整形输入只取 ADC 时刻。原始输入沿用 H 做整形与采样。
    const TMatrixD waveform_sampling = use_pre_shaped_waveforms
        ? SimWaveform::BuildShapedSampling(electronics.sampleDt) : response.H;
    // A为Nsample×5的中心条单位电子响应，各条Q均为雪崩电子数。
    for (int i_dir = 0; i_dir < 2; ++i_dir)
        response.A[i_dir] = waveform_sampling * central.Aunit[i_dir];

    int event = 0;
    std::vector<int>* types = nullptr;
    std::vector<int>* strip_ids = nullptr;
    std::vector<std::vector<double>>* waveforms = nullptr;
    std::vector<Long64_t>* avalanche = nullptr;
    tree->SetBranchStatus("*", 0);
    for (const char* name : {"event", "types", "stripIDs", waveform_branch, "tier_avalanche_ne"})
        tree->SetBranchStatus(name, 1);

    if (tree->SetBranchAddress("event", &event) < 0 || tree->SetBranchAddress("types", &types) < 0 ||
        tree->SetBranchAddress("stripIDs", &strip_ids) < 0 || tree->SetBranchAddress(waveform_branch, &waveforms) < 0 ||
        tree->SetBranchAddress("tier_avalanche_ne", &avalanche) < 0)
        throw std::runtime_error("Missing or incompatible charge input branches");

    // ===== 2. 用训练样本估计平均每条残差和 GLS 权重 =====
    // 【已知条件】训练事件的五层 MC 雪崩电子数；X/Y 分别统计，不混合两个方向。
    // waveResiduals[d]：Ntraining×140，每行是 sum_strips(inputWaveform)-Aunit*QMC。
    TMatrixD wave_residuals[2]{TMatrixD(n_training, kRawPoints), TMatrixD(n_training, kRawPoints)};
    TVectorD input_waveform[2]{TVectorD(kRawPoints), TVectorD(kRawPoints)};
    Long64_t training_strips[2]{};

    auto read_event = [&](int i_entry) {
        if (tree->GetEntry(i_entry) <= 0 || !types || !strip_ids || !waveforms || !avalanche ||
            types->size() != strip_ids->size() || types->size() != waveforms->size() || avalanche->size() != kLayers)
            throw std::runtime_error("Invalid charge event at input entry " + std::to_string(i_entry));
        for (size_t i_strip = 0; i_strip < types->size(); ++i_strip)
            if (types->at(i_strip) < 0 || types->at(i_strip) > 1 || waveforms->at(i_strip).size() != kRawPoints)
                throw std::runtime_error("Invalid strip at input entry " + std::to_string(i_entry));
    };
    for (int i_entry = 0; i_entry < n_training; ++i_entry) {
        read_event(i_entry);
        for (auto& wave : input_waveform)
            wave.Zero();
        for (size_t i_strip = 0; i_strip < types->size(); ++i_strip) {
            ++training_strips[types->at(i_strip)];
            for (int i_sample = 0; i_sample < kRawPoints; ++i_sample)
                input_waveform[types->at(i_strip)](i_sample) += waveforms->at(i_strip)[i_sample] *
                    config.at("waveformScale").get<double>() * (types->at(i_strip) ? -1. : 1.);
        }
        for (int i_dir = 0; i_dir < 2; ++i_dir)
            for (int i_sample = 0; i_sample < kRawPoints; ++i_sample) {
                wave_residuals[i_dir](i_entry, i_sample) = input_waveform[i_dir](i_sample);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    wave_residuals[i_dir](i_entry, i_sample) -= central.Aunit[i_dir](i_sample, i_layer) * avalanche->at(i_layer);
            }
    }
    // Vwave[d]：Nsample×Nsample，模型残差协方差加每条 ADC 方差。
    TMatrixD mat_vwave[2];
    TVectorD wave_residual_mean[2];
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        const TMatrixD shaped_residuals = wave_residuals[i_dir] * TMatrixD(TMatrixD::kTransposed, waveform_sampling);
        // mu_strip 是采样后事件总残差的训练集累加值除以训练条数。
        // 只需各条真值之和，不虚构逐条真值，也不将总波形均值给每根条各扣一次。
        if (training_strips[i_dir] == 0)
            throw std::runtime_error("No training strips in one direction");
        const TVectorD mean = (double(n_training) / training_strips[i_dir]) * Mean(shaped_residuals);
        wave_residual_mean[i_dir].ResizeTo(mean);
        wave_residual_mean[i_dir] = mean;
        const TMatrixD covariance = Covariance(shaped_residuals);
        response.Vwave[i_dir].ResizeTo(covariance);
        response.Vwave[i_dir] = covariance;
        // 沿用track：总残差协方差复用为逐条权重，不称为逐条实测协方差。
        mat_vwave[i_dir].ResizeTo(covariance);
        mat_vwave[i_dir] = covariance;
        for (int i_sample = 0; i_sample < mat_vwave[i_dir].GetNrows(); ++i_sample)
            mat_vwave[i_dir](i_sample, i_sample) += std::pow(config.at("adcSigma").get<double>(), 2);

    }

    // ===== 3. 生成一次含噪观测，按事例保存原有条顺序 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "NEW");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create prepared strip input: " + std::string(output_file));
    TTree observations("observations", "One event per row; observed is strip-major, before mean subtraction");
    bool is_calibration = false;
    double truth[kLayers]{};
    std::vector<double> observed_samples;
    observations.Branch("event", &event);
    observations.Branch("calibration", &is_calibration);
    observations.Branch("truth_ne", truth, "truth_ne[5]/D");
    observations.Branch("types", &types);
    observations.Branch("strip_ids", &strip_ids);
    observations.Branch("observed", &observed_samples);
    std::array<std::mt19937_64, 2> random{{std::mt19937_64(config.at("noiseSeed").at(0).get<unsigned long long>()),
                                         std::mt19937_64(config.at("noiseSeed").at(1).get<unsigned long long>())}};
    std::normal_distribution<double> adc_noise[2];
    const double waveformScale = config.at("waveformScale").get<double>();
    const double adc_sigma = config.at("adcSigma").get<double>();
    for (int i_entry = 0; i_entry < n_entries; ++i_entry) {
        read_event(i_entry);
        is_calibration = i_entry < n_training;
        std::copy(avalanche->begin(), avalanche->end(), truth);
        observed_samples.clear();
        for (size_t i_strip = 0; i_strip < types->size(); ++i_strip) {
            const int direction = types->at(i_strip);
            TVectorD strip_input_waveform(kRawPoints);
            for (int i_sample = 0; i_sample < kRawPoints; ++i_sample)
                strip_input_waveform(i_sample) = waveforms->at(i_strip)[i_sample] * waveformScale * (direction ? -1. : 1.);
            TVectorD observed = waveform_sampling * strip_input_waveform;
            for (int i_sample = 0; i_sample < observed.GetNrows(); ++i_sample)
                observed(i_sample) += adc_sigma * adc_noise[direction](random[direction]);
            observed_samples.insert(observed_samples.end(), observed.GetMatrixArray(),
                                   observed.GetMatrixArray() + observed.GetNrows());
        }
        if (observations.Fill() < 0)
            throw std::runtime_error("Cannot write prepared strip observation");
    }

    // ===== 4. 保存观测、响应与训练残差统计 =====
    observations.Write();
    observations.ResetBranchAddresses();
    tree->ResetBranchAddresses();
    delete types;
    delete strip_ids;
    delete waveforms;
    delete avalanche;
    response.H.Write("H");
    if (use_pre_shaped_waveforms)
        waveform_sampling.Write("shaped_sampling");
    template_gain.Write("central_template_gain");
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        response.A[i_dir].Write(Form("A_%c", 'X' + i_dir));
        response.Vwave[i_dir].Write(Form("Vwave_model_%c", 'X' + i_dir));
        mat_vwave[i_dir].Write(Form("Vwave_%c", 'X' + i_dir));
        wave_residual_mean[i_dir].Write(Form("wave_residual_mean_%c", 'X' + i_dir));
        TParameter<Long64_t>(Form("training_strips_%c", 'X' + i_dir), training_strips[i_dir]).Write();
    }
    TNamed("configuration", config.dump().c_str()).Write();
    TNamed("definition", "Center-strip unit response; event-summed training MC residual covariance plus per-strip ADC variance; per-strip mean from training summed residual divided by training strip count; observations before mean subtraction, strip-major in original event order; event truth in avalanche electrons.").Write();
    TParameter<int>("analyzed_events", n_entries).Write();
    TParameter<int>("training_events", n_training).Write();
    TParameter<int>("delta_electron_transport", has_delta_electron).Write();
    TParameter<double>("theta_deg", theta).Write();
    TParameter<double>("phi_deg", phi).Write();
    TNamed("prepare_status", "success").Write();
    output.Close();
}
