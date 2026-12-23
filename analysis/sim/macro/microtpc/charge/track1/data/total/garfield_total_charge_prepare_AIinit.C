#include "../../../../../../pubilc/SimulationResponse.h"
#include <TNamed.h>
#include <TParameter.h>
#include <array>
#include <fstream>
#include <iostream>
#include <nlohmann/json.hpp>
#include <random>
#include <TSystem.h>

// 输入为五层模拟事件和全条平均模板。各方向先合并原条波形，再整形采样并加 ADC 噪声。
// usePreShapedWaveforms=true 时使用已整形的输入及模板，只执行采样。
// 前半事例训练，后半独立验证。训练标定和含噪观测写入同一准备文件。
void garfield_total_charge_prepare_AIinit(const char* config_file, const char* output_file) {
    using namespace SimAnalysis;
    constexpr int kLayers = SimWaveform::nLayers;
    constexpr int kRawPoints = SimWaveform::nRawPoints;

    // ===== 1. 读取配置、全条模板与模拟事件 =====
    std::ifstream configuration(config_file);
    if (!configuration)
        throw std::runtime_error("Cannot read charge configuration");
    auto config = nlohmann::json::parse(configuration);
    config["outputFile"] = output_file;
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
    const auto total = ReadMeanTemplates(config.at("templateDirectory").get<std::string>(), kLayers,
                                         true, config.at("waveformScale").get<double>(), true);
    SimWaveform::ShapingSetting electronics;
    electronics.sampleDt = config.at("electronics").at("sampleInterval").get<double>();
    for (const auto& component : config.at("electronics").at("components"))
        electronics.components.push_back({component.at("n").get<int>(), component.at("tau").get<double>(),
                                           component.at("weight").get<double>()});
    const bool use_pre_shaped_waveforms = config.value("usePreShapedWaveforms", false);
    const char* waveform_branch = use_pre_shaped_waveforms ? "waveforms_conv" : "waveforms";
    if (use_pre_shaped_waveforms &&
        (!input.Get<TNamed>("shaped_waveform_source") || !tree->GetBranch(waveform_branch) ||
         electronics.components.size() != 1 || electronics.components.front().n != 1 ||
         electronics.components.front().tau != 50. || electronics.components.front().weight != 1.))
        throw std::runtime_error("Pre-shaped replay requires n=1, tau=50 ns and validated waveforms_conv");
    auto response = SimWaveform::BuildResponse(electronics, total);
    // 预整形输入只取 ADC 时刻。原始输入沿用 H 做整形与采样。
    const TMatrixD waveform_sampling = use_pre_shaped_waveforms
        ? SimWaveform::BuildShapedSampling(electronics.sampleDt) : response.H;
    const auto& unit_response = use_pre_shaped_waveforms ? total.AunitConv : total.Aunit;
    // 总波形按雪崩电子数展开：A 是 Nsample×5，Q 的单位为电子数，而非平均模板的幅度系数。
    for (int i_dir = 0; i_dir < 2; ++i_dir)
        response.A[i_dir] = waveform_sampling * unit_response[i_dir];

    int event = 0;
    std::vector<int>* types = nullptr;
    std::vector<std::vector<double>>* waveforms = nullptr;
    std::vector<Long64_t>* avalanche = nullptr;
    tree->SetBranchStatus("*", 0);
    for (const char* name : {"event", "types", waveform_branch, "tier_avalanche_ne"})
        tree->SetBranchStatus(name, 1);
    if (tree->SetBranchAddress("event", &event) < 0 || tree->SetBranchAddress("types", &types) < 0 ||
        tree->SetBranchAddress(waveform_branch, &waveforms) < 0 || tree->SetBranchAddress("tier_avalanche_ne", &avalanche) < 0)
        throw std::runtime_error("Missing or incompatible charge input branches");

    // ===== 2. 用训练样本构建总波形残差均值和协方差 =====
    // 【已知条件】训练事件的五层 MC 雪崩电子数；X/Y 分别统计，不混合两个方向。
    // waveResiduals[d]：Ntraining×140，每行是 sum_strips(inputWaveform)-Aunit*QMC。
    TMatrixD wave_residuals[2]{TMatrixD(n_training, kRawPoints), TMatrixD(n_training, kRawPoints)};
    TVectorD input_waveform[2]{TVectorD(kRawPoints), TVectorD(kRawPoints)};
    const double waveformScale = config.at("waveformScale").get<double>();
    const double adc_sigma = config.at("adcSigma").get<double>();
    auto read_summed_waveform = [&](int i_entry) {
        if (tree->GetEntry(i_entry) <= 0 || !types || !waveforms || !avalanche ||
            types->size() != waveforms->size() || avalanche->size() != kLayers)
            throw std::runtime_error("Invalid total waveform input at entry " + std::to_string(i_entry));
        for (auto& wave : input_waveform)
            wave.Zero();
        for (size_t i_strip = 0; i_strip < types->size(); ++i_strip) {
            const int direction = types->at(i_strip);
            const auto& wave = waveforms->at(i_strip);
            if (direction < 0 || direction > 1 || wave.size() != kRawPoints)
                throw std::runtime_error("Invalid strip waveform at entry " + std::to_string(i_entry));
            for (int i_sample = 0; i_sample < kRawPoints; ++i_sample)
                input_waveform[direction](i_sample) += wave[i_sample] * waveformScale * (direction ? -1. : 1.);
        }
    };
    for (int i_entry = 0; i_entry < n_training; ++i_entry) {
        read_summed_waveform(i_entry);
        for (int i_dir = 0; i_dir < 2; ++i_dir)
            for (int i_sample = 0; i_sample < kRawPoints; ++i_sample) {
                wave_residuals[i_dir](i_entry, i_sample) = input_waveform[i_dir](i_sample);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    wave_residuals[i_dir](i_entry, i_sample) -= unit_response[i_dir](i_sample, i_layer) * avalanche->at(i_layer);
            }
    }
    // Vwave[d]：Nsample×Nsample，模型残差协方差加一次总波形的 ADC 方差。
    TMatrixD mat_vwave[2];
    TVectorD wave_residual_mean[2];
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        const TMatrixD shaped_residuals = wave_residuals[i_dir] * TMatrixD(TMatrixD::kTransposed, waveform_sampling);
        // 均值和协方差均来自前半训练样本的MC波形残差，单位为缩放后整形采样幅度。
        // ADC噪声均值为零；这里只估计模型残差均值，不把训练时的随机ADC噪声均值扣入修正。
        const TVectorD mean = Mean(shaped_residuals);
        wave_residual_mean[i_dir].ResizeTo(mean);
        wave_residual_mean[i_dir] = mean;
        const TMatrixD covariance = Covariance(shaped_residuals);
        response.Vwave[i_dir].ResizeTo(covariance);
        response.Vwave[i_dir] = covariance; // 模板涨落的波形残差协方差，不含人为ADC噪声。
        mat_vwave[i_dir].ResizeTo(covariance);
        mat_vwave[i_dir] = covariance;
        for (int i_sample = 0; i_sample < mat_vwave[i_dir].GetNrows(); ++i_sample)
            mat_vwave[i_dir](i_sample, i_sample) += std::pow(adc_sigma, 2);
    }

    // ===== 3. 各方向的总波形整形采样后加噪，按事例写入同一行 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "NEW");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create prepared total input: " + std::string(output_file));

    TTree observations("observations", "One event per row; X/Y total waveforms before training mean subtraction");
    bool is_calibration = false;
    double truth[kLayers]{};
    std::vector<double> samples[2];
    observations.Branch("event", &event);
    observations.Branch("calibration", &is_calibration);
    observations.Branch("truth_ne", truth, "truth_ne[5]/D");
    observations.Branch("observed_X", &samples[0]);
    observations.Branch("observed_Y", &samples[1]);
    std::array<std::mt19937_64, 2> random{{std::mt19937_64(config.at("noiseSeed").at(0).get<unsigned long long>()),
                                         std::mt19937_64(config.at("noiseSeed").at(1).get<unsigned long long>())}};
    std::normal_distribution<double> adc_noise[2];
    for (int i_entry = 0; i_entry < n_entries; ++i_entry) {
        read_summed_waveform(i_entry);
        is_calibration = i_entry < n_training;
        std::copy(avalanche->begin(), avalanche->end(), truth);
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            TVectorD observed = waveform_sampling * input_waveform[i_dir];
            for (int i_sample = 0; i_sample < observed.GetNrows(); ++i_sample)
                observed(i_sample) += adc_sigma * adc_noise[i_dir](random[i_dir]);
            samples[i_dir].assign(observed.GetMatrixArray(), observed.GetMatrixArray() + observed.GetNrows());
        }
        if (observations.Fill() < 0)
            throw std::runtime_error("Cannot write prepared total observation");
    }
    observations.Write();
    tree->ResetBranchAddresses();
    delete types;
    delete waveforms;
    delete avalanche;

    response.H.Write("H");
    if (use_pre_shaped_waveforms)
        waveform_sampling.Write("shaped_sampling");
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        response.A[i_dir].Write(Form("A_%c", 'X' + i_dir));
        response.Vwave[i_dir].Write(Form("Vwave_model_%c", 'X' + i_dir));
        mat_vwave[i_dir].Write(Form("Vwave_%c", 'X' + i_dir));
        wave_residual_mean[i_dir].Write(Form("wave_residual_mean_%c", 'X' + i_dir));
    }
    TNamed("configuration", config.dump().c_str()).Write();
    TNamed("definition", "Sum strip waveforms by direction before shaping and sampling; add independent ADC noise once to each sample of the total; training MC residuals define the mean and covariance; charge in avalanche electrons.").Write();
    TParameter<int>("analyzed_events", n_entries).Write();
    TParameter<int>("training_events", n_training).Write();
    TParameter<int>("delta_electron_transport", has_delta_electron).Write();
    TParameter<double>("theta_deg", theta).Write();
    TParameter<double>("phi_deg", phi).Write();
    TNamed("prepare_status", "success").Write();
    output.Close();
}
