#include "../../../../../../pubilc/SimulationResponse.h"
#include <TNamed.h>
#include <TParameter.h>
#include <iostream>
#include <limits>
#include <nlohmann/json.hpp>
#include <optional>
#include <TSystem.h>

// 直入射诊断。各响应共用全局边际协方差，或传入准备文件本身使用原 GLS 的残差协方差。
void garfield_charge_tier0_phase_AIinit(const char* prepared_file, const char* covariance_file,
                                      const char* simulation_file, const char* template_dir,
                                      const char* output_file, int validation_limit = 0,
                                      const char* shifted_template_file = nullptr,
                                      const char* independent_template_file = nullptr) {
    using namespace SimAnalysis;
    constexpr int kLayers = SimWaveform::nLayers;
    constexpr int kBins = 10, kMaxMethods = 4;
    constexpr double kMissing = std::numeric_limits<double>::quiet_NaN();
    constexpr double kTolerance = 1e-10;
    TFile prepared(prepared_file, "READ");
    TFile covariance(covariance_file, "READ");
    TFile simulation(simulation_file, "READ");
    auto* observations = prepared.Get<TTree>("observations");
    auto* positions = simulation.Get<TTree>("tree");
    auto* geometry = simulation.Get<TTree>("simulation_metadata");
    const auto* configuration = prepared.Get<TNamed>("configuration");
    const auto* training = prepared.Get<TParameter<int>>("training_events");
    const auto* covariance_source = covariance.Get<TNamed>("covariance_source");
    const auto* covariance_training = covariance.Get<TParameter<int>>("training_events");
    FileStat_t prepared_info, covariance_info;
    const bool use_prepared_covariance = !prepared.IsZombie() && !covariance.IsZombie() &&
        gSystem->GetPathInfo(prepared_file, prepared_info) == 0 &&
        gSystem->GetPathInfo(covariance_file, covariance_info) == 0 &&
        prepared_info.fDev == covariance_info.fDev && prepared_info.fIno == covariance_info.fIno;
    const bool use_marginal_covariance = covariance_source &&
        std::string(covariance_source->GetTitle()) == "observed_waveform_marginal";
    if (!observations || !positions || !geometry || !configuration || !training ||
        (!use_prepared_covariance && !use_marginal_covariance) || !covariance_training || validation_limit < 0 ||
        training->GetVal() != covariance_training->GetVal() ||
        observations->GetEntries() > positions->GetEntries())
        throw std::runtime_error("Incompatible observations, simulation or covariance");

    const auto config = nlohmann::json::parse(configuration->GetTitle());
    const auto& electronics = config.at("electronics");
    const auto& components = electronics.at("components");
    if (!config.value("usePreShapedWaveforms", false) || components.size() != 1 ||
        components[0].at("n") != 1 || components[0].at("tau") != 50. || components[0].at("weight") != 1.)
        throw std::runtime_error("Tier 0 templates require pre-shaped n=1, tau=50 ns observations");
    const auto sampling = SimWaveform::BuildShapedSampling(electronics.at("sampleInterval").get<double>());
    const int n_samples = sampling.GetNrows();

    double pitch = 0., theta = 0.;
    std::vector<double>* vec_tier_center = nullptr;
    geometry->SetBranchAddress("pitch", &pitch);
    geometry->SetBranchAddress("theta", &theta);
    geometry->SetBranchAddress("tierCenter", &vec_tier_center);
    if (geometry->GetEntry(0) <= 0 || !vec_tier_center || vec_tier_center->size() != kLayers ||
        theta != 0. || pitch <= 0.)
        throw std::runtime_error("Expected vertical tracks and reference layer depths");
    struct PhaseResponseInput {
        const char* path;
        const char* name;
        const char* label;
        TFile* file = nullptr;
        const TVectorD* edges = nullptr;
    };
    std::vector<PhaseResponseInput> phase_inputs;
    if (shifted_template_file)
        phase_inputs.push_back({shifted_template_file, "shifted", "Five shifted responses", nullptr});
    if (independent_template_file)
        phase_inputs.push_back({independent_template_file, "independent", "Five simulated layers", nullptr});
    for (auto& input : phase_inputs) {
        input.file = TFile::Open(input.path, "READ");
        if (!input.file || input.file->IsZombie())
            throw std::runtime_error(std::string("Cannot read phase templates: ") + input.path);
        const auto* time = input.file->Get<TVectorD>("sample_times_ns");
        const auto* scale = input.file->Get<TParameter<double>>("waveform_scale");
        const auto* use_flip_y = input.file->Get<TParameter<int>>("flip_y");
        input.edges = input.file->Get<TVectorD>("injection_y_edges_mm");
        if (!time || time->GetNrows() != n_samples || !input.edges ||
            input.edges->GetNrows() != kBins + 1 || !use_flip_y || use_flip_y->GetVal() != 1 ||
            !scale || scale->GetVal() != config.at("waveformScale").get<double>())
            throw std::runtime_error(std::string("Incompatible phase template units or dimensions: ") + input.path);
        for (int i_sample = 0; i_sample < n_samples; ++i_sample)
            if ((*time)[i_sample] != i_sample * electronics.at("sampleInterval").get<double>())
                throw std::runtime_error(std::string("Incompatible phase template sampling times: ") + input.path);
    }
    const int n_methods = 2 + static_cast<int>(phase_inputs.size());
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "NEW");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create tier 0 phase result");
    TNamed("prepared_file", prepared_file).Write();
    TNamed("covariance_file", covariance_file).Write();
    TNamed("covariance_source", use_prepared_covariance ? "prepared_waveform_residual"
                                                     : "observed_waveform_marginal").Write();
    TNamed("simulation_file", simulation_file).Write();
    TNamed("template_directory", template_dir).Write();
    TNamed("definition", "Signed GLS, no residual mean subtraction. Method 0: fixed A. Method 1: replace only the first column of A by injection-Y phase. Further methods read complete five-layer phase templates. True Y selects the bin, true charge scores the fit.").Write();
    TParameter<int>("training_events", training->GetVal()).Write();
    TParameter<int>("method_count", n_methods).Write();
    TNamed("method_label_0", "Fixed response").Write();
    TNamed("method_label_1", "Binned tier0 response").Write();
    for (int i_method = 2; i_method < n_methods; ++i_method) {
        const auto& input = phase_inputs[i_method - 2];
        TNamed(Form("%s_template_file", input.name), input.path).Write();
        TNamed(Form("method_label_%d", i_method), input.label).Write();
    }

    // ===== 1. 同一全局 V 下构建固定 A 和每档 A 的重建矩阵 =====
    TMatrixD reconstruction[2][1 + (kMaxMethods - 1) * kBins];
    double origin = 0.;
    for (int i_bin = -1; i_bin < kBins; ++i_bin) {
        const auto dir = std::string(template_dir) + "/y0_bin" + std::to_string(i_bin);
        std::optional<TemplateData> response;
        if (i_bin >= 0) {
            TFile raw((dir + "/tier0.root").c_str(), "READ");
            const auto* low = raw.Get<TParameter<double>>("injection_y0_low_mm");
            const auto* high = raw.Get<TParameter<double>>("injection_y0_high_mm");
            const auto* depth = raw.Get<TParameter<double>>("templateZ");
            const auto* i_group = raw.Get<TParameter<int>>("injection_y0_bin");
            if (!depth || depth->GetVal() != vec_tier_center->at(0) || !low || !high ||
                !i_group || i_group->GetVal() != i_bin)
                throw std::runtime_error("Missing phase-bin or layer metadata: " + dir);
            if (i_bin == 0)
                origin = low->GetVal();
            if (std::abs(low->GetVal() - origin - i_bin * pitch / kBins) > kTolerance ||
                std::abs(high->GetVal() - origin - (i_bin + 1) * pitch / kBins) > kTolerance)
                throw std::runtime_error("Invalid template phase edges: " + dir);
            for (const auto& input : phase_inputs)
                if (std::abs((*input.edges)[i_bin] - low->GetVal()) > kTolerance ||
                    std::abs((*input.edges)[i_bin + 1] - high->GetVal()) > kTolerance)
                    throw std::runtime_error(std::string("Mismatched template phase edges: ") + input.path);
            response.emplace(ReadMeanTemplates(dir, 1, true, config.at("waveformScale").get<double>(), true));
            if (response->time.size() != SimWaveform::nRawPoints)
                throw std::runtime_error("Invalid template time grid: " + dir);
            for (int i_sample = 0; i_sample < SimWaveform::nRawPoints; ++i_sample)
                if (response->time[i_sample] != i_sample * SimWaveform::rawDt)
                    throw std::runtime_error("Invalid template sampling time: " + dir);
        }
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            const auto* fixed = prepared.Get<TMatrixD>(Form("A_%c", 'X' + i_dir));
            const auto* weight = covariance.Get<TMatrixD>(Form(use_prepared_covariance ? "Vwave_%c" : "Vwave_%c_0", 'X' + i_dir));
            if (!fixed || !weight || fixed->GetNrows() != n_samples || fixed->GetNcols() != kLayers ||
                weight->GetNrows() != n_samples || weight->GetNcols() != n_samples)
                throw std::runtime_error("Missing or incompatible A or Vwave");
            TMatrixD mat_a(*fixed);
            if (i_bin >= 0) {
                const TMatrixD sampled = sampling * response->AunitConv[i_dir];
                for (int i_sample = 0; i_sample < n_samples; ++i_sample)
                    mat_a(i_sample, 0) = sampled(i_sample, 0);
            }
            const int n_responses = i_bin >= 0 ? n_methods - 1 : 1;
            for (int variant = 0; variant < n_responses; ++variant) {
                TString suffix = Form("%c_%d", 'X' + i_dir, i_bin);
                if (variant > 0) {
                    const auto& input = phase_inputs[variant - 1];
                    const auto* full = input.file->Get<TMatrixD>("A_" + suffix);
                    if (!full || full->GetNrows() != n_samples || full->GetNcols() != kLayers)
                        throw std::runtime_error(std::string("Missing phase response in ") + input.path + ": " + dir);
                    for (int i_sample = 0; i_sample < n_samples; ++i_sample)
                        if (mat_a(i_sample, 0) != (*full)(i_sample, 0))
                            throw std::runtime_error(std::string("Phase and original tier0 responses disagree: ") + input.path);
                    mat_a = *full;
                    suffix += "_";
                    suffix += input.name;
                }
                const auto gls = StableWhiten(mat_a, *weight);
                const TMatrixD identity = gls.M * mat_a;
                for (int i = 0; i < kLayers; ++i)
                    for (int i_col = 0; i_col < kLayers; ++i_col)
                        if (std::abs(identity(i, i_col) - (i == i_col ? 1. : 0.)) > kTolerance)
                            throw std::runtime_error("M*A is not the identity");
                const int index = 1 + i_bin + variant * kBins;
                reconstruction[i_dir][index].ResizeTo(gls.M);
                reconstruction[i_dir][index] = gls.M;
                output.cd();
                mat_a.Write("A_" + suffix);
                gls.M.Write("M_" + suffix);
                TParameter<double>("condition_A_" + suffix, gls.conditionA).Write();
            }
        }
    }
    TParameter<double>("phase_origin_mm", origin).Write();
    TParameter<double>("pitch_mm", pitch).Write();

    // ===== 2. 验证事例逐一用各方案重建，保存层电荷和残差 =====
    int event = 0, sim_event = 0, i_bin = 0, i_dir = 0, i_method = 0;
    double y_mm = 0., phase_mm = 0., truth[kLayers]{}, charge[kLayers]{}, residual[kLayers + 1]{};
    bool is_calibration = false, is_success = false;
    std::vector<double>* observed[2]{};
    positions->SetBranchStatus("*", 0);
    positions->SetBranchStatus("event", 1);
    positions->SetBranchStatus("track_mid_y", 1);
    if (positions->SetBranchAddress("event", &sim_event) < 0 ||
        positions->SetBranchAddress("track_mid_y", &y_mm) < 0 ||
        observations->SetBranchAddress("event", &event) < 0 ||
        observations->SetBranchAddress("calibration", &is_calibration) < 0 ||
        observations->SetBranchAddress("truth_ne", truth) < 0 ||
        observations->SetBranchAddress("observed_X", &observed[0]) < 0 ||
        observations->SetBranchAddress("observed_Y", &observed[1]) < 0)
        throw std::runtime_error("Missing validation branches");
    TTree validation("validation", "Residual in avalanche electrons, total at index 5");
    validation.Branch("event", &event);
    validation.Branch("y_mm", &y_mm);
    validation.Branch("phase_mm", &phase_mm);
    validation.Branch("bin", &i_bin);
    validation.Branch("direction", &i_dir);
    validation.Branch("method", &i_method);
    validation.Branch("success", &is_success);
    validation.Branch("truth_ne", truth, "truth_ne[5]/D");
    validation.Branch("charge_ne", charge, "charge_ne[5]/D");
    validation.Branch("residual_ne", residual, "residual_ne[6]/D");
    struct Statistics {
        int count = 0, failed = 0;
        double sum[kLayers + 1]{}, sum_squares[kLayers + 1]{};
    };
    Statistics stats[2][kMaxMethods][1 + kBins];
    const Long64_t first = training->GetVal();
    const Long64_t last = validation_limit > 0 ? std::min(observations->GetEntries(), first + validation_limit)
                                             : observations->GetEntries();
    for (Long64_t entry = first; entry < last; ++entry) {
        if (positions->GetEntry(entry) <= 0 || observations->GetEntry(entry) <= 0 ||
            sim_event != event || is_calibration || !std::isfinite(y_mm))
            throw std::runtime_error("Mismatched validation entry " + std::to_string(entry));
        const double pitches = (y_mm - origin) / pitch;
        phase_mm = (pitches - std::floor(pitches)) * pitch;
        i_bin = std::min(int(phase_mm * kBins / pitch), kBins - 1);
        for (i_dir = 0; i_dir < 2; ++i_dir) {
            if (!observed[i_dir] || int(observed[i_dir]->size()) != n_samples)
                throw std::runtime_error("Invalid validation waveform size");
            const TVectorD samples(n_samples, observed[i_dir]->data());
            for (i_method = 0; i_method < n_methods; ++i_method) {
                const int index = i_method == 0 ? 0 : 1 + i_bin + (i_method - 1) * kBins;
                const TVectorD q = reconstruction[i_dir][index] * samples;
                is_success = Finite(q);
                residual[kLayers] = 0.;
                for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                    charge[i_layer] = is_success ? q(i_layer) : kMissing;
                    residual[i_layer] = charge[i_layer] - truth[i_layer];
                    residual[kLayers] += residual[i_layer];
                }
                for (int i_group : {0, i_bin + 1}) {
                    auto& row = stats[i_dir][i_method][i_group];
                    if (is_success) {
                        ++row.count;
                        for (int i_layer = 0; i_layer <= kLayers; ++i_layer) {
                            row.sum[i_layer] += residual[i_layer];
                            row.sum_squares[i_layer] += residual[i_layer] * residual[i_layer];
                        }
                    } else {
                        ++row.failed;
                    }
                }
                validation.Fill();
            }
        }
    }
    validation.Write();

    // ===== 3. 保存每层和总电荷的整体及分档统计 =====
    TTree summary("summary", "bin=-1 denotes all phases; layer=5 denotes total");
    int i_layer = 0, count = 0, failed = 0;
    double bias = 0., rmse = 0.;
    summary.Branch("direction", &i_dir);
    summary.Branch("method", &i_method);
    summary.Branch("bin", &i_bin);
    summary.Branch("layer", &i_layer);
    summary.Branch("count", &count);
    summary.Branch("failed", &failed);
    summary.Branch("bias_ne", &bias);
    summary.Branch("rmse_ne", &rmse);
    for (i_dir = 0; i_dir < 2; ++i_dir)
        for (i_method = 0; i_method < n_methods; ++i_method)
            for (i_bin = -1; i_bin < kBins; ++i_bin) {
                const auto& row = stats[i_dir][i_method][i_bin + 1];
                count = row.count;
                failed = row.failed;
                for (i_layer = 0; i_layer <= kLayers; ++i_layer) {
                    bias = count ? row.sum[i_layer] / count : kMissing;
                    rmse = count ? std::sqrt(row.sum_squares[i_layer] / count) : kMissing;
                    summary.Fill();
                    if (i_bin == -1 && (i_layer == 0 || i_layer == kLayers))
                        std::cout << char('X' + i_dir) << ' ' << i_method << ' ' << i_layer
                                  << ' ' << count << ' ' << failed << ' ' << bias << ' ' << rmse << '\n';
                }
            }
    summary.Write();
    TNamed("solve_status", "completed").Write();
    for (auto& input : phase_inputs)
        if (input.file) {
            input.file->Close();
            delete input.file;
            input.file = nullptr;
        }
}
