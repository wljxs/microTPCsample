#include "../../strip/StripChargeStatistics_AIinit.h"
#include <TNamed.h>
#include <TParameter.h>
#include <nlohmann/json.hpp>
#include <TSystem.h>
#include <cstdlib>
#include <limits.h>

// 输入为总波形准备宏的输出。从总波形计算 GLS 电荷，再对事件的五层电荷逐层截零。
void garfield_total_charge_gls_clipped_AIinit(const char* prepared_file, const char* output_file) {
    using namespace SimAnalysis;
    constexpr int kLayers = SimWaveform::nLayers;

    // ===== 1. 读取共用观测与固定的训练标定 =====
    TFile input(prepared_file, "READ");
    if (input.IsZombie() || std::string(input.Get<TNamed>("prepare_status")->GetTitle()) != "success")
        throw std::runtime_error(std::string("Cannot use prepared observation file: ") + prepared_file);
    const auto* configuration = input.Get<TNamed>("configuration");
    const auto config = nlohmann::json::parse(configuration->GetTitle());
    const bool use_subtract_mean = config.at("subtractWaveResidualMean").get<bool>();
    auto* observations = input.Get<TTree>("observations");
    const auto* analyzed_events = input.Get<TParameter<int>>("analyzed_events");
    const int n_entries = analyzed_events->GetVal();
    const auto* training_events = input.Get<TParameter<int>>("training_events");
    const int n_training = training_events->GetVal();
    if (!observations || observations->GetEntries() != n_entries || n_training < 2 || n_entries - n_training < 2)
        throw std::runtime_error("Invalid prepared observations or train/validation counts");
    const auto* H = input.Get<TMatrixD>("H");
    const int n_samples = H->GetNrows();
    const TMatrixD* mat_a[2]{};
    const TVectorD* residual_mean[2]{};
    TMatrixD mat_m[2];
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        mat_a[i_dir] = input.Get<TMatrixD>(Form("A_%c", 'X' + i_dir));
        residual_mean[i_dir] = input.Get<TVectorD>(Form("wave_residual_mean_%c", 'X' + i_dir));
        if (n_samples <= 0 || mat_a[i_dir]->GetNrows() != n_samples || mat_a[i_dir]->GetNcols() != kLayers ||
            residual_mean[i_dir]->GetNrows() != n_samples)
            throw std::runtime_error("Invalid prepared response dimensions");
        const auto& mat_vwave = *input.Get<TMatrixD>(Form("Vwave_%c", 'X' + i_dir));
        if (mat_vwave.GetNrows() != n_samples || mat_vwave.GetNcols() != n_samples)
            throw std::runtime_error("Invalid prepared waveform covariance dimensions");
        const auto gls = StableWhiten(*mat_a[i_dir], mat_vwave);
        mat_m[i_dir].ResizeTo(gls.M);
        mat_m[i_dir] = gls.M;
    }

    int event = 0;
    bool is_calibration = false;
    double truth[kLayers]{};
    std::vector<double>* samples[2]{};
    if (observations->SetBranchAddress("event", &event) < 0 ||
        observations->SetBranchAddress("calibration", &is_calibration) < 0 ||
        observations->SetBranchAddress("truth_ne", truth) < 0 ||
        observations->SetBranchAddress("observed_X", &samples[0]) < 0 ||
        observations->SetBranchAddress("observed_Y", &samples[1]) < 0)
        throw std::runtime_error("Missing or incompatible total observation branches");

    // ===== 2. 各方向总波形一次求解，按事例保存电荷与残差 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "NEW");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create reconstruction output: " + std::string(output_file));
    char prepared_path[PATH_MAX];
    TNamed("prepared_file", realpath(prepared_file, prepared_path) ? prepared_path : prepared_file).Write();
    TNamed("method", "GLS_clipped").Write();
    TNamed("configuration", config.dump().c_str()).Write();
    TNamed("definition", "Charge in avalanche electrons; reconstruct each direction from its summed waveform; charge residual is reconstruction minus MC; relative residual uses positive MC truth.").Write();
    TNamed status("solve_status", "failed");
    status.Write();
    for (int i_dir = 0; i_dir < 2; ++i_dir)
        mat_m[i_dir].Write(Form("M_%c", 'X' + i_dir));

    TTree charges("charges", "Five-layer reconstruction of an event total waveform");
    int i_dir = 0;
    bool is_success = false;
    double charge[kLayers]{}, residual[kLayers]{}, relative_residual[kLayers]{}, wave_res_rms = 0.;
    charges.Branch("event", &event);
    charges.Branch("direction", &i_dir);
    charges.Branch("calibration", &is_calibration);
    charges.Branch("success", &is_success);
    charges.Branch("charge_ne", charge, "charge_ne[5]/D");
    charges.Branch("truth_ne", truth, "truth_ne[5]/D");
    charges.Branch("residual_ne", residual, "residual_ne[5]/D");
    charges.Branch("relative_residual", relative_residual, "relative_residual[5]/D");
    charges.Branch("wave_residual_rms", &wave_res_rms);
    TMatrixD charge_samples[2]{TMatrixD(n_entries - n_training, kLayers), TMatrixD(n_entries - n_training, kLayers)};
    TMatrixD truth_samples[2]{TMatrixD(n_entries - n_training, kLayers), TMatrixD(n_entries - n_training, kLayers)};
    int counts[2]{}, failures[2]{};
    const double missing = std::numeric_limits<double>::quiet_NaN();

    for (int i_entry = 0; i_entry < n_entries; ++i_entry) {
        if (observations->GetEntry(i_entry) <= 0 || !samples[0] || !samples[1] ||
            samples[0]->size() != static_cast<size_t>(n_samples) ||
            samples[1]->size() != static_cast<size_t>(n_samples) || is_calibration != (i_entry < n_training))
            throw std::runtime_error("Invalid prepared total observation at entry " + std::to_string(i_entry));
        for (i_dir = 0; i_dir < 2; ++i_dir) {
            TVectorD observed(n_samples, samples[i_dir]->data());
            if (use_subtract_mean)
                observed -= *residual_mean[i_dir];
            TVectorD q = mat_m[i_dir] * observed;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                q(i_layer) = std::max(0., q(i_layer));
            is_success = Finite(q);
            wave_res_rms = missing;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                charge[i_layer] = is_success ? q(i_layer) : missing;
                residual[i_layer] = charge[i_layer] - truth[i_layer];
                relative_residual[i_layer] = truth[i_layer] > 0. ? residual[i_layer] / truth[i_layer] : missing;
                if (!is_calibration && is_success) {
                    charge_samples[i_dir](counts[i_dir], i_layer) = charge[i_layer];
                    truth_samples[i_dir](counts[i_dir], i_layer) = truth[i_layer];
                }
            }
            if (is_success) {
                const TVectorD wave_residual = observed - *mat_a[i_dir] * q;
                wave_res_rms = std::sqrt(wave_residual.Norm2Sqr() / n_samples);
            }
            if (!is_calibration) {
                if (is_success)
                    ++counts[i_dir];
                else
                    ++failures[i_dir];
            }
            charges.Fill();
        }
    }
    observations->ResetBranchAddresses();
    delete samples[0];
    delete samples[1];
    charges.Write();

    // ===== 3. 保存验证统计与求解状态 =====
    Track1StripCharge::write_validation_statistics(charge_samples, truth_samples, counts, failures);
    status.SetTitle("success");
    status.Write("solve_status", TObject::kOverwrite);
    output.Close();
}
