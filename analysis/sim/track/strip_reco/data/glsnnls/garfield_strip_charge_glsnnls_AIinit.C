#include "../StripChargeStatistics_AIinit.h"
#include <TNamed.h>
#include <TParameter.h>
#include <nlohmann/json.hpp>
#include <TSystem.h>
#include <cstdlib>
#include <limits.h>

// 输入为 garfield_strip_charge_prepare_AIinit 写出的 ROOT，按条用训练协方差白化后求 NNLS，再相加。
void garfield_strip_charge_glsnnls_AIinit(const char* prepared_file, const char* output_file) {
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
    const TMatrixD* A[2]{};
    const TVectorD* residual_mean[2]{};
    TMatrixD scale[2], lower_cholesky[2], whitened_response[2];
    bool is_cholesky_ready[2]{};
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        A[i_dir] = input.Get<TMatrixD>(Form("A_%c", 'X' + i_dir));
        residual_mean[i_dir] = input.Get<TVectorD>(Form("wave_residual_mean_%c", 'X' + i_dir));
        if (n_samples <= 0 || A[i_dir]->GetNrows() != n_samples || A[i_dir]->GetNcols() != kLayers ||
            residual_mean[i_dir]->GetNrows() != n_samples)
            throw std::runtime_error("Invalid prepared response dimensions");
        const auto& mat_vwave = *input.Get<TMatrixD>(Form("Vwave_%c", 'X' + i_dir));
        if (mat_vwave.GetNrows() != n_samples || mat_vwave.GetNcols() != n_samples)
            throw std::runtime_error("Invalid prepared waveform covariance dimensions");
        // S*Vwave*S=L*Lᵀ，固定白化响应 Awhite=L⁻¹*S*A。
        scale[i_dir].ResizeTo(n_samples, n_samples);
        scale[i_dir].UnitMatrix();
        for (int i_sample = 0; i_sample < n_samples; ++i_sample)
            scale[i_dir](i_sample, i_sample) = 1. / std::sqrt(mat_vwave(i_sample, i_sample));
        TDecompChol cholesky(scale[i_dir] * mat_vwave * scale[i_dir]);
        is_cholesky_ready[i_dir] = cholesky.Decompose();
        if (is_cholesky_ready[i_dir]) {
            const TMatrixD lower(TMatrixD::kTransposed, cholesky.GetU());
            lower_cholesky[i_dir].ResizeTo(lower);
            lower_cholesky[i_dir] = lower;
            const auto white = TriangularSolve(lower, scale[i_dir] * *A[i_dir], true);
            whitened_response[i_dir].ResizeTo(white);
            whitened_response[i_dir] = white;
        }
    }

    int event = 0;
    bool is_calibration = false;
    double truth[kLayers]{};
    std::vector<int>* types = nullptr;
    std::vector<int>* strip_ids = nullptr;
    std::vector<double>* samples = nullptr;
    if (observations->SetBranchAddress("event", &event) < 0 ||
        observations->SetBranchAddress("calibration", &is_calibration) < 0 ||
        observations->SetBranchAddress("truth_ne", truth) < 0 ||
        observations->SetBranchAddress("types", &types) < 0 ||
        observations->SetBranchAddress("strip_ids", &strip_ids) < 0 ||
        observations->SetBranchAddress("observed", &samples) < 0)
        throw std::runtime_error("Missing or incompatible prepared observation branches");

    // ===== 2. 逐条独立重建，再按事例和方向求和 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "NEW");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create reconstruction output: " + std::string(output_file));
    char prepared_path[PATH_MAX];
    TNamed("prepared_file", realpath(prepared_file, prepared_path) ? prepared_path : prepared_file).Write();
    TNamed("method", "GLSNNLS").Write();
    TNamed("configuration", config.dump().c_str()).Write();
    TNamed("definition", "Charge in avalanche electrons; reconstruct each stored strip then sum; success requires every strip in the event direction to succeed; signed relative residual only for positive truth.").Write();
    TNamed status("solve_status", "failed");
    status.Write();
    for (int i_dir = 0; i_dir < 2; ++i_dir)
        TParameter<int>(Form("gls_nnls_cholesky_success_%c", 'X' + i_dir), is_cholesky_ready[i_dir]).Write();

    TTree strip_charges("strip_charges", "Charge by strip; no per-strip MC truth assigned");
    TTree charges("charges", "Event charge by direction and residual versus event truth");
    int i_dir = 0, strip_id = 0;
    bool is_success = false;
    double charge[kLayers]{}, residual[kLayers]{}, relative_residual[kLayers]{}, wave_res_rms = 0.;
    for (TTree* tree : {&strip_charges, &charges}) {
        tree->Branch("event", &event);
        tree->Branch("direction", &i_dir);
        tree->Branch("calibration", &is_calibration);
        tree->Branch("success", &is_success);
        tree->Branch("charge_ne", charge, "charge_ne[5]/D");
    }
    strip_charges.Branch("strip_id", &strip_id);
    charges.Branch("truth_ne", truth, "truth_ne[5]/D");
    charges.Branch("residual_ne", residual, "residual_ne[5]/D");
    charges.Branch("relative_residual", relative_residual, "relative_residual[5]/D");
    charges.Branch("wave_residual_rms", &wave_res_rms);
    TMatrixD charge_samples[2]{TMatrixD(n_entries - n_training, kLayers), TMatrixD(n_entries - n_training, kLayers)};
    TMatrixD truth_samples[2]{TMatrixD(n_entries - n_training, kLayers), TMatrixD(n_entries - n_training, kLayers)};
    int counts[2]{}, failures[2]{};
    const double missing = std::numeric_limits<double>::quiet_NaN();

    for (int i_entry = 0; i_entry < n_entries; ++i_entry) {
        if (observations->GetEntry(i_entry) <= 0 || !types || !strip_ids || !samples ||
            types->size() != strip_ids->size() || samples->size() != types->size() * n_samples ||
            is_calibration != (i_entry < n_training))
            throw std::runtime_error("Invalid prepared observation at entry " + std::to_string(i_entry));
        TVectorD observed_sum[2]{TVectorD(n_samples), TVectorD(n_samples)};
        TVectorD charge_sum[2]{TVectorD(kLayers), TVectorD(kLayers)};
        int strip_counts[2]{};
        bool is_solved[2]{true, true};
        for (size_t i_strip = 0; i_strip < types->size(); ++i_strip) {
            i_dir = types->at(i_strip);
            if (i_dir < 0 || i_dir > 1)
                throw std::runtime_error("Invalid strip direction at entry " + std::to_string(i_entry));
            strip_id = strip_ids->at(i_strip);
            ++strip_counts[i_dir];
            TVectorD observed(n_samples, samples->data() + i_strip * n_samples);
            observed_sum[i_dir] += observed;
            if (use_subtract_mean)
                observed -= *residual_mean[i_dir];

            TVectorD q(kLayers);
            is_success = is_cholesky_ready[i_dir];
            if (is_success) {
                try {
                    TMatrixD column(n_samples, 1);
                    TMatrixDColumn(column, 0) = scale[i_dir] * observed;
                    const TMatrixD white = TriangularSolve(lower_cholesky[i_dir], column, true);
                    const TVectorD ywhite(TMatrixDColumn_const(white, 0));
                    q = SolveNNLSLawHanson(ywhite, whitened_response[i_dir]).first;
                    is_success = Finite(q);
                } catch (const std::runtime_error&) {
                    is_success = false;
                }
            }
            if (is_success)
                charge_sum[i_dir] += q;
            else
                is_solved[i_dir] = false;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                charge[i_layer] = is_success ? q(i_layer) : missing;
            strip_charges.Fill();
        }

        for (i_dir = 0; i_dir < 2; ++i_dir) {
            is_success = is_solved[i_dir] && Finite(charge_sum[i_dir]);
            wave_res_rms = missing;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                charge[i_layer] = is_success ? charge_sum[i_dir](i_layer) : missing;
                residual[i_layer] = charge[i_layer] - truth[i_layer];
                relative_residual[i_layer] = truth[i_layer] > 0. ? residual[i_layer] / truth[i_layer] : missing;
                if (!is_calibration && is_success) {
                    charge_samples[i_dir](counts[i_dir], i_layer) = charge[i_layer];
                    truth_samples[i_dir](counts[i_dir], i_layer) = truth[i_layer];
                }
            }
            if (is_success) {
                if (use_subtract_mean)
                    observed_sum[i_dir] -= double(strip_counts[i_dir]) * *residual_mean[i_dir];
                const TVectorD wave_residual = observed_sum[i_dir] - *A[i_dir] * charge_sum[i_dir];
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
    delete types;
    delete strip_ids;
    delete samples;
    strip_charges.Write();
    charges.Write();

    // ===== 3. 保存验证统计与求解状态 =====
    Track1StripCharge::write_validation_statistics(charge_samples, truth_samples, counts, failures);
    status.SetTitle("success");
    status.Write("solve_status", TObject::kOverwrite);
    output.Close();
}
