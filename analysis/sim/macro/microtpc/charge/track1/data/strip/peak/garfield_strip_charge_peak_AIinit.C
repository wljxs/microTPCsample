#include "../../../../../../../pubilc/SimulationResponse.h"
#include <TNamed.h>
#include <TParameter.h>
#include <nlohmann/json.hpp>
#include <TSystem.h>
#include <cstdlib>
#include <limits.h>

// 输入为准备宏的输出。用训练事例标定过原点的换算系数，验证事件的真值只用于评分。
void garfield_strip_charge_peak_AIinit(const char* prepared_file, const char* output_file) {
    struct ValidationObservation {
        int event, direction;
        double observable, truth;
    };

    TFile input(prepared_file, "READ");
    if (input.IsZombie() || std::string(input.Get<TNamed>("prepare_status")->GetTitle()) != "success")
        throw std::runtime_error(std::string("Cannot use prepared observation file: ") + prepared_file);
    const auto* configuration = input.Get<TNamed>("configuration");
    const auto config = nlohmann::json::parse(configuration->GetTitle());
    const auto sample_dt = config.at("electronics").at("sampleInterval").get<double>();
    const bool use_subtract_mean = config.at("subtractWaveResidualMean").get<bool>();
    const auto* H = input.Get<TMatrixD>("H");
    const int n_samples = H->GetNrows();
    const TVectorD* mean[]{input.Get<TVectorD>("wave_residual_mean_X"),
                           input.Get<TVectorD>("wave_residual_mean_Y")};
    auto* tree = input.Get<TTree>("observations");
    const auto* analyzed_events = input.Get<TParameter<int>>("analyzed_events");
    const int n_entries = analyzed_events->GetVal();
    const auto* training_events = input.Get<TParameter<int>>("training_events");
    const int n_training = training_events->GetVal();
    if (!tree || tree->GetEntries() != n_entries || n_training < 2 || n_entries - n_training < 2 ||
        n_samples <= 0 || mean[0]->GetNrows() != n_samples || mean[1]->GetNrows() != n_samples ||
        !std::isfinite(sample_dt) || sample_dt <= 0.)
        throw std::runtime_error("Invalid prepared waveform observations or calibration dimensions");
    int event = 0, direction = 0;
    bool is_calibration = false;
    double layer_truth[SimWaveform::nLayers]{};
    std::vector<int>* types = nullptr;
    std::vector<double>* samples = nullptr;
    if (tree->SetBranchAddress("event", &event) < 0 || tree->SetBranchAddress("calibration", &is_calibration) < 0 ||
        tree->SetBranchAddress("truth_ne", layer_truth) < 0 || tree->SetBranchAddress("types", &types) < 0 ||
        tree->SetBranchAddress("observed", &samples) < 0)
        throw std::runtime_error("Missing or incompatible waveform observation branches");

    double sum_observable_truth[2]{}, sum_observable_squared[2]{};
    std::vector<ValidationObservation> validation;
    for (int i_entry = 0; i_entry < n_entries; ++i_entry) {
        if (tree->GetEntry(i_entry) <= 0 || !types || !samples || samples->size() != types->size() * n_samples ||
            is_calibration != (i_entry < n_training))
            throw std::runtime_error("Invalid prepared waveform observation at entry " + std::to_string(i_entry));
        double truth = 0.;
        for (double q : layer_truth)
            truth += q;
        TVectorD total[2]{TVectorD(n_samples), TVectorD(n_samples)};
        int strip_counts[2]{};
        for (size_t i_strip = 0; i_strip < types->size(); ++i_strip) {
            const int i_dir = types->at(i_strip);
            if (i_dir < 0 || i_dir > 1)
                throw std::runtime_error("Invalid strip direction at entry " + std::to_string(i_entry));
            ++strip_counts[i_dir];
            total[i_dir] += TVectorD(n_samples, samples->data() + i_strip * n_samples);
        }
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            if (use_subtract_mean)
                for (int i_sample = 0; i_sample < n_samples; ++i_sample)
                    total[i_dir](i_sample) -= strip_counts[i_dir] * (*mean[i_dir])(i_sample);
            // 保留逐样点最大值比较。NaN 样点不替换此前的最大值。
            double value = -std::numeric_limits<double>::infinity();
            for (int i_sample = 0; i_sample < n_samples; ++i_sample)
                value = std::max(value, total[i_dir](i_sample));
            if (!std::isfinite(value) || !std::isfinite(truth))
                continue;
            if (is_calibration) {
                sum_observable_truth[i_dir] += value * truth;
                sum_observable_squared[i_dir] += value * value;
            } else {
                validation.push_back({event, i_dir, value, truth});
            }
        }
    }
    tree->ResetBranchAddresses();
    delete types;
    delete samples;
    double gain[2]{};
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        if (!(sum_observable_squared[i_dir] > 0.))
            throw std::runtime_error("Cannot calibrate waveform charge");
        gain[i_dir] = sum_observable_truth[i_dir] / sum_observable_squared[i_dir];
        if (!std::isfinite(gain[i_dir]))
            throw std::runtime_error("Non-finite waveform charge calibration");
    }
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "NEW");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create waveform charge output: " + std::string(output_file));
    char prepared_path[PATH_MAX];
    TNamed("prepared_file", realpath(prepared_file, prepared_path) ? prepared_path : prepared_file).Write();
    TNamed("method", "Peak").Write();
    TNamed("definition", "Total charge only; maximum sample of summed waveform after configured mean correction; gain=sum_train(observable*truth)/sum_train(observable^2).").Write();
    for (int i_dir = 0; i_dir < 2; ++i_dir)
        TParameter<double>(Form("gain_%c", 'X' + i_dir), gain[i_dir]).Write();
    TTree charges("charges", "Independent validation; all charges in avalanche electrons");
    double observable = 0., truth = 0., charge = 0., residual = 0., relative_residual = 0.;
    charges.Branch("event", &event);
    charges.Branch("direction", &direction);
    charges.Branch("observable", &observable);
    charges.Branch("truth_ne", &truth);
    charges.Branch("charge_ne", &charge);
    charges.Branch("residual_ne", &residual);
    charges.Branch("relative_residual", &relative_residual);
    for (const auto& record : validation) {
        event = record.event;
        direction = record.direction;
        observable = record.observable;
        truth = record.truth;
        charge = observable * gain[direction];
        residual = charge - truth;
        relative_residual = truth > 0. ? residual / truth : std::numeric_limits<double>::quiet_NaN();
        charges.Fill();
    }
    charges.Write();
    TNamed("solve_status", "success").Write();
    output.Close();
}
