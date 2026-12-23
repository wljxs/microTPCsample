#include "../../../../../../pubilc/MatrixUtils.h"

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <array>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include <TSystem.h>

// 读取上一轮全量边际协方差研究及同批 total 准备文件、原 NNLS 结果。
// 默认扣 Sharing 档内残差均值；关闭修正时直接用带噪观测并共用同一个全局边际协方差。
// 真值只用于评分；开启均值修正时，固定均值来自上游 MC 标定。
void garfield_charge_sharing_nnls_AIinit(const char* prepared_file, const char* position_file,
                                         const char* original_file, const char* output_file,
                                         int validation_limit = 0, bool use_subtract_sharing_mean = true) {
    using namespace SimAnalysis;
    constexpr int kLayers = 5, kMethods = 4;
    const char* method_names[kMethods]{"original_nnls", "sharing_mean_nnls",
        "sharing_mean_global_marginal_gls", "sharing_mean_global_marginal_nnls"};
    const char* no_mean_names[kMethods]{"original_nnls", "no_mean_nnls",
        "no_mean_global_marginal_gls", "no_mean_global_marginal_nnls"};

    TFile prepared(prepared_file, "READ"), position(position_file, "READ"), original(original_file, "READ");
    auto* observations = prepared.Get<TTree>("observations");
    auto* validation = position.Get<TTree>("validation");
    auto* original_charges = original.Get<TTree>("charges");
    const auto* source = position.Get<TNamed>("covariance_source");
    const auto* phase_origin = position.Get<TParameter<double>>("phase_origin_mm");
    const auto* pitch = position.Get<TParameter<double>>("pitch_mm");
    const auto* position_groups = position.Get<TParameter<int>>("position_groups");
    const int groups = position_groups ? position_groups->GetVal() : 4;
    if (!observations || !validation || !original_charges || !source || !phase_origin || !pitch ||
        std::string(source->GetTitle()) != "observed_waveform_marginal" || validation_limit < 0 || groups < 2)
        throw std::runtime_error("Invalid sharing NNLS inputs");

    const TMatrixD* response[2]{}, *covariance[2]{}, *global_matrix[2]{};
    std::vector<const TVectorD*> mean[2];
    for (int axis = 0; axis < 2; ++axis) {
        const char label = 'X' + axis;
        response[axis] = prepared.Get<TMatrixD>(Form("A_%c", label));
        covariance[axis] = position.Get<TMatrixD>(Form("Vwave_%c_0", label));
        if (!response[axis] || !covariance[axis] || response[axis]->GetNcols() != kLayers ||
            covariance[axis]->GetNrows() != response[axis]->GetNrows() ||
            covariance[axis]->GetNcols() != response[axis]->GetNrows())
            throw std::runtime_error("Missing total waveform response or global marginal covariance");
        if (!use_subtract_sharing_mean) {
            global_matrix[axis] = position.Get<TMatrixD>(Form("M_%c_0", label));
            if (!global_matrix[axis] || global_matrix[axis]->GetNrows() != kLayers ||
                global_matrix[axis]->GetNcols() != response[axis]->GetNrows())
                throw std::runtime_error("Missing global marginal GLS matrix");
            continue;
        }
        for (int i_group = 0; i_group < groups; ++i_group) {
            const auto* offset = position.Get<TVectorD>(Form("mean_%c_%d", label, 1 + groups + i_group));
            if (!offset || offset->GetNrows() != response[axis]->GetNrows())
                throw std::runtime_error("Missing calibrated waveform mean for Sharing group");
            mean[axis].push_back(offset);
        }
    }

    int event = 0, i_dir = 0;
    bool is_training = false, is_original_success = false;
    std::vector<double>* wave[2]{};
    if (observations->SetBranchAddress("event", &event) < 0 ||
        observations->SetBranchAddress("calibration", &is_training) < 0 ||
        observations->SetBranchAddress("observed_X", &wave[0]) < 0 ||
        observations->SetBranchAddress("observed_Y", &wave[1]) < 0)
        throw std::runtime_error("Missing total observation branches");
    std::map<int, std::array<std::vector<double>, 2>> total_waveforms;
    for (Long64_t entry = 0; entry < observations->GetEntries(); ++entry) {
        if (observations->GetEntry(entry) <= 0 || !wave[0] || !wave[1])
            throw std::runtime_error("Cannot read total observation");
        if (!is_training) {
            if (!total_waveforms.emplace(event, std::array<std::vector<double>, 2>{*wave[0], *wave[1]}).second)
                throw std::runtime_error("Duplicate total observation event");
            if (validation_limit > 0 && int(total_waveforms.size()) == validation_limit)
                break;
        }
    }
    observations->ResetBranchAddresses();
    for (auto* axis_wave : wave)
        delete axis_wave;

    using Charge = std::array<double, kLayers>;
    Charge old_charge{};
    if (original_charges->SetBranchAddress("event", &event) < 0 ||
        original_charges->SetBranchAddress("direction", &i_dir) < 0 ||
        original_charges->SetBranchAddress("calibration", &is_training) < 0 ||
        original_charges->SetBranchAddress("success", &is_original_success) < 0 ||
        original_charges->SetBranchAddress("charge_ne", old_charge.data()) < 0)
        throw std::runtime_error("Missing original NNLS branches");
    std::map<std::pair<int, int>, Charge> reference;
    for (Long64_t entry = 0; entry < original_charges->GetEntries(); ++entry) {
        if (original_charges->GetEntry(entry) <= 0)
            throw std::runtime_error("Cannot read original NNLS charge");
        if (!is_training && is_original_success && total_waveforms.count(event) &&
            !reference.emplace(std::make_pair(event, i_dir), old_charge).second)
            throw std::runtime_error("Duplicate original NNLS charge");
    }
    original_charges->ResetBranchAddresses();

    int source_method = 0, source_status = 0, phase = 0, sharing_group = 0;
    double y_mm = 0., sharing = 0.;
    Charge truth{}, gls_charge{};
    if (validation->SetBranchAddress("event", &event) < 0 ||
        validation->SetBranchAddress("direction", &i_dir) < 0 ||
        validation->SetBranchAddress("method", &source_method) < 0 ||
        validation->SetBranchAddress("status", &source_status) < 0 ||
        validation->SetBranchAddress("phase_group", &phase) < 0 ||
        validation->SetBranchAddress("sharing_group", &sharing_group) < 0 ||
        validation->SetBranchAddress("track_mid_y_mm", &y_mm) < 0 ||
        validation->SetBranchAddress("sharing", &sharing) < 0 ||
        validation->SetBranchAddress("truth_ne", truth.data()) < 0 ||
        validation->SetBranchAddress("charge_ne", gls_charge.data()) < 0)
        throw std::runtime_error("Missing marginal validation branches");

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "NEW");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create sharing NNLS output");
    TNamed("study_type", "sharing_nnls_comparison").Write();
    TNamed("covariance_source", source->GetTitle()).Write();
    TNamed("prepared_file", prepared_file).Write();
    TNamed("position_covariance_file", position_file).Write();
    TNamed("original_nnls_file", original_file).Write();
    TNamed("definition", use_subtract_sharing_mean
        ? "Subtract the pre-trained Sharing residual mean before solving."
        : "Use the prepared observation directly, with no subtraction of any waveform residual mean.").Write();
    TParameter<int>("subtract_sharing_mean", use_subtract_sharing_mean).Write();
    TParameter<int>("position_groups", groups).Write();
    TParameter<double>("phase_origin_mm", phase_origin->GetVal()).Write();
    TParameter<double>("pitch_mm", pitch->GetVal()).Write();
    for (int i_method = 0; i_method < kMethods; ++i_method)
        TNamed(Form("method_%d", i_method), use_subtract_sharing_mean ? method_names[i_method] : no_mean_names[i_method]).Write();

    TTree rows("validation", "status 0 success, 1 missing reference or Sharing group, 2 solver failure");
    int i_method = 0, status = 0;
    std::string failure;
    Charge charge{};
    double residual[kLayers + 1]{};
    rows.Branch("event", &event);
    rows.Branch("direction", &i_dir);
    rows.Branch("method", &i_method);
    rows.Branch("status", &status);
    rows.Branch("failure", &failure);
    rows.Branch("phase_group", &phase);
    rows.Branch("sharing_group", &sharing_group);
    rows.Branch("sharing", &sharing);
    rows.Branch("track_mid_y_mm", &y_mm);
    rows.Branch("charge_ne", charge.data(), "charge_ne[5]/D");
    rows.Branch("truth_ne", truth.data(), "truth_ne[5]/D");
    rows.Branch("residual_ne", residual, "residual_ne[6]/D");

    struct Statistics {
        int entries = 0, failed = 0, zeros = 0;
        double sum = 0., squares = 0.;
    };
    using LayerStatistics = std::array<Statistics, kLayers + 1>;
    std::vector<LayerStatistics> stats[kMethods][2];
    for (auto& per_method : stats)
        for (auto& per_direction : per_method)
            per_direction.resize(groups + 1);
    const double missing = std::numeric_limits<double>::quiet_NaN();
    std::map<std::pair<int,int>, bool> paired;
    int failures = 0;
    for (Long64_t entry = 0; entry < validation->GetEntries(); ++entry) {
        if (validation->GetEntry(entry) <= 0)
            throw std::runtime_error("Cannot read marginal validation result");
        if (source_method != 5 || !total_waveforms.count(event))
            continue;
        const auto key = std::make_pair(event, i_dir);
        if (i_dir < 0 || i_dir > 1 || phase < 0 || phase >= groups || sharing_group >= groups ||
            !paired.emplace(key, true).second)
            throw std::runtime_error("Invalid or duplicate marginal validation event");
        const auto& data = total_waveforms.at(event)[i_dir];
        if (data.size() != size_t(response[i_dir]->GetNrows()))
            throw std::runtime_error("Wrong validation waveform size");
        const TVectorD observed(data.size(), data.data());
        const auto old = reference.find(key);
        for (i_method = 0; i_method < kMethods; ++i_method) {
            charge.fill(missing);
            std::fill_n(residual, kLayers + 1, missing);
            status = 0;
            failure.clear();
            if (i_method == 0 && old != reference.end())
                charge = old->second;
            else if (i_method == 2 && use_subtract_sharing_mean && source_status == 0)
                charge = gls_charge;
            else if (i_method == 0 || (use_subtract_sharing_mean && (i_method == 2 || sharing_group < 0))) {
                status = 1;
                failure = "missing successful reference or Sharing group";
            } else {
                TVectorD waveform(observed);
                if (use_subtract_sharing_mean)
                    waveform -= *mean[i_dir][sharing_group];
                try {
                    if (!Finite(waveform))
                        throw std::runtime_error("Nonfinite waveform");
                    TVectorD q(kLayers);
                    if (i_method == 1)
                        q = SolveNNLSLawHanson(waveform, *response[i_dir]).first;
                    else if (i_method == 2)
                        q = (*global_matrix[i_dir]) * waveform;
                    else
                        q = SolveGLSNNLS(waveform, *response[i_dir], *covariance[i_dir]).first;
                    if (!Finite(q))
                        throw std::runtime_error("Nonfinite fitted charge");
                    for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                        charge[i_layer] = q(i_layer);
                } catch (const std::runtime_error& error) {
                    status = 2;
                    failure = error.what();
                }
            }
            if (status == 0) {
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    residual[i_layer] = charge[i_layer] - truth[i_layer];
                residual[kLayers] = std::accumulate(charge.begin(), charge.end(), 0.) -
                                   std::accumulate(truth.begin(), truth.end(), 0.);
            }
            failures += status != 0;
            if (rows.Fill() < 0)
                throw std::runtime_error("Cannot save NNLS validation row");
            for (int i_group : {phase, groups}) {
                for (int i_layer = 0; i_layer <= kLayers; ++i_layer) {
                    auto& s = stats[i_method][i_dir][i_group][i_layer];
                    if (status != 0) {
                        ++s.failed;
                        continue;
                    }
                    ++s.entries;
                    s.zeros += i_layer < kLayers && charge[i_layer] == 0.;
                    s.sum += residual[i_layer];
                    s.squares += residual[i_layer] * residual[i_layer];
                }
            }
        }
    }
    if (paired.size() != 2 * total_waveforms.size() || paired.empty())
        throw std::runtime_error("Incomplete X/Y validation pairing");

    TTree summary("summary", "phase_group=-1 all; layer=-1 total");
    int count = 0, failed = 0, zero = 0, layer = 0;
    double bias = 0., rmse = 0.;
    summary.Branch("method", &i_method);
    summary.Branch("direction", &i_dir);
    summary.Branch("phase_group", &phase);
    summary.Branch("layer", &layer);
    summary.Branch("events", &count);
    summary.Branch("failed", &failed);
    summary.Branch("zero_events", &zero);
    summary.Branch("bias_ne", &bias);
    summary.Branch("rmse_ne", &rmse);
    for (i_method = 0; i_method < kMethods; ++i_method)
        for (i_dir = 0; i_dir < 2; ++i_dir)
            for (int i_group = 0; i_group <= groups; ++i_group)
                for (int i_layer = 0; i_layer <= kLayers; ++i_layer) {
                    const auto& s = stats[i_method][i_dir][i_group][i_layer];
                    phase = i_group == groups ? -1 : i_group;
                    layer = i_layer == kLayers ? -1 : i_layer;
                    count = s.entries;
                    failed = s.failed;
                    zero = i_layer == kLayers ? -1 : s.zeros;
                    bias = count ? s.sum / count : missing;
                    rmse = count ? std::sqrt(s.squares / count) : missing;
                    if (summary.Fill() < 0)
                        throw std::runtime_error("Cannot save NNLS summary row");
                }
    if (rows.Write() <= 0 || summary.Write() <= 0)
        throw std::runtime_error("Cannot write NNLS results");
    TNamed("solve_status", failures == 0 ? "success" : "validation failures recorded").Write();
}
