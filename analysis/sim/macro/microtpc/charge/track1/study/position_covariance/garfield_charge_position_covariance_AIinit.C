#include "../../../../../../pubilc/MatrixUtils.h"
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>
#include <TSystem.h>

namespace charge_position_study {
constexpr int kLayers = 5;
constexpr int kStandardMethods = 8;
constexpr int kNoMeanMethods = 3;
constexpr std::array<const char*, kStandardMethods> kMethodNames{
    "fixed", "noisy_global", "true_y_mean", "true_y_covariance", "true_y_both",
    "sharing_mean", "sharing_covariance", "sharing_both"
};
constexpr std::array<const char*, kStandardMethods> kMarginalMethodNames{
    "fixed", "marginal_global", "true_y_mean_global_marginal", "true_y_marginal_covariance",
    "true_y_mean_local_marginal", "sharing_mean_global_marginal", "sharing_marginal_covariance",
    "sharing_mean_local_marginal"
};
constexpr std::array<const char*, kNoMeanMethods> kNoMeanMethodNames{
    "no_mean_global", "no_mean_true_y_covariance", "no_mean_sharing_covariance"
};

struct Event {
    int id = 0;
    bool is_training = false;
    double y_mm = 0.;
    double sharing = std::numeric_limits<double>::quiet_NaN();
    std::array<int, 2> group{};
    std::array<double, kLayers> truth{};
    std::array<std::vector<double>, 2> observed;
};

struct Model {
    TVectorD mean;
    TMatrixD covariance;
    TMatrixD mat_charge_matrix;
    double condition = 0.;
    int training_count = 0;
    std::string status;
};

struct ResidualStatistics {
    int events = 0;
    int failed = 0;
    double sum = 0.;
    double sum_squared = 0.;
};
}

// 输入须为同批事例、相同顺序的模拟树及 track1 total/strip 准备文件。
// 总波形用于 GLS，带噪 Y 条波形只用于计算共享比例；既有 GLS 须启用训练均值修正。
// 真值电荷用于残差均值训练与评分；边际协方差只使用训练观测。真值 Y 用于位置组与分段评分。
void garfield_charge_position_covariance_AIinit(const char* total_file, const char* strip_file,
                                                 const char* simulation_file, const char* fixed_file,
                                                 const char* output_file, int validation_limit = 0,
                                                 bool use_marginal_covariance = false, int n_groups = 4,
                                                 bool use_include_no_mean = false) {
    using namespace charge_position_study;
    TFile total(total_file, "READ"), strip(strip_file, "READ"), simulation(simulation_file, "READ"),
          fixed(fixed_file, "READ");
    auto* totals = total.Get<TTree>("observations");
    auto* strips = strip.Get<TTree>("observations");
    auto* positions = simulation.Get<TTree>("tree");
    auto* geometry = simulation.Get<TTree>("simulation_metadata");
    const auto* fixed_status = fixed.Get<TNamed>("solve_status");
    const auto* n_training = total.Get<TParameter<int>>("training_events");
    if (!totals || !strips || !positions || !geometry || !n_training || !fixed_status ||
        std::string(fixed_status->GetTitle()) != "success" ||
        totals->GetEntries() != strips->GetEntries() || totals->GetEntries() > positions->GetEntries() ||
        validation_limit < 0 || n_groups < 2 || n_groups > n_training->GetVal())
        throw std::runtime_error("Invalid position study input files or event counts");

    const TMatrixD* response[2]{}, *fixed_matrix[2]{};
    const TVectorD* fixed_mean[2]{};
    int n_samples = 0;
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        const char axis = 'X' + i_dir;
        response[i_dir] = total.Get<TMatrixD>(Form("A_%c", axis));
        fixed_matrix[i_dir] = fixed.Get<TMatrixD>(Form("M_%c", axis));
        fixed_mean[i_dir] = total.Get<TVectorD>(Form("wave_residual_mean_%c", axis));
        if (!response[i_dir] || !fixed_matrix[i_dir] || !fixed_mean[i_dir])
            throw std::runtime_error("Missing total waveform response or fixed GLS calibration");
        if (i_dir == 0)
            n_samples = response[i_dir]->GetNrows();
        if (n_samples <= 0 || response[i_dir]->GetNrows() != n_samples ||
            response[i_dir]->GetNcols() != kLayers || fixed_matrix[i_dir]->GetNrows() != kLayers ||
            fixed_matrix[i_dir]->GetNcols() != n_samples || fixed_mean[i_dir]->GetNrows() != n_samples)
            throw std::runtime_error("Invalid waveform response or GLS matrix dimensions");
    }

    double pitch_mm = 0., y_mm = 0., truth[kLayers]{};
    int n_strips = 0, event_id = 0, strip_event = 0, sim_event = 0;
    bool is_training = false, is_strip_training = false;
    std::vector<double>* samples[2]{}, *strip_samples = nullptr;
    std::vector<int>* directions = nullptr;
    positions->SetBranchStatus("*", 0);
    positions->SetBranchStatus("event", 1);
    positions->SetBranchStatus("track_mid_y", 1);
    strips->SetBranchStatus("*", 0);
    for (const char* branch : {"event", "calibration", "types", "observed"})
        strips->SetBranchStatus(branch, 1);
    if (geometry->SetBranchAddress("pitch", &pitch_mm) < 0 ||
        geometry->SetBranchAddress("nStrips", &n_strips) < 0 || geometry->GetEntry(0) <= 0 ||
        !std::isfinite(pitch_mm) || pitch_mm <= 0. || n_strips < 1 ||
        positions->SetBranchAddress("event", &sim_event) < 0 ||
        positions->SetBranchAddress("track_mid_y", &y_mm) < 0 ||
        strips->SetBranchAddress("event", &strip_event) < 0 ||
        strips->SetBranchAddress("calibration", &is_strip_training) < 0 ||
        strips->SetBranchAddress("types", &directions) < 0 ||
        strips->SetBranchAddress("observed", &strip_samples) < 0 ||
        totals->SetBranchAddress("event", &event_id) < 0 ||
        totals->SetBranchAddress("calibration", &is_training) < 0 ||
        totals->SetBranchAddress("truth_ne", truth) < 0 ||
        totals->SetBranchAddress("observed_X", &samples[0]) < 0 ||
        totals->SetBranchAddress("observed_Y", &samples[1]) < 0)
        throw std::runtime_error("Missing position study input branches");

    // 以模拟抽样中心左侧半个 pitch 为条内相位原点。
    const double phase_origin_mm = 0.5 * (n_strips - 1) * pitch_mm;
    std::vector<Event> events;
    std::vector<double> training_sharing;
    const Long64_t entries = validation_limit > 0
        ? std::min(totals->GetEntries(), Long64_t(n_training->GetVal()) + validation_limit)
        : totals->GetEntries();
    events.reserve(entries);
    for (Long64_t i = 0; i < entries; ++i) {
        if (totals->GetEntry(i) <= 0 || strips->GetEntry(i) <= 0 || positions->GetEntry(i) <= 0 ||
            event_id != strip_event || event_id != sim_event || is_training != is_strip_training ||
            is_training != (i < n_training->GetVal()) || !directions || !strip_samples ||
            strip_samples->size() != directions->size() * n_samples || !std::isfinite(y_mm))
            throw std::runtime_error("Mismatched observation or event at row " + std::to_string(i));
        Event row;
        row.id = event_id;
        row.is_training = is_training;
        row.y_mm = y_mm;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            row.truth[i_layer] = truth[i_layer];
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            if (!samples[i_dir] || int(samples[i_dir]->size()) != n_samples)
                throw std::runtime_error("Invalid total waveform size at event " + std::to_string(event_id));
            row.observed[i_dir] = *samples[i_dir];
        }
        const double position_in_pitches = (y_mm - phase_origin_mm) / pitch_mm;
        const double phase = position_in_pitches - std::floor(position_in_pitches);
        row.group[0] = std::min(int(n_groups * phase), n_groups - 1);
        double positive_sum = 0., largest = 0.;
        for (size_t i_strip = 0; i_strip < directions->size(); ++i_strip) {
            if (directions->at(i_strip) != 1)
                continue;
            const auto begin = strip_samples->begin() + i_strip * n_samples;
            // 同一采样间隔在积分比值中约去。各条先做有符号积分，再取正积分。
            const double integral = std::accumulate(begin, begin + n_samples, 0.);
            if (!std::isfinite(integral))
                throw std::runtime_error("Nonfinite Y strip integral at event " + std::to_string(event_id));
            if (integral > 0.) {
                positive_sum += integral;
                largest = std::max(largest, integral);
            }
        }
        if (positive_sum > 0.) {
            row.sharing = 1. - largest / positive_sum;
            if (is_training)
                training_sharing.push_back(row.sharing);
        }
        events.push_back(std::move(row));
    }
    if (training_sharing.size() < n_groups || n_training->GetVal() >= int(events.size()))
        throw std::runtime_error("Insufficient training or validation observations");
    std::sort(training_sharing.begin(), training_sharing.end());
    std::vector<double> sharing_edges(n_groups - 1);
    for (int i_bin = 1; i_bin < n_groups; ++i_bin) {
        const size_t right = (i_bin * training_sharing.size() + n_groups - 1) / n_groups;
        sharing_edges[i_bin - 1] = 0.5 * (training_sharing[right - 1] + training_sharing[right]);
    }
    for (auto& row : events) {
        if (!std::isfinite(row.sharing)) {
            row.group[1] = -1;
            continue;
        }
        int group = 0;
        while (group < static_cast<int>(sharing_edges.size()) && sharing_edges[group] <= row.sharing)
            ++group;
        row.group[1] = group;
    }

    // ===== 2. 训练全局与条件模型 =====
    // 0 为全局，随后 nGroups 个真值 Y 相位组，再随后 nGroups 个波形共享组。
    const int n_models = 1 + 2 * n_groups;
    std::vector<int> group_counts(n_models);
    for (const auto& row : events) {
        if (!row.is_training)
            break;
        ++group_counts[0];
        ++group_counts[1 + row.group[0]];
        if (row.group[1] >= 0)
            ++group_counts[1 + n_groups + row.group[1]];
    }
    std::vector<Model> models[2]{std::vector<Model>(n_models), std::vector<Model>(n_models)};
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        std::vector<TMatrixD> training_residuals(n_models);
        std::vector<TMatrixD> training_observations(n_models);
        for (int i_model = 0; i_model < n_models; ++i_model) {
            if (group_counts[i_model] >= 2) {
                training_residuals[i_model].ResizeTo(group_counts[i_model], n_samples);
                if (use_marginal_covariance)
                    training_observations[i_model].ResizeTo(group_counts[i_model], n_samples);
            }
        }
        std::vector<int> next_row(n_models);
        for (const auto& row : events) {
            if (!row.is_training)
                break;
            const TVectorD observed(n_samples, row.observed[i_dir].data());
            const TVectorD truth_charge(kLayers, row.truth.data());
            const TVectorD residual = observed - (*response[i_dir]) * truth_charge;
            for (int i_model : {0, 1 + row.group[0], row.group[1] < 0 ? -1 : 1 + n_groups + row.group[1]}) {
                if (i_model >= 0 && group_counts[i_model] >= 2) {
                    if (use_marginal_covariance)
                        TMatrixDRow(training_observations[i_model], next_row[i_model]) = observed;
                    TMatrixDRow(training_residuals[i_model], next_row[i_model]) = residual;
                    ++next_row[i_model];
                }
            }
        }
        for (int i_model = 0; i_model < n_models; ++i_model) {
            auto& model = models[i_dir][i_model];
            model.training_count = group_counts[i_model];
            if (model.training_count < 2) {
                model.status = "fewer than two training observations";
                continue;
            }
            const auto& residuals = training_residuals[i_model];
            model.mean.ResizeTo(n_samples);
            model.mean = SimAnalysis::Mean(residuals);
            model.covariance.ResizeTo(n_samples, n_samples);
            // 边际协方差逐采样点减组内观测均值，分母 N−1；两种协方差均已含 ADC 涨落。
            const auto& covariance_samples = use_marginal_covariance ? training_observations[i_model] : residuals;
            model.covariance = SimAnalysis::Covariance(covariance_samples);
            try {
                const auto solve = SimAnalysis::StableWhiten(*response[i_dir], model.covariance);
                model.mat_charge_matrix.ResizeTo(solve.M);
                model.mat_charge_matrix = solve.M;
                model.condition = solve.conditionV;
                model.status = "success";
            } catch (const std::exception& error) {
                model.status = error.what();
            }
        }
    }

    // ===== 3. 固定标定后计算验证电荷，保存模型、逐事例结果和分相位统计 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "NEW");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create position study output");
    TNamed("total_prepared_file", total_file).Write();
    TNamed("strip_prepared_file", strip_file).Write();
    TNamed("simulation_file", simulation_file).Write();
    TNamed("fixed_gls_file", fixed_file).Write();
    TNamed("definition", "ADC waveform residual = observed - A*MC; local residual mean and sample covariance from training only; validation charge in avalanche electrons. Optional no-mean methods solve from the prepared waveform without subtracting a residual mean.").Write();
    TNamed("covariance_source", use_marginal_covariance ? "observed_waveform_marginal" : "waveform_residual").Write();
    TNamed("grouping", "Y phase uses equal bins over one pitch starting half a pitch below detector center; Y strip sharing = 1 - max(positive integrals)/sum(positive integrals), split at midpoints of adjacent training order statistics.").Write();
    TParameter<int>("position_groups", n_groups).Write();
    TParameter<int>("includes_no_mean_gls", use_include_no_mean).Write();
    TParameter<double>("pitch_mm", pitch_mm).Write();
    TParameter<double>("phase_origin_mm", phase_origin_mm).Write();
    TParameter<int>("training_events", n_training->GetVal()).Write();
    TParameter<int>("training_events_without_sharing", n_training->GetVal() - int(training_sharing.size())).Write();
    TVectorD(n_groups - 1, sharing_edges.data()).Write("sharing_edges");
    const auto& names = use_marginal_covariance ? kMarginalMethodNames : kMethodNames;
    for (int i_method = 0; i_method < kStandardMethods; ++i_method)
        TNamed(Form("method_%d", i_method), names[i_method]).Write();
    const int n_methods = kStandardMethods + (use_include_no_mean ? kNoMeanMethods : 0);
    for (int i_method = kStandardMethods; i_method < n_methods; ++i_method)
        TNamed(Form("method_%d", i_method), kNoMeanMethodNames[i_method - kStandardMethods]).Write();
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        for (int i_model = 0; i_model < n_models; ++i_model) {
            auto& model = models[i_dir][i_model];
            const std::string name = std::string(1, 'X' + i_dir) + "_" + std::to_string(i_model);
            TNamed(("model_status_" + name).c_str(), model.status.c_str()).Write();
            TParameter<int>(("model_training_" + name).c_str(), model.training_count).Write();
            if (model.training_count >= 2) {
                model.mean.Write(("mean_" + name).c_str());
                model.covariance.Write(("Vwave_" + name).c_str());
            }
            if (model.status == "success") {
                model.mat_charge_matrix.Write(("M_" + name).c_str());
                TParameter<double>(("condition_" + name).c_str(), model.condition).Write();
            }
        }
    }

    int i_dir = 0, i_method = 0, phase_group = 0, sharing_group = 0, status = 0;
    double sharing = 0., charge[kLayers]{}, residual_ne[kLayers + 1]{};
    TTree validation("validation", "status: 0 success, 1 no positive Y integral, 2 missing model, 3 nonfinite charge");
    validation.Branch("event", &event_id);
    validation.Branch("direction", &i_dir);
    validation.Branch("method", &i_method);
    validation.Branch("status", &status);
    validation.Branch("track_mid_y_mm", &y_mm);
    validation.Branch("phase_group", &phase_group);
    validation.Branch("sharing", &sharing);
    validation.Branch("sharing_group", &sharing_group);
    validation.Branch("charge_ne", charge, "charge_ne[5]/D");
    validation.Branch("truth_ne", truth, "truth_ne[5]/D");
    validation.Branch("residual_ne", residual_ne, "residual_ne[6]/D");

    using LayerStatistics = std::array<ResidualStatistics, kLayers + 1>;
    std::vector<std::array<std::vector<LayerStatistics>, 2>> stats(n_methods);
    for (auto& per_method : stats)
        for (auto& per_direction : per_method)
            per_direction.resize(n_groups + 1);
    int failures = 0;
    for (const auto& row : events) {
        if (row.is_training)
            continue;
        event_id = row.id;
        y_mm = row.y_mm;
        phase_group = row.group[0];
        sharing = row.sharing;
        sharing_group = row.group[1];
        std::copy(row.truth.begin(), row.truth.end(), truth);
        for (i_dir = 0; i_dir < 2; ++i_dir) {
            const TVectorD observed(n_samples, row.observed[i_dir].data());
            const auto& global = models[i_dir][0];
            const auto& position = models[i_dir][1 + phase_group];
            const auto* shared = sharing_group >= 0 ? &models[i_dir][1 + n_groups + sharing_group] : nullptr;
            const Model* means[]{nullptr, &global, &position, &global, &position, shared, &global, shared};
            const Model* weights[]{nullptr, &global, &global, &position, &position, &global, shared, shared,
                &global, &position, shared};
            for (i_method = 0; i_method < n_methods; ++i_method) {
                const auto* mean = i_method == 0 ? fixed_mean[i_dir] : nullptr;
                const auto* matrix = i_method == 0 ? fixed_matrix[i_dir] : nullptr;
                status = 0;
                if (i_method > 0) {
                    const auto* weight_model = weights[i_method];
                    const auto* mean_model = i_method < kStandardMethods ? means[i_method] : nullptr;
                    if (!weight_model || (i_method < kStandardMethods && !mean_model))
                        status = 1;
                    else if ((mean_model && mean_model->training_count < 2) || weight_model->status != "success")
                        status = 2;
                    else {
                        if (mean_model)
                            mean = &mean_model->mean;
                        matrix = &weight_model->mat_charge_matrix;
                    }
                }
                const double missing = std::numeric_limits<double>::quiet_NaN();
                std::fill_n(charge, kLayers, missing);
                std::fill_n(residual_ne, kLayers + 1, missing);
                if (status == 0) {
                    TVectorD waveform(observed);
                    if (mean)
                        waveform -= *mean;
                    const TVectorD fitted = (*matrix) * waveform;
                    if (!std::all_of(fitted.GetMatrixArray(), fitted.GetMatrixArray() + kLayers,
                                     [](double q) { return std::isfinite(q); })) {
                        status = 3;
                    } else {
                        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                            charge[i_layer] = fitted(i_layer);
                            residual_ne[i_layer] = charge[i_layer] - truth[i_layer];
                        }
                        residual_ne[kLayers] = std::accumulate(charge, charge + kLayers, 0.) -
                                              std::accumulate(truth, truth + kLayers, 0.);
                    }
                }
                failures += status != 0;
                if (validation.Fill() < 0)
                    throw std::runtime_error("Cannot write validation row");
                for (int i_phase_group : {phase_group, n_groups}) {
                    for (int i_layer = 0; i_layer <= kLayers; ++i_layer) {
                        auto& stat = stats[i_method][i_dir][i_phase_group][i_layer];
                        if (status != 0) {
                            ++stat.failed;
                            continue;
                        }
                        ++stat.events;
                        stat.sum += residual_ne[i_layer];
                        stat.sum_squared += residual_ne[i_layer] * residual_ne[i_layer];
                    }
                }
            }
        }
    }
    TTree summary("summary", "phase_group=-1 all; layer=-1 total");
    int i_layer = 0, count = 0, failed = 0;
    double bias = 0., rmse = 0.;
    summary.Branch("method", &i_method);
    summary.Branch("direction", &i_dir);
    summary.Branch("phase_group", &phase_group);
    summary.Branch("layer", &i_layer);
    summary.Branch("events", &count);
    summary.Branch("failed", &failed);
    summary.Branch("bias_ne", &bias);
    summary.Branch("rmse_ne", &rmse);
    for (i_method = 0; i_method < n_methods; ++i_method)
        for (i_dir = 0; i_dir < 2; ++i_dir)
            for (int i_phase_group = 0; i_phase_group <= n_groups; ++i_phase_group)
                for (int i_group = 0; i_group <= kLayers; ++i_group) {
                    const auto& stat = stats[i_method][i_dir][i_phase_group][i_group];
                    phase_group = i_phase_group == n_groups ? -1 : i_phase_group;
                    i_layer = i_group == kLayers ? -1 : i_group;
                    count = stat.events;
                    failed = stat.failed;
                    bias = count ? stat.sum / count : std::numeric_limits<double>::quiet_NaN();
                    rmse = count ? std::sqrt(stat.sum_squared / count) : std::numeric_limits<double>::quiet_NaN();
                    if (summary.Fill() < 0)
                        throw std::runtime_error("Cannot write summary row");
                }
    if (validation.Write() <= 0 || summary.Write() <= 0)
        throw std::runtime_error("Cannot write position study validation results");
    TNamed("solve_status", failures == 0 ? "success" : "validation failures recorded").Write();
}
