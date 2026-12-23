#include "../../../../../../../pubilc/WaveformProcessing.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TTree.h>

#include <array>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <tuple>

namespace {

template <typename T>
void read_branch_position_templates(TTree& tree, const char* branch, T* address) {
    tree.SetBranchStatus(branch, 1);
    if (tree.SetBranchAddress(branch, address) < 0)
        throw std::runtime_error(std::string("无法读取分支：") + branch);
}

}  // namespace

// 输入为 tier0 physical_strip shaped replay、完整基线结果。训练使用偶数事例；
// 验证按基线树的奇数事例顺序读取，可用 maxValidationEntries 只评分前若干个。
void garfield_singleelectron_x_position_templates_AIinit(const char* raw_file, const char* baseline_file,
                                                         const char* output_file, Long64_t max_validation_entries = 0) {
    constexpr int kStrips = 3, kSamples = 27, kDimensions = kStrips * kSamples, kMethods = 3;
    constexpr double kSampleDtNs = 25., kPitchMm = .4;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    if (max_validation_entries < 0)
        throw std::runtime_error("验证事例上限必须非负");
    TFile file_raw(raw_file, "READ"), file_base(baseline_file, "READ");
    auto* t_waves = file_raw.Get<TTree>("tree");
    auto* t_endpoints = file_raw.Get<TTree>("tree2");
    auto* t_baseline = file_base.Get<TTree>("data/events");
    const auto* named_base_status = file_base.Get<TNamed>("data/solve_status");
    if (!t_waves || !t_endpoints || t_waves->GetEntries() != t_endpoints->GetEntries() ||
        !t_baseline || !named_base_status || TString(named_base_status->GetTitle()) != "success")
        throw std::runtime_error("无法读取波形、漂移终点或完整基线结果");

    int event = 0, endpoint_event = 0, x_strip = 0, phase = 0, region_x = 0;
    Long64_t source_entry = -1;
    double truth_mm = 0.;
    std::array<std::vector<double>*, kStrips> arr_signals{};
    std::vector<double>* vec_times = nullptr;
    t_waves->SetBranchStatus("*", 0);
    read_branch_position_templates(*t_waves, "event", &event);
    read_branch_position_templates(*t_waves, "source_entry", &source_entry);
    read_branch_position_templates(*t_waves, "x_strip", &x_strip);
    read_branch_position_templates(*t_waves, "phase", &phase);
    read_branch_position_templates(*t_waves, "region_x", &region_x);
    read_branch_position_templates(*t_waves, "t", &vec_times);
    for (int i_strip = 0; i_strip < kStrips; ++i_strip)
        read_branch_position_templates(*t_waves, Form("sigx%d_conv", i_strip), &arr_signals[i_strip]);
    t_endpoints->SetBranchStatus("*", 0);
    read_branch_position_templates(*t_endpoints, "event", &endpoint_event);
    read_branch_position_templates(*t_endpoints, "xe1", &truth_mm);
    int baseline_event = 0, baseline_phase = 0, vec_baseline_status[3]{};
    bool is_unseen_source = false;
    double baseline_truth_mm = 0., vec_baseline_position[3]{};
    Long64_t baseline_source = -1;
    t_baseline->SetBranchStatus("*", 0);
    read_branch_position_templates(*t_baseline, "event", &baseline_event);
    read_branch_position_templates(*t_baseline, "source_entry", &baseline_source);
    read_branch_position_templates(*t_baseline, "unseen_source", &is_unseen_source);
    read_branch_position_templates(*t_baseline, "phase", &baseline_phase);
    read_branch_position_templates(*t_baseline, "truth_x_mm", &baseline_truth_mm);
    read_branch_position_templates(*t_baseline, "position_mm", vec_baseline_position);
    read_branch_position_templates(*t_baseline, "status", vec_baseline_status);

    // 行布局：物理条号 × 27 + 时间下标。每个事例在训练和验证使用同一采样窗。
    std::array<double, kDimensions> vec_observed{};
    auto signal_strip_mask = [](const std::array<double, kDimensions>& vec_waveform) {
        int mask = 0;
        for (int i_dim = 0; i_dim < kDimensions; ++i_dim) {
            if (vec_waveform[i_dim] != 0.)
                mask |= 1 << (i_dim / kSamples);
        }
        return mask;
    };
    auto load_observation = [&](Long64_t i_entry) {
        if (t_endpoints->GetEntry(i_entry) <= 0 || event != endpoint_event || !std::isfinite(truth_mm) ||
            !vec_times || vec_times->size() != 140 || source_entry < 0)
            throw std::runtime_error("波形与真值未对齐");
        for (int i_strip = 0; i_strip < kStrips; ++i_strip) {
            if (!arr_signals[i_strip] || arr_signals[i_strip]->size() != vec_times->size())
                throw std::runtime_error("波形长度无效");
            for (int i_t = 0; i_t < kSamples; ++i_t) {
                const int i_sample = 5 * (i_t + 1);
                const double value = arr_signals[i_strip]->at(i_sample);
                if (vec_times->at(i_sample) != (i_t + 1) * kSampleDtNs || !std::isfinite(value))
                    throw std::runtime_error("波形幅度或时间网格无效");
                vec_observed[i_strip * kSamples + i_t] = value;
            }
        }
    };

    // ===== 1. 偶数训练事例：重心线性回归和现有 X 查库格的平均波形 =====
    struct PositionTemplate {
        std::array<double, kDimensions> vec_waveform{};
        double position_mm = 0., squared_norm = 0.;
        Long64_t count = 0;
        int strip_mask = 0;
    };
    std::map<std::tuple<int, int, int>, PositionTemplate> map_templates;
    Long64_t n_training = 0, n_linear = 0;
    double sum_x = 0., sum_y = 0., sum_xx = 0., sum_xy = 0.;
    for (Long64_t i_entry = 0; i_entry < t_waves->GetEntries(); ++i_entry) {
        if (t_waves->GetEntry(i_entry) <= 0)
            throw std::runtime_error("读取训练事例失败");
        if (event % 2 != 0)
            continue;
        load_observation(i_entry);
        if (x_strip < 0 || x_strip >= kStrips || phase < 0 || phase > 3 || region_x < 0 || region_x >= 10)
            throw std::runtime_error("训练查库格或物理条号无效");
        auto& model = map_templates[{x_strip, phase, region_x}];
        ++model.count;
        ++n_training;
        model.position_mm += truth_mm;
        for (int i_dim = 0; i_dim < kDimensions; ++i_dim)
            model.vec_waveform[i_dim] += vec_observed[i_dim];

        double positive_integral = 0., moment = 0.;
        for (int i_strip = 0; i_strip < kStrips; ++i_strip) {
            const double integral = SimAnalysis::WaveformIntegral(vec_observed.data() + i_strip * kSamples, kSamples, kSampleDtNs);
            const double weight = std::max(0., integral);
            positive_integral += weight;
            moment += weight * ((i_strip + .5) * kPitchMm);
        }
        if (positive_integral > 0.) {
            const double centroid = moment / positive_integral;
            ++n_linear;
            sum_x += centroid;
            sum_y += truth_mm;
            sum_xx += centroid * centroid;
            sum_xy += centroid * truth_mm;
        }
    }
    if (n_linear < 2 || map_templates.empty())
        throw std::runtime_error("训练事例不足");
    const double centered_xx = sum_xx - sum_x * sum_x / n_linear;
    if (!(centered_xx > 0.))
        throw std::runtime_error("训练重心没有可拟合的方差");
    const double slope = (sum_xy - sum_x * sum_y / n_linear) / centered_xx;
    const double intercept_mm = (sum_y - slope * sum_x) / n_linear;

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie())
        throw std::runtime_error("无法创建位置模板输出");
    auto* dir_data = file_out.mkdir("data");
    dir_data->cd();
    TNamed named_status("solve_status", "failed");
    named_status.Write();
    TNamed("raw_file", raw_file).Write();
    TNamed("baseline_file", baseline_file).Write();
    TNamed("definition", "method=0 偶数训练事例用 OLS 拟合 xe1 对截零积分重心；"
           "method=1 按(x_strip,phase,region_x)建三条物理波形的算术均值，候选位置为该组训练 xe1 算术均值。"
           "使用25–675 ns共27点，验证用三条共用非负幅度等权最小二乘，遍历全部候选；"
           "method=2 与 method=1 同一拟合，候选的有信号物理条集合必须与观测完全一致。"
           "无额外加噪，27点中任一点严格非零即为有信号条；掩码第i位对应物理条i。"
           "并列取字典序首个候选，模板无正投影的status=1，无匹配条集合的status=3。训练标签不参与验证重建。"
           "population 与 phase_group 沿用基线；beyond_half_pitch 计 |position-xe1|>0.2 mm。").Write();
    TParameter<Long64_t>("training_count", n_training).Write();
    TParameter<Long64_t>("linear_training_count", n_linear).Write();
    TParameter<Long64_t>("max_validation_entries", max_validation_entries).Write();
    TParameter<double>("linear_intercept_mm", intercept_mm).Write();
    TParameter<double>("linear_slope", slope).Write();
    int template_index = 0, template_strip_mask = 0;
    Long64_t template_count = 0;
    double template_position_mm = 0., vec_template_waveform[kDimensions]{};
    TTree t_templates("templates", "训练波形模板，行布局为物理条号×27+时间下标");
    t_templates.Branch("template", &template_index);
    t_templates.Branch("x_strip", &x_strip);
    t_templates.Branch("phase", &phase);
    t_templates.Branch("region_x", &region_x);
    t_templates.Branch("count", &template_count);
    t_templates.Branch("position_mm", &template_position_mm);
    t_templates.Branch("strip_mask", &template_strip_mask);
    t_templates.Branch("waveform", vec_template_waveform, "waveform[81]/D");
    for (auto& item : map_templates) {
        auto& key = item.first;
        auto& model = item.second;
        std::tie(x_strip, phase, region_x) = key;
        template_count = model.count;
        model.position_mm /= model.count;
        for (int i_dim = 0; i_dim < kDimensions; ++i_dim) {
            model.vec_waveform[i_dim] /= model.count;
            vec_template_waveform[i_dim] = model.vec_waveform[i_dim];
        }
        model.squared_norm = std::inner_product(model.vec_waveform.begin(), model.vec_waveform.end(), model.vec_waveform.begin(), 0.);
        if (!(model.squared_norm > 0.) || !std::isfinite(model.squared_norm))
            throw std::runtime_error("候选平均波形范数无效");
        model.strip_mask = signal_strip_mask(model.vec_waveform);
        template_strip_mask = model.strip_mask;
        template_position_mm = model.position_mm;
        t_templates.Fill();
        ++template_index;
    }
    t_templates.Write();

    // ===== 2. 奇数事例盲重建，匹配基线事例元数据后评分 =====
    struct PositionStatistics {
        Long64_t count = 0, success = 0, n_tail = 0;
        double sum = 0., sum_squares = 0.;
    };
    PositionStatistics arr_stats[2][3][kMethods];
    double vec_position[kMethods]{}, vec_residual[kMethods]{}, vec_fitted_scale[2]{};
    int vec_status[kMethods]{}, vec_best_template[2]{}, observed_strip_mask = 0;
    TTree events("events", "三种位置方法的逐事例验证结果");
    events.Branch("event", &event);
    events.Branch("source_entry", &source_entry);
    events.Branch("unseen_source", &is_unseen_source);
    events.Branch("phase", &phase);
    events.Branch("truth_x_mm", &truth_mm);
    events.Branch("position_mm", vec_position, "position_mm[3]/D");
    events.Branch("residual_mm", vec_residual, "residual_mm[3]/D");
    events.Branch("status", vec_status, "status[3]/I");
    events.Branch("best_template", &vec_best_template[0]);
    events.Branch("template_scale", &vec_fitted_scale[0]);
    events.Branch("matched_best_template", &vec_best_template[1]);
    events.Branch("matched_template_scale", &vec_fitted_scale[1]);
    events.Branch("observed_strip_mask", &observed_strip_mask);
    for (Long64_t i_entry = 0; i_entry < t_waves->GetEntries(); ++i_entry) {
        if (t_waves->GetEntry(i_entry) <= 0)
            throw std::runtime_error("读取验证事例失败");
        if (event % 2 == 0)
            continue;
        load_observation(i_entry);
        if (t_baseline->GetEntry(events.GetEntries()) <= 0 || event != baseline_event ||
            truth_mm != baseline_truth_mm || source_entry != baseline_source || phase != baseline_phase ||
            phase < 0 || phase > 3)
            throw std::runtime_error("验证事例与基线不一致");

        vec_status[0] = vec_baseline_status[2];
        vec_position[0] = vec_status[0] == 0 ? intercept_mm + slope * vec_baseline_position[2] : nan;
        // 拟合 min ||y-aA||²，a>=0。候选间比较可消去共有项 ||y||²。
        observed_strip_mask = signal_strip_mask(vec_observed);
        bool has_matching_template = false;
        double vec_best_reduction[2]{};
        for (int i_search = 0; i_search < 2; ++i_search) {
            vec_best_template[i_search] = -1;
            vec_fitted_scale[i_search] = 0.;
            vec_position[i_search + 1] = nan;
        }
        template_index = 0;
        for (const auto& item : map_templates) {
            const auto& model = item.second;
            const double dot = std::inner_product(vec_observed.begin(), vec_observed.end(), model.vec_waveform.begin(), 0.);
            const double scale = std::max(0., dot) / model.squared_norm;
            const double reduction = scale * dot;
            const bool is_match = model.strip_mask == observed_strip_mask;
            has_matching_template |= is_match;
            for (int i_search = 0; i_search <= int(is_match); ++i_search) {
                if (reduction > vec_best_reduction[i_search]) {
                    vec_best_reduction[i_search] = reduction;
                    vec_best_template[i_search] = template_index;
                    vec_fitted_scale[i_search] = scale;
                    vec_position[i_search + 1] = model.position_mm;
                }
            }
            ++template_index;
        }
        vec_status[1] = vec_best_template[0] >= 0 ? 0 : 1;
        vec_status[2] = !has_matching_template ? 3 : (vec_best_template[1] >= 0 ? 0 : 1);
        for (int i_method = 0; i_method < kMethods; ++i_method) {
            vec_residual[i_method] = vec_position[i_method] - truth_mm;
            for (int i_population = 0; i_population <= int(is_unseen_source); ++i_population) {
                for (int i_group : {0, phase == 1 || phase == 2 ? 1 : 2}) {
                    auto& stats = arr_stats[i_population][i_group][i_method];
                    ++stats.count;
                    if (vec_status[i_method] == 0) {
                        ++stats.success;
                        stats.n_tail += std::abs(vec_residual[i_method]) > .5 * kPitchMm;
                        stats.sum += vec_residual[i_method];
                        stats.sum_squares += vec_residual[i_method] * vec_residual[i_method];
                    }
                }
            }
        }
        events.Fill();
        if (events.GetEntries() == max_validation_entries)
            break;
    }
    if (!events.GetEntries() || (max_validation_entries == 0 && events.GetEntries() != t_baseline->GetEntries()))
        throw std::runtime_error("验证事例条数不匹配");
    events.Write();

    int i_method = 0, i_population = 0, phase_group = 0;
    Long64_t count = 0, success = 0, n_tail = 0;
    double bias = 0., sd = 0., rmse = 0.;
    TTree t_summary("summary", "验证集合、相位和方法的误差统计，误差单位 μm");
    t_summary.Branch("method", &i_method);
    t_summary.Branch("population", &i_population);
    t_summary.Branch("phase_group", &phase_group);
    t_summary.Branch("count", &count);
    t_summary.Branch("success", &success);
    t_summary.Branch("beyond_half_pitch", &n_tail);
    t_summary.Branch("bias_um", &bias);
    t_summary.Branch("sd_um", &sd);
    t_summary.Branch("rmse_um", &rmse);
    for (i_population = 0; i_population < 2; ++i_population) {
        for (phase_group = 0; phase_group < 3; ++phase_group) {
            for (i_method = 0; i_method < kMethods; ++i_method) {
                const auto& stats = arr_stats[i_population][phase_group][i_method];
                count = stats.count;
                success = stats.success;
                n_tail = stats.n_tail;
                bias = success ? 1.e3 * stats.sum / success : nan;
                rmse = success ? 1.e3 * std::sqrt(stats.sum_squares / success) : nan;
                const double centered = success ? stats.sum_squares - stats.sum * stats.sum / success : 0.;
                sd = success > 1 ? 1.e3 * std::sqrt(std::max(0., centered) / (success - 1)) : nan;
                t_summary.Fill();
            }
        }
    }
    t_summary.Write();
    named_status.SetTitle("success");
    named_status.Write("", TObject::kOverwrite);
}
