#include "../../../../../../../pubilc/WaveformProcessing.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <limits>
#include <set>
#include <stdexcept>

namespace {

template <typename T>
void read_branch_singleelectron_x_position(TTree& tree, const char* branch, T* address) {
    tree.SetBranchStatus(branch, 1);
    if (tree.SetBranchAddress(branch, address) < 0)
        throw std::runtime_error(std::string("读取分支失败：") + branch);
}

}  // namespace

// 输入为 x050_070/tier0 的 physical_strip shaped replay，X 条号 0–2，5 ns 网格。
// 奇数事例评分，偶数事例的 source_entry 用来识别共享的雪崩库条目。
// maxValidationEntries=0 使用全部验证事例，正值只限制验证条数。
void garfield_singleelectron_x_position_AIinit(const char* input_file, const char* output_file,
                                               Long64_t max_validation_entries = 0) {
    constexpr int kStrips = 3, kMethods = 3;
    constexpr double kPitchMm = .4, kSampleDtNs = 25., kCancellationTolerance = 1.e-12;
    constexpr int kRawSamples = 140, kSamples = 27, kStep = 5;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    if (max_validation_entries < 0)
        throw std::runtime_error("验证条数上限必须非负");
    TFile file_in(input_file, "READ");
    auto* t_waveforms = file_in.Get<TTree>("tree");
    auto* t_endpoints = file_in.Get<TTree>("tree2");
    const auto* named_coords = file_in.Get<TNamed>("signalCoordinates");
    const auto* p_strip_count = file_in.Get<TParameter<int>>("nStrips");
    if (!t_waveforms || !t_endpoints || !named_coords || TString(named_coords->GetTitle()) != "physical_strip" ||
        !p_strip_count || p_strip_count->GetVal() != kStrips || t_waveforms->GetEntries() != t_endpoints->GetEntries())
        throw std::runtime_error("缺少匹配的三条物理条波形或漂移终点");

    int event = 0, endpoint_event = 0, ne = 0, phase = 0;
    Long64_t source_entry = 0;
    double truth_x = 0., arrival_ns = 0.;
    std::vector<double>* vec_times = nullptr;
    std::array<std::vector<double>*, kStrips> arr_signals{};
    t_waveforms->SetBranchStatus("*", 0);
    read_branch_singleelectron_x_position(*t_waveforms, "event", &event);
    read_branch_singleelectron_x_position(*t_waveforms, "ne", &ne);
    read_branch_singleelectron_x_position(*t_waveforms, "source_entry", &source_entry);
    std::set<Long64_t> set_training_sources;
    for (Long64_t i_entry = 0; i_entry < t_waveforms->GetEntries(); ++i_entry) {
        if (t_waveforms->GetEntry(i_entry) <= 0 || ne <= 0 || source_entry < 0)
            throw std::runtime_error("抽样事例编号、ne 或来源无效");
        if (event % 2 == 0)
            set_training_sources.insert(source_entry);
    }
    read_branch_singleelectron_x_position(*t_waveforms, "phase", &phase);
    read_branch_singleelectron_x_position(*t_waveforms, "t", &vec_times);
    for (int i_strip = 0; i_strip < kStrips; ++i_strip)
        read_branch_singleelectron_x_position(*t_waveforms, Form("sigx%d_conv", i_strip), &arr_signals[i_strip]);
    t_endpoints->SetBranchStatus("*", 0);
    read_branch_singleelectron_x_position(*t_endpoints, "event", &endpoint_event);
    read_branch_singleelectron_x_position(*t_endpoints, "xe1", &truth_x);
    read_branch_singleelectron_x_position(*t_endpoints, "te1", &arrival_ns);

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie())
        throw std::runtime_error("无法创建输出文件");
    auto* dir_data = file_out.mkdir("data");
    dir_data->cd();
    TNamed named_status("solve_status", "failed");
    named_status.Write();
    TNamed("input_file", input_file).Write();
    TNamed("definition", "物理 X 条 0–2；条中心=(ID+0.5)*pitch；已有整形波形降采样至25–675 ns，"
           "不额外加噪、整形、施加峰值或邻条筛选。仅用观测参与重建。"
           "method=0 最大正积分条中心（并列取小条号），1 有符号积分重心，2 负积分截零重心。"
           "status=0 成功，1 无可用积分，2 总积分近乎相消。truth=xe1，residual=reco-truth。"
           "MC phase 仅用于汇总；phase_group=0 全部，1 条中心侧(1/2)，2 条间侧(0/3)。"
           "population=0 全部奇数验证事例，1 排除偶数训练集出现过的 source_entry。"
           "波形积分单位为模拟幅度×ns，树中位置为 mm，summary 中误差为 μm。").Write();
    TParameter<double>("pitch_mm", kPitchMm).Write();
    TParameter<double>("sample_dt_ns", kSampleDtNs).Write();
    TParameter<double>("first_sample_ns", kSampleDtNs).Write();
    TParameter<double>("last_sample_ns", kSamples * kSampleDtNs).Write();
    TParameter<double>("signed_relative_cancellation_tolerance", kCancellationTolerance).Write();
    TParameter<Long64_t>("max_validation_entries", max_validation_entries).Write();

    struct PositionStatistics {
        Long64_t count = 0, success = 0;
        double sum_residual = 0., sum_squares = 0.;
    };
    PositionStatistics arr_stats[2][3][kMethods];
    bool is_unseen_source = false;
    double vec_integral[kStrips]{}, vec_position[kMethods]{}, vec_residual[kMethods]{};
    int vec_status[kMethods]{};
    TTree t_events("events", "单电子物理 X 条位置验证，方法顺序见 definition");
    t_events.Branch("event", &event);
    t_events.Branch("ne", &ne);
    t_events.Branch("source_entry", &source_entry);
    t_events.Branch("unseen_source", &is_unseen_source);
    t_events.Branch("phase", &phase);
    t_events.Branch("truth_x_mm", &truth_x);
    t_events.Branch("arrival_ns", &arrival_ns);
    t_events.Branch("strip_integrals", vec_integral, "strip_integrals[3]/D");
    t_events.Branch("position_mm", vec_position, "position_mm[3]/D");
    t_events.Branch("residual_mm", vec_residual, "residual_mm[3]/D");
    t_events.Branch("status", vec_status, "status[3]/I");

    for (Long64_t i_entry = 0; i_entry < t_waveforms->GetEntries(); ++i_entry) {
        if (t_waveforms->GetEntry(i_entry) <= 0)
            throw std::runtime_error("验证波形读取失败");
        if (event % 2 == 0)
            continue;
        if (t_endpoints->GetEntry(i_entry) <= 0 || event != endpoint_event || !std::isfinite(truth_x) ||
            !std::isfinite(arrival_ns) || phase < 0 || phase > 3 || !vec_times || vec_times->size() != kRawSamples)
            throw std::runtime_error("波形、终点或时间信息不匹配");
        double signed_sum = 0., signed_moment = 0., absolute_sum = 0., positive_sum = 0., positive_moment = 0.;
        for (int i_strip = 0; i_strip < kStrips; ++i_strip) {
            if (!arr_signals[i_strip] || arr_signals[i_strip]->size() != kRawSamples)
                throw std::runtime_error("物理条波形长度错误");
            double vec_sampled[kSamples]{};
            for (int i_t = 0; i_t < kSamples; ++i_t) {
                const int i_sample = (i_t + 1) * kStep;
                vec_sampled[i_t] = arr_signals[i_strip]->at(i_sample);
                if (vec_times->at(i_sample) != (i_t + 1) * kSampleDtNs || !std::isfinite(vec_sampled[i_t]))
                    throw std::runtime_error("采样时刻或幅度无效");
            }
            const double value = SimAnalysis::WaveformIntegral(vec_sampled, kSamples, kSampleDtNs);
            const double center_mm = (i_strip + .5) * kPitchMm;
            vec_integral[i_strip] = value;
            signed_sum += value;
            signed_moment += value * center_mm;
            absolute_sum += std::abs(value);
            positive_sum += std::max(0., value);
            positive_moment += std::max(0., value) * center_mm;
        }
        const auto* p_maximum = std::max_element(vec_integral, vec_integral + kStrips);
        vec_status[0] = *p_maximum > 0. ? 0 : 1;
        vec_status[1] = absolute_sum == 0. ? 1 : (std::abs(signed_sum) <= kCancellationTolerance * absolute_sum ? 2 : 0);
        vec_status[2] = positive_sum > 0. ? 0 : 1;
        vec_position[0] = vec_status[0] == 0 ? (p_maximum - vec_integral + .5) * kPitchMm : nan;
        vec_position[1] = vec_status[1] == 0 ? signed_moment / signed_sum : nan;
        vec_position[2] = vec_status[2] == 0 ? positive_moment / positive_sum : nan;
        is_unseen_source = set_training_sources.count(source_entry) == 0;
        const int phase_group = phase == 1 || phase == 2 ? 1 : 2;
        for (int i_method = 0; i_method < kMethods; ++i_method) {
            vec_residual[i_method] = vec_position[i_method] - truth_x;
            for (int i_population = 0; i_population <= int(is_unseen_source); ++i_population) {
                for (int i_group : {0, phase_group}) {
                    auto& stats = arr_stats[i_population][i_group][i_method];
                    ++stats.count;
                    if (vec_status[i_method] != 0)
                        continue;
                    ++stats.success;
                    stats.sum_residual += vec_residual[i_method];
                    stats.sum_squares += vec_residual[i_method] * vec_residual[i_method];
                }
            }
        }
        t_events.Fill();
        if (t_events.GetEntries() == max_validation_entries)
            break;
    }
    if (t_events.GetEntries() == 0)
        throw std::runtime_error("无有效验证输入");
    t_events.Write();
    int i_method = 0, i_population = 0, phase_group = 0;
    Long64_t count = 0, success = 0;
    double bias = 0., sd = 0., rmse = 0.;
    TTree t_summary("summary", "逐方法位置统计，误差单位 μm");
    t_summary.Branch("method", &i_method);
    t_summary.Branch("population", &i_population);
    t_summary.Branch("phase_group", &phase_group);
    t_summary.Branch("count", &count);
    t_summary.Branch("success", &success);
    t_summary.Branch("bias_um", &bias);
    t_summary.Branch("sd_um", &sd);
    t_summary.Branch("rmse_um", &rmse);
    for (i_population = 0; i_population < 2; ++i_population) {
        for (phase_group = 0; phase_group < 3; ++phase_group) {
            for (i_method = 0; i_method < kMethods; ++i_method) {
                const auto& stats = arr_stats[i_population][phase_group][i_method];
                count = stats.count;
                success = stats.success;
                bias = success ? 1.e3 * stats.sum_residual / success : nan;
                rmse = success ? 1.e3 * std::sqrt(stats.sum_squares / success) : nan;
                const double centered_squares = success ? stats.sum_squares - std::pow(stats.sum_residual, 2) / success : 0.;
                sd = success > 1 ? 1.e3 * std::sqrt(std::max(0., centered_squares) / (success - 1)) : nan;
                t_summary.Fill();
            }
        }
    }
    t_summary.Write();
    named_status.SetTitle("success");
    named_status.Write("", TObject::kOverwrite);
}
