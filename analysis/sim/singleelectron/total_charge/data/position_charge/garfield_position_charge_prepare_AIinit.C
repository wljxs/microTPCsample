#include "PositionChargeGlsUtils_AIinit.h"

#include <TSystem.h>

#include <iostream>
#include <random>
#include <set>

namespace {

template <typename T>
void read_branch_position_charge_prepare(TTree& tree, const char* branch, T* address) {
    tree.SetBranchStatus(branch, 1);
    if (tree.SetBranchAddress(branch, address) < 0)
        throw std::runtime_error(std::string("无法读取分支：") + branch);
}

}  // namespace

// 共用准备入口：读 physical_strip shaped replay（三条物理 X 与三条物理 Y 波形，0–675 ns 共 28 点），
// X 保持原极性，Y 按仓库统一口径取反。正 ne 偶数训练、奇数验证。
// 可选传入 waveform_scale（如 4200.0）与每条每采样点独立高斯白噪声 adc_sigma（如 5.0 ADC），默认不加噪。
// 用训练集标定 Y 全局总波形同方差 GLS 权重 M_Y，对三条物理 Y 波形求单条等效电荷 q_ys = M_Y * y_s，
// 按负值截零算 Y 重心位置 gls_y_pos_mm，写出供各独立方法复用的 prepared.root。
void garfield_position_charge_prepare_AIinit(const char* raw_file,
                                             const char* output_file,
                                             double waveform_scale = 1.0,
                                             double adc_sigma = 0.0,
                                             unsigned long long seed_x = 20261019ULL,
                                             unsigned long long seed_y = 20261020ULL) {
    using namespace PositionChargeGls;
    constexpr int kRawSamples = 140;
    constexpr int kSampleStep = 5;
    constexpr double kSampleDtNs = 25.;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    if (!(waveform_scale > 0.) || adc_sigma < 0.)
        throw std::runtime_error("waveform_scale 必须为正且 adc_sigma 必须非负");
    std::mt19937_64 rng_x(seed_x);
    std::mt19937_64 rng_y(seed_y);
    std::normal_distribution<double> normal_dist(0., 1.);

    // ===== 1. 读取物理 X/Y 条波形与漂移终点 =====
    TFile file_in(raw_file, "READ");
    if (file_in.IsZombie())
        throw std::runtime_error(std::string("无法打开输入文件：") + raw_file);
    auto* t_waves = file_in.Get<TTree>("tree");
    auto* t_endpoints = file_in.Get<TTree>("tree2");
    const auto* named_coordinates = file_in.Get<TNamed>("signalCoordinates");
    const auto* p_strip_count = file_in.Get<TParameter<int>>("nStrips");
    if (!t_waves || !t_endpoints || !named_coordinates ||
        TString(named_coordinates->GetTitle()) != "physical_strip" ||
        !p_strip_count || p_strip_count->GetVal() != kStrips ||
        t_waves->GetEntries() != t_endpoints->GetEntries())
        throw std::runtime_error("输入文件缺少匹配的三条物理 X/Y 波形或漂移终点");

    int event = 0;
    int endpoint_event = 0;
    int ne = 0;
    int phase = 0;
    Long64_t source_entry = -1;
    double truth_y = 0.;
    std::vector<double>* vec_times = nullptr;
    std::array<std::vector<double>*, kStrips> arr_raw_x{};
    std::array<std::vector<double>*, kStrips> arr_raw_y{};
    t_waves->SetBranchStatus("*", 0);
    read_branch_position_charge_prepare(*t_waves, "event", &event);
    read_branch_position_charge_prepare(*t_waves, "ne", &ne);
    read_branch_position_charge_prepare(*t_waves, "source_entry", &source_entry);
    read_branch_position_charge_prepare(*t_waves, "phase", &phase);
    read_branch_position_charge_prepare(*t_waves, "t", &vec_times);
    for (int i_strip = 0; i_strip < kStrips; ++i_strip) {
        read_branch_position_charge_prepare(*t_waves, Form("sigx%d_conv", i_strip), &arr_raw_x[i_strip]);
        read_branch_position_charge_prepare(*t_waves, Form("sigy%d_conv", i_strip), &arr_raw_y[i_strip]);
    }
    t_endpoints->SetBranchStatus("*", 0);
    read_branch_position_charge_prepare(*t_endpoints, "event", &endpoint_event);
    read_branch_position_charge_prepare(*t_endpoints, "ye1", &truth_y);

    std::vector<PreparedEvent> vec_all_events;
    std::set<Long64_t> set_training_sources;
    vec_all_events.reserve(t_waves->GetEntries());
    for (Long64_t i_entry = 0; i_entry < t_waves->GetEntries(); ++i_entry) {
        if (t_waves->GetEntry(i_entry) <= 0 || t_endpoints->GetEntry(i_entry) <= 0)
            throw std::runtime_error("读取输入树失败");
        if (event != endpoint_event || ne <= 0 || source_entry < 0 || !std::isfinite(truth_y) ||
            !vec_times || static_cast<int>(vec_times->size()) != kRawSamples)
            throw std::runtime_error("输入事例编号、真值或时间网格无效");

        PreparedEvent event_item;
        event_item.is_train = (event % 2 == 0);
        event_item.event = event;
        event_item.ne = ne;
        event_item.phase = phase;
        event_item.source_entry = source_entry;
        event_item.truth_y = truth_y;
        event_item.total_waveform.Zero();
        event_item.y_total_waveform.Zero();
        for (int i_strip = 0; i_strip < kStrips; ++i_strip) {
            if (!arr_raw_x[i_strip] || !arr_raw_y[i_strip] ||
                static_cast<int>(arr_raw_x[i_strip]->size()) != kRawSamples ||
                static_cast<int>(arr_raw_y[i_strip]->size()) != kRawSamples)
                throw std::runtime_error("物理条波形长度无效");
            for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
                const int i_raw = kSampleStep * i_sample;
                double vx = waveform_scale * arr_raw_x[i_strip]->at(i_raw);
                double vy = -waveform_scale * arr_raw_y[i_strip]->at(i_raw); // Y 方向按统一口径取反。
                if (vec_times->at(i_raw) != i_sample * kSampleDtNs || !std::isfinite(vx) || !std::isfinite(vy))
                    throw std::runtime_error("采样时间或波形幅度无效");
                if (adc_sigma > 0.) {
                    vx += adc_sigma * normal_dist(rng_x);
                    vy += adc_sigma * normal_dist(rng_y);
                }
                event_item.total_waveform[i_sample] += vx;
                event_item.concat_waveform[i_strip * kSamples + i_sample] = vx;
                event_item.y_total_waveform[i_sample] += vy;
                event_item.y_concat_waveform[i_strip * kSamples + i_sample] = vy;
            }
        }
        if (event_item.is_train)
            set_training_sources.insert(source_entry);
        vec_all_events.push_back(std::move(event_item));
    }

    // ===== 2. 用训练集标定 Y 全局总波形权重 M_Y，计算逐条 Y GLS 负值截零重心 =====
    std::vector<const PreparedEvent*> vec_train_ptrs;
    for (const auto& event_item : vec_all_events) {
        if (event_item.is_train)
            vec_train_ptrs.push_back(&event_item);
    }
    const GlsModel model_global_y_gls = fit_single_charge_gls(vec_train_ptrs, false, true);

    std::vector<std::array<double, kStrips>> vec_all_y_strip_charges(vec_all_events.size());
    double sum_x = 0.;
    double sum_y = 0.;
    double sum_xx = 0.;
    double sum_xy = 0.;
    Long64_t n_valid_train_pos = 0;
    Long64_t n_train_eq06 = 0;
    Long64_t n_train_lt06 = 0;
    Long64_t n_train_gt06 = 0;
    for (size_t i_event = 0; i_event < vec_all_events.size(); ++i_event) {
        auto& event_item = vec_all_events[i_event];
        event_item.unseen_source =
            !event_item.is_train && (set_training_sources.find(event_item.source_entry) == set_training_sources.end());
        double sum_pos = 0.;
        double moment = 0.;
        for (int i_strip = 0; i_strip < kStrips; ++i_strip) {
            TVectorD vec_strip_wave(kSamples);
            for (int i_sample = 0; i_sample < kSamples; ++i_sample)
                vec_strip_wave[i_sample] = event_item.y_concat_waveform[i_strip * kSamples + i_sample];
            const double q_strip = (model_global_y_gls.mat_M * vec_strip_wave)[0];
            if (!std::isfinite(q_strip))
                throw std::runtime_error("逐条 Y GLS 电荷非有限");
            vec_all_y_strip_charges[i_event][i_strip] = q_strip;
            if (q_strip > 0.) {
                sum_pos += q_strip;
                moment += q_strip * (i_strip + 0.5) * kPitchMm;
            }
        }
        if (sum_pos > 0.) {
            event_item.y_pos_status = 0;
            event_item.gls_y_pos_mm = moment / sum_pos;
            if (event_item.is_train) {
                sum_x += event_item.gls_y_pos_mm;
                sum_y += event_item.truth_y;
                sum_xx += event_item.gls_y_pos_mm * event_item.gls_y_pos_mm;
                sum_xy += event_item.gls_y_pos_mm * event_item.truth_y;
                ++n_valid_train_pos;
                if (std::fabs(event_item.gls_y_pos_mm - 0.6) < 1.e-9)
                    ++n_train_eq06;
                else if (event_item.gls_y_pos_mm < 0.6)
                    ++n_train_lt06;
                else
                    ++n_train_gt06;
            }
        } else {
            event_item.y_pos_status = 1;
            event_item.gls_y_pos_mm = nan;
        }
    }
    const double denom = n_valid_train_pos * sum_xx - sum_x * sum_x;
    if (!(denom > 0.))
        throw std::runtime_error("Y 线性重心标定分母无效");
    const double lin_slope = (n_valid_train_pos * sum_xy - sum_x * sum_y) / denom;
    const double lin_intercept = (sum_y - lin_slope * sum_x) / n_valid_train_pos;

    // ===== 3. 写出 prepared.root 与验证 Y 位置统计 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie())
        throw std::runtime_error(std::string("无法创建输出文件：") + output_file);
    auto* dir_data = file_out.mkdir("data");
    dir_data->cd();
    TNamed named_status("solve_status", "failed");
    named_status.Write();
    TNamed("input_file", raw_file).Write();
    TParameter<double>("waveform_scale", waveform_scale).Write();
    TParameter<double>("adc_sigma", adc_sigma).Write();
    TParameter<Long64_t>("noise_seed_x", static_cast<Long64_t>(seed_x)).Write();
    TParameter<Long64_t>("noise_seed_y", static_cast<Long64_t>(seed_y)).Write();
    TParameter<double>("y_linear_centroid_intercept_mm", lin_intercept).Write();
    TParameter<double>("y_linear_centroid_slope", lin_slope).Write();

    bool out_is_train = false;
    int out_event = 0;
    int out_ne = 0;
    int out_phase = 0;
    Long64_t out_source_entry = -1;
    bool out_unseen_source = false;
    double out_truth_y = 0.;
    int out_y_pos_status = 0;
    double out_y_strip_charge[kStrips]{};
    double out_gls_y_pos_mm = 0.;
    double out_gls_y_lin_pos_mm = 0.;
    double out_x_total_wave[kSamples]{};
    double out_x_strip_wave[kStripDims]{};
    double out_y_total_wave[kSamples]{};
    double out_y_strip_wave[kStripDims]{};

    TTree t_events("events", "共用训练/验证物理 X/Y 条波形及逐条 Y GLS 截零重心位置");
    t_events.Branch("is_train", &out_is_train);
    t_events.Branch("event", &out_event);
    t_events.Branch("ne", &out_ne);
    t_events.Branch("phase", &out_phase);
    t_events.Branch("source_entry", &out_source_entry);
    t_events.Branch("unseen_source", &out_unseen_source);
    t_events.Branch("truth_y_mm", &out_truth_y);
    t_events.Branch("y_pos_status", &out_y_pos_status);
    t_events.Branch("y_strip_gls_charge", out_y_strip_charge, "y_strip_gls_charge[3]/D");
    t_events.Branch("gls_y_pos_mm", &out_gls_y_pos_mm);
    t_events.Branch("gls_y_lin_pos_mm", &out_gls_y_lin_pos_mm);
    t_events.Branch("x_total_waveform", out_x_total_wave, "x_total_waveform[28]/D");
    t_events.Branch("x_strip_waveform", out_x_strip_wave, "x_strip_waveform[84]/D");
    t_events.Branch("y_total_waveform", out_y_total_wave, "y_total_waveform[28]/D");
    t_events.Branch("y_strip_waveform", out_y_strip_wave, "y_strip_waveform[84]/D");

    std::vector<double> arr_pos_res[2][2][3];
    Long64_t val_count = 0;
    Long64_t n_pos_fallback = 0;
    for (size_t i_event = 0; i_event < vec_all_events.size(); ++i_event) {
        const auto& event_item = vec_all_events[i_event];
        out_is_train = event_item.is_train;
        out_event = event_item.event;
        out_ne = event_item.ne;
        out_phase = event_item.phase;
        out_source_entry = event_item.source_entry;
        out_unseen_source = event_item.unseen_source;
        out_truth_y = event_item.truth_y;
        out_y_pos_status = event_item.y_pos_status;
        for (int i_strip = 0; i_strip < kStrips; ++i_strip)
            out_y_strip_charge[i_strip] = vec_all_y_strip_charges[i_event][i_strip];
        out_gls_y_pos_mm = event_item.gls_y_pos_mm;
        out_gls_y_lin_pos_mm =
            (event_item.y_pos_status == 0) ? (lin_intercept + lin_slope * event_item.gls_y_pos_mm) : nan;
        for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
            out_x_total_wave[i_sample] = event_item.total_waveform[i_sample];
            out_y_total_wave[i_sample] = event_item.y_total_waveform[i_sample];
        }
        for (int i_dim = 0; i_dim < kStripDims; ++i_dim) {
            out_x_strip_wave[i_dim] = event_item.concat_waveform[i_dim];
            out_y_strip_wave[i_dim] = event_item.y_concat_waveform[i_dim];
        }
        t_events.Fill();

        if (!event_item.is_train) {
            ++val_count;
            if (event_item.y_pos_status != 0) {
                ++n_pos_fallback;
                continue;
            }
            const int i_phase_group = (event_item.phase == 1 || event_item.phase == 2) ? 1 : 2;
            const int max_pop = event_item.unseen_source ? 1 : 0;
            const double res_gls = (out_gls_y_pos_mm - event_item.truth_y) * 1000.;
            const double res_lin = (out_gls_y_lin_pos_mm - event_item.truth_y) * 1000.;
            for (int i_pop = 0; i_pop <= max_pop; ++i_pop) {
                for (int i_group : {0, i_phase_group}) {
                    arr_pos_res[0][i_pop][i_group].push_back(res_gls);
                    arr_pos_res[1][i_pop][i_group].push_back(res_lin);
                }
            }
        }
    }

    int out_method = 0;
    int out_pop = 0;
    int out_phase_group = 0;
    Long64_t out_valid_count = 0;
    double out_bias_um = 0.;
    double out_sd_um = 0.;
    double out_rmse_um = 0.;
    TTree t_position_summary("position_summary",
                             "验证 Y 位置统计（method: 0=GLS截零重心, 1=GLS线性标定重心），单位 um");
    t_position_summary.Branch("method", &out_method);
    t_position_summary.Branch("population", &out_pop);
    t_position_summary.Branch("phase_group", &out_phase_group);
    t_position_summary.Branch("valid_count", &out_valid_count);
    t_position_summary.Branch("bias_um", &out_bias_um);
    t_position_summary.Branch("sd_um", &out_sd_um);
    t_position_summary.Branch("rmse_um", &out_rmse_um);
    for (int i_method = 0; i_method < 2; ++i_method) {
        for (int i_pop = 0; i_pop < 2; ++i_pop) {
            for (int i_group = 0; i_group < 3; ++i_group) {
                out_method = i_method;
                out_pop = i_pop;
                out_phase_group = i_group;
                out_valid_count = static_cast<Long64_t>(arr_pos_res[i_method][i_pop][i_group].size());
                compute_stats(arr_pos_res[i_method][i_pop][i_group], out_bias_um, out_sd_um, out_rmse_um);
                t_position_summary.Fill();
            }
        }
    }

    dir_data->cd();
    TParameter<Long64_t>("training_count", static_cast<Long64_t>(vec_train_ptrs.size())).Write();
    TParameter<Long64_t>("validation_count", val_count).Write();
    TParameter<Long64_t>("validation_y_pos_fallback_count", n_pos_fallback).Write();
    t_events.Write();
    t_position_summary.Write();
    named_status.SetTitle("success");
    named_status.Write("", TObject::kOverwrite);
    file_out.Close();

    double bias0 = 0., sd0 = 0., rmse0 = 0., bias1 = 0., sd1 = 0., rmse1 = 0.;
    compute_stats(arr_pos_res[0][1][0], bias0, sd0, rmse0);
    compute_stats(arr_pos_res[1][1][0], bias1, sd1, rmse1);
    std::cout << "Prepared: train=" << vec_train_ptrs.size() << " val=" << val_count
              << " posFallback=" << n_pos_fallback
              << " trainY(lt06/eq06/gt06)=" << n_train_lt06 << "/" << n_train_eq06 << "/" << n_train_gt06 << "\n";
    std::cout << "  [Y Pos unseen] ZeroClamp RMSE=" << rmse0 << " um | LinearCal RMSE=" << rmse1 << " um\n";
}
