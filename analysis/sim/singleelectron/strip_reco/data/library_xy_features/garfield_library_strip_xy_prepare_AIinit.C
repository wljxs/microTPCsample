#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr int kChannels = 8;
constexpr int kModes = 3;
constexpr int kSamples = 28; // 0..675 ns, 25 ns step
constexpr double kSampleDt = 25.0;
constexpr int kRawStride = 5;
constexpr double kTiny = 1e-12;

// 8 路条通道顺序（按原始三模式分组）：
// 0: X_center  Left   (sigxtestminus2_shaped)
// 1: X_center  Center (sigzero_shaped)
// 2: X_center  Right  (sigxtest2_shaped)
// 3: X_between Left   (sigxtestminus1_shaped)
// 4: X_between Right  (sigxtest1_shaped)
// 5: Y_center  Left   (sigytestminus1_shaped, 取反)
// 6: Y_center  Center (sigy_shaped, 取反)
// 7: Y_center  Right  (sigytest1_shaped, 取反)
constexpr int kChannelMode[kChannels] = {0, 0, 0, 1, 1, 2, 2, 2};
constexpr int kModeCenterChannel[kModes] = {1, 3, 6}; // X_between 以左条(3)为参考

struct StripMetrics {
    double integral = 0.;     // 25..675 ns 有符号矩形积分
    double pos_integral = 0.;  // 仅正采样点积分
    double neg_integral = 0.;  // 仅负采样点积分绝对值
    double peak = 0.;         // 主极性最大值（可为负或接近 0）
    double min_val = 0.;       // 最小值（检测双极性负下冲）
    double abs_peak = 0.;      // 最大绝对幅值
    double bipolar_ratio = 0.; // |min(0, minVal)| / max(peak, tiny)
    double neg_frac = 0.;      // negIntegral / (posIntegral + negIntegral)
    double p_over_i = 0.;       // peak / integral（仅 |integral| 足够大时有意义）
    double t_peak = 0.;        // 抛物线插值峰时刻 (ns)
    double t_abs_peak = 0.;     // 最大绝对值时刻 (ns)
    double t_mean = 0.;        // 正部时间重心 (ns)
    double t_rms = 0.;         // 正部时间脉宽 (ns)
    double early_frac = 0.;    // 25..150 ns (k=1..6) 积分占比
    double tail_frac = 0.;     // 300..675 ns (k=12..27) 积分占比
};

StripMetrics compute_strip_metrics(const double arr_wave[kSamples]) {
    StripMetrics metrics{};
    double sum_all = 0., sum_pos = 0., sum_neg = 0.;
    double sum_early = 0., sum_tail = 0.;
    double sum_pos_t = 0., sum_pos_t2 = 0.;
    int i_peak = 1, i_abs_peak = 1;
    double max_val = arr_wave[1], min_val = arr_wave[1], max_abs = std::abs(arr_wave[1]);
    for (int i_t = 1; i_t < kSamples; ++i_t) {
        const double value = arr_wave[i_t];
        const double time = i_t * kSampleDt;
        sum_all += value;
        if (i_t <= 6)
            sum_early += value;
        if (i_t >= 12)
            sum_tail += value;
        if (value > 0.) {
            sum_pos += value;
            sum_pos_t += value * time;
            sum_pos_t2 += value * time * time;
        } else {
            sum_neg += -value;
        }
        if (value > max_val) {
            max_val = value;
            i_peak = i_t;
        }
        if (value < min_val)
            min_val = value;
        if (std::abs(value) > max_abs) {
            max_abs = std::abs(value);
            i_abs_peak = i_t;
        }
    }
    metrics.integral = sum_all * kSampleDt;
    metrics.pos_integral = sum_pos * kSampleDt;
    metrics.neg_integral = sum_neg * kSampleDt;
    metrics.peak = max_val;
    metrics.min_val = min_val;
    metrics.abs_peak = max_abs;
    if (max_val > kTiny)
        metrics.bipolar_ratio = (min_val < 0. ? -min_val : 0.) / max_val;
    if (sum_pos + sum_neg > kTiny)
        metrics.neg_frac = sum_neg / (sum_pos + sum_neg);
    if (std::abs(metrics.integral) > kTiny) {
        metrics.p_over_i = metrics.peak / metrics.integral;
        metrics.early_frac = (sum_early * kSampleDt) / metrics.integral;
        metrics.tail_frac = (sum_tail * kSampleDt) / metrics.integral;
    }

    auto interp_peak = [&](int idx) -> double {
        double tp = idx * kSampleDt;
        if (idx > 1 && idx < kSamples - 1) {
            const double ym = arr_wave[idx - 1], y0 = arr_wave[idx], yp = arr_wave[idx + 1];
            const double denom = ym - 2. * y0 + yp;
            if (std::abs(denom) > kTiny) {
                const double delta = std::clamp(0.5 * (ym - yp) / denom, -0.5, 0.5);
                tp = (idx + delta) * kSampleDt;
            }
        }
        return tp;
    };
    metrics.t_peak = interp_peak(i_peak);
    metrics.t_abs_peak = interp_peak(i_abs_peak);
    if (sum_pos > kTiny) {
        metrics.t_mean = sum_pos_t / sum_pos;
        const double var_t = std::max(0., sum_pos_t2 / sum_pos - metrics.t_mean * metrics.t_mean);
        metrics.t_rms = std::sqrt(var_t);
    }
    return metrics;
}

} // namespace

// 从 DLC560 10x10 雪崩库提取全部 8 路单条（原始三模式：X_center 3条、X_between 2条、Y_center 3条）的
// 逐事例 28 点单条波形与逐条幅值、双极性、条间比值及形状特征。
void garfield_library_strip_xy_prepare_AIinit(
    const char* library_file = "data/sim/samplelibrary_avalanche.root",
    const char* output_file = "result/sim/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/xy_features/prepared_strip_features.root",
    Long64_t max_entries_per_region = 0) {
    TFile file_in(library_file, "READ");
    if (file_in.IsZombie())
        throw std::runtime_error(std::string("无法打开雪崩库：") + library_file);
    auto* t_meta = file_in.Get<TTree>("meta");
    if (!t_meta)
        throw std::runtime_error("雪崩库缺少 meta 树");

    double xmin_cm = 0., xmax_cm = 0., ymin_cm = 0., ymax_cm = 0.;
    int n_bins = 0;
    t_meta->SetBranchAddress("xmin", &xmin_cm);
    t_meta->SetBranchAddress("xmax", &xmax_cm);
    t_meta->SetBranchAddress("ymin", &ymin_cm);
    t_meta->SetBranchAddress("ymax", &ymax_cm);
    t_meta->SetBranchAddress("nbins", &n_bins);
    if (t_meta->GetEntry(0) <= 0 || n_bins <= 0)
        throw std::runtime_error("无法读取雪崩库 meta 参数");
    t_meta->ResetBranchAddresses();

    const double xmin_mm = xmin_cm * 10.0;
    const double xmax_mm = xmax_cm * 10.0;
    const double ymin_mm = ymin_cm * 10.0;
    const double ymax_mm = ymax_cm * 10.0;

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie())
        throw std::runtime_error(std::string("无法创建输出文件（可能已存在）：") + output_file);
    auto* dir_data = file_out.mkdir("data");
    dir_data->cd();
    TNamed named_status("solve_status", "failed");
    named_status.Write();
    TNamed("library_file", library_file).Write();
    TParameter<double>("xmin_mm", xmin_mm).Write();
    TParameter<double>("xmax_mm", xmax_mm).Write();
    TParameter<double>("ymin_mm", ymin_mm).Write();
    TParameter<double>("ymax_mm", ymax_mm).Write();
    TParameter<int>("library_nbins", n_bins).Write();

    Long64_t out_source_entry = -1;
    int out_is_train = 0, out_region_x = 0, out_region_y = 0, out_ne = 0;
    double out_x_mm = 0., out_y_mm = 0., out_z_mm = 0.;

    double out_strip_integral[kChannels]{};
    double out_strip_pos_integral[kChannels]{};
    double out_strip_neg_integral[kChannels]{};
    double out_strip_unit_integral[kChannels]{};
    double out_strip_peak[kChannels]{};
    double out_strip_min[kChannels]{};
    double out_strip_unit_peak[kChannels]{};
    double out_strip_unit_min[kChannels]{};
    double out_bipolar_ratio[kChannels]{};
    double out_neg_frac[kChannels]{};
    double out_p_over_i[kChannels]{};
    double out_t_peak[kChannels]{};
    double out_t_mean[kChannels]{};
    double out_t_rms[kChannels]{};
    double out_early_frac[kChannels]{};
    double out_tail_frac[kChannels]{};
    double out_frac_mode_i[kChannels]{};  // I_c / I_mode_total
    double out_frac_mode_p[kChannels]{};  // P_c / sum_mode(P^+)
    double out_ratio_to_center_i[kChannels]{}; // I_c / I_center
    double out_ratio_to_center_p[kChannels]{}; // P_c / P_center
    double out_strip_wave[kChannels][kSamples]{};

    TTree t_out("strip_features", "DLC560 雪崩库 8 路单条逐事例波形、幅值、比值、双极性与形状特征");
    t_out.Branch("source_entry", &out_source_entry);
    t_out.Branch("is_train", &out_is_train);
    t_out.Branch("region_x", &out_region_x);
    t_out.Branch("region_y", &out_region_y);
    t_out.Branch("ne", &out_ne);
    t_out.Branch("x0_mm", &out_x_mm);
    t_out.Branch("y0_mm", &out_y_mm);
    t_out.Branch("z0_mm", &out_z_mm);

    t_out.Branch("strip_i", out_strip_integral, "strip_i[8]/D");
    t_out.Branch("strip_pos_i", out_strip_pos_integral, "strip_pos_i[8]/D");
    t_out.Branch("strip_neg_i", out_strip_neg_integral, "strip_neg_i[8]/D");
    t_out.Branch("strip_unit_i", out_strip_unit_integral, "strip_unit_i[8]/D");
    t_out.Branch("strip_peak", out_strip_peak, "strip_peak[8]/D");
    t_out.Branch("strip_min", out_strip_min, "strip_min[8]/D");
    t_out.Branch("strip_unit_p", out_strip_unit_peak, "strip_unit_p[8]/D");
    t_out.Branch("strip_unit_min", out_strip_unit_min, "strip_unit_min[8]/D");
    t_out.Branch("bipolar_ratio", out_bipolar_ratio, "bipolar_ratio[8]/D");
    t_out.Branch("neg_frac", out_neg_frac, "neg_frac[8]/D");
    t_out.Branch("p_over_i", out_p_over_i, "p_over_i[8]/D");
    t_out.Branch("t_peak_ns", out_t_peak, "t_peak_ns[8]/D");
    t_out.Branch("t_mean_ns", out_t_mean, "t_mean_ns[8]/D");
    t_out.Branch("t_rms_ns", out_t_rms, "t_rms_ns[8]/D");
    t_out.Branch("early_frac", out_early_frac, "early_frac[8]/D");
    t_out.Branch("tail_frac", out_tail_frac, "tail_frac[8]/D");
    t_out.Branch("frac_mode_i", out_frac_mode_i, "frac_mode_i[8]/D");
    t_out.Branch("frac_mode_p", out_frac_mode_p, "frac_mode_p[8]/D");
    t_out.Branch("ratio_to_center_i", out_ratio_to_center_i, "ratio_to_center_i[8]/D");
    t_out.Branch("ratio_to_center_p", out_ratio_to_center_p, "ratio_to_center_p[8]/D");
    t_out.Branch("strip_wave", out_strip_wave, "strip_wave[8][28]/D");

    const char* k_branch_names[kChannels] = {
        "sigxtestminus2_shaped", "sigzero_shaped", "sigxtest2_shaped",
        "sigxtestminus1_shaped", "sigxtest1_shaped",
        "sigytestminus1_shaped", "sigy_shaped", "sigytest1_shaped"
    };
    const double k_polarity[kChannels] = {1., 1., 1., 1., 1., -1., -1., -1.};

    Long64_t total_read = 0, total_kept = 0, total_train = 0, total_val = 0;

    for (int i_region_x = 0; i_region_x < n_bins; ++i_region_x) {
        for (int i_region_y = 0; i_region_y < n_bins; ++i_region_y) {
            TTree* t_region = file_in.Get<TTree>(Form("region_%d_%d", i_region_x, i_region_y));
            if (!t_region)
                throw std::runtime_error(Form("缺少库格树 region_%d_%d", i_region_x, i_region_y));

            double x0 = 0., y0 = 0., z0 = 0.;
            int ne = 0;
            Long64_t source_entry = -1;
            std::array<std::vector<double>, kChannels> arr_raw_buffers;
            std::array<std::vector<double>*, kChannels> arr_raw_ptrs;
            for (int i_chan = 0; i_chan < kChannels; ++i_chan)
                arr_raw_ptrs[i_chan] = &arr_raw_buffers[i_chan];

            t_region->SetBranchStatus("*", 0);
            for (const char* branch_name : {"x0", "y0", "z0", "ne", "source_entry"})
                t_region->SetBranchStatus(branch_name, 1);
            t_region->SetBranchAddress("x0", &x0);
            t_region->SetBranchAddress("y0", &y0);
            t_region->SetBranchAddress("z0", &z0);
            t_region->SetBranchAddress("ne", &ne);
            t_region->SetBranchAddress("source_entry", &source_entry);
            for (int i_chan = 0; i_chan < kChannels; ++i_chan) {
                t_region->SetBranchStatus(k_branch_names[i_chan], 1);
                t_region->SetBranchAddress(k_branch_names[i_chan], &arr_raw_ptrs[i_chan]);
            }

            const Long64_t n_entries = (max_entries_per_region > 0)
                ? std::min(max_entries_per_region, t_region->GetEntries())
                : t_region->GetEntries();
            for (Long64_t i_entry = 0; i_entry < n_entries; ++i_entry) {
                if (t_region->GetEntry(i_entry) <= 0)
                    throw std::runtime_error("读取雪崩库条目失败");
                ++total_read;
                if (ne <= 0)
                    continue;

                out_source_entry = source_entry;
                out_is_train = (source_entry % 2 == 0) ? 1 : 0;
                out_region_x = i_region_x;
                out_region_y = i_region_y;
                out_ne = ne;
                out_x_mm = x0 * 10.0;
                out_y_mm = y0 * 10.0;
                out_z_mm = z0 * 10.0;

                double arr_mode_sum_i[kModes]{};
                double arr_mode_sum_pos_p[kModes]{};
                for (int i_chan = 0; i_chan < kChannels; ++i_chan) {
                    const auto& vec_source = arr_raw_buffers[i_chan];
                    for (int i_t = 0; i_t < kSamples; ++i_t)
                        out_strip_wave[i_chan][i_t] = k_polarity[i_chan] * vec_source[i_t * kRawStride];
                    const StripMetrics metrics = compute_strip_metrics(out_strip_wave[i_chan]);
                    out_strip_integral[i_chan] = metrics.integral;
                    out_strip_pos_integral[i_chan] = metrics.pos_integral;
                    out_strip_neg_integral[i_chan] = metrics.neg_integral;
                    out_strip_unit_integral[i_chan] = metrics.integral / ne;
                    out_strip_peak[i_chan] = metrics.peak;
                    out_strip_min[i_chan] = metrics.min_val;
                    out_strip_unit_peak[i_chan] = metrics.peak / ne;
                    out_strip_unit_min[i_chan] = metrics.min_val / ne;
                    out_bipolar_ratio[i_chan] = metrics.bipolar_ratio;
                    out_neg_frac[i_chan] = metrics.neg_frac;
                    out_p_over_i[i_chan] = metrics.p_over_i;
                    out_t_peak[i_chan] = metrics.t_peak;
                    out_t_mean[i_chan] = metrics.t_mean;
                    out_t_rms[i_chan] = metrics.t_rms;
                    out_early_frac[i_chan] = metrics.early_frac;
                    out_tail_frac[i_chan] = metrics.tail_frac;

                    const int i_mode = kChannelMode[i_chan];
                    arr_mode_sum_i[i_mode] += metrics.integral;
                    arr_mode_sum_pos_p[i_mode] += std::max(0., metrics.peak);
                }

                for (int i_chan = 0; i_chan < kChannels; ++i_chan) {
                    const int i_mode = kChannelMode[i_chan];
                    const int i_center = kModeCenterChannel[i_mode];
                    out_frac_mode_i[i_chan] = (std::abs(arr_mode_sum_i[i_mode]) > kTiny) ? (out_strip_integral[i_chan] / arr_mode_sum_i[i_mode]) : 0.;
                    out_frac_mode_p[i_chan] = (arr_mode_sum_pos_p[i_mode] > kTiny) ? (std::max(0., out_strip_peak[i_chan]) / arr_mode_sum_pos_p[i_mode]) : 0.;
                    out_ratio_to_center_i[i_chan] = (std::abs(out_strip_integral[i_center]) > kTiny) ? (out_strip_integral[i_chan] / out_strip_integral[i_center]) : 0.;
                    out_ratio_to_center_p[i_chan] = (std::abs(out_strip_peak[i_center]) > kTiny) ? (out_strip_peak[i_chan] / out_strip_peak[i_center]) : 0.;
                }

                t_out.Fill();
                ++total_kept;
                if (out_is_train)
                    ++total_train;
                else
                    ++total_val;
            }
            t_region->ResetBranchAddresses();
        }
    }

    dir_data->cd();
    t_out.Write();
    TParameter<Long64_t>("total_read", total_read).Write();
    TParameter<Long64_t>("total_kept", total_kept).Write();
    TParameter<Long64_t>("total_train", total_train).Write();
    TParameter<Long64_t>("total_val", total_val).Write();
    named_status.SetTitle("success");
    named_status.Write("", TObject::kOverwrite);
    file_out.Close();

    std::cout << "[library_strip_xy_prepare] read=" << total_read << " kept=" << total_kept
              << " train=" << total_train << " val=" << total_val << "\n";
}
