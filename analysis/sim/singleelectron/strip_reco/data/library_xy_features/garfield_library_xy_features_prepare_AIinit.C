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

constexpr int kModes = 3;
constexpr int kMaxStrips = 3;
constexpr int kSamples = 28; // 0..675 ns, 25 ns step (raw 5 ns index 5*k)
constexpr double kSampleDt = 25.0; // ns
constexpr int kRawStride = 5;
constexpr double kTiny = 1e-12;

struct ModeFeatures {
    double total_integral = 0.;
    double total_peak = 0.;
    double peak_to_integral = 0.;
    double t_peak = 0.;
    double t_mean = 0.;
    double t_rms = 0.;
    double early_frac = 0.; // 25..150 ns (k=1..6) / totalIntegral
    double tail_frac = 0.;  // 300..675 ns (k=12..27) / totalIntegral
    double strip_integral[kMaxStrips]{};
    double strip_peak[kMaxStrips]{};
    double asym_i = 0.;     // (I_R^+ - I_L^+) / sum(I^+)
    double asym_p = 0.;     // (P_R^+ - P_L^+) / sum(P^+)
    double sharing_i = 0.;  // 1 - max(I^+) / sum(I^+)
    double sharing_p = 0.;  // 1 - max(P^+) / sum(P^+)
    double eta_i = 0.;      // 2-strip: I_R^+/(I_L^+ + I_R^+); 3-strip: (I_R^+ - I_L^+)/sum(I^+)
    double eta_p = 0.;
    double left_to_center_i = 0.;  // 3-strip: I_L / I_C (0 if invalid)
    double right_to_center_i = 0.; // 3-strip: I_R / I_C (0 if invalid)
    double left_to_center_p = 0.;
    double right_to_center_p = 0.;
    int valid_ratio = 0;
    double total_wave[kSamples]{};
};

// 从单条 28 点波形计算有符号积分（25..675 ns，乘 25 ns）与主极性峰值。
void compute_strip_integral_peak(const double arr_wave[kSamples], double& integral, double& peak) {
    double sum_all = 0.;
    double max_val = arr_wave[1];
    for (int i_t = 1; i_t < kSamples; ++i_t) {
        sum_all += arr_wave[i_t];
        if (arr_wave[i_t] > max_val)
            max_val = arr_wave[i_t];
    }
    integral = sum_all * kSampleDt;
    peak = max_val;
}

// 计算单个模式（总波形 + 各组成条）的幅值、比值与形状特征。
ModeFeatures compute_mode_features(const double arr_strip_waves[kMaxStrips][kSamples], int n_strips) {
    ModeFeatures features{};
    for (int i_t = 0; i_t < kSamples; ++i_t) {
        double total = 0.;
        for (int i_strip = 0; i_strip < n_strips; ++i_strip)
            total += arr_strip_waves[i_strip][i_t];
        features.total_wave[i_t] = total;
    }

    // 1. 总波形积分、峰值、峰时刻（3 点抛物线插值）、时间重心、脉宽、早/尾份额
    double sum_all = 0.;
    double sum_early = 0.;
    double sum_tail = 0.;
    double sum_pos_w = 0.;
    double sum_pos_wt = 0.;
    double sum_pos_wt2 = 0.;
    int i_peak = 1;
    double peak_val = features.total_wave[1];
    for (int i_t = 1; i_t < kSamples; ++i_t) {
        const double value = features.total_wave[i_t];
        const double time = i_t * kSampleDt;
        sum_all += value;
        if (i_t <= 6)
            sum_early += value;
        if (i_t >= 12)
            sum_tail += value;
        if (value > peak_val) {
            peak_val = value;
            i_peak = i_t;
        }
        if (value > 0.) {
            sum_pos_w += value;
            sum_pos_wt += value * time;
            sum_pos_wt2 += value * time * time;
        }
    }
    features.total_integral = sum_all * kSampleDt;
    features.total_peak = peak_val;
    if (std::abs(features.total_integral) > kTiny) {
        features.peak_to_integral = features.total_peak / features.total_integral;
        features.early_frac = (sum_early * kSampleDt) / features.total_integral;
        features.tail_frac = (sum_tail * kSampleDt) / features.total_integral;
    }
    // 抛物线插值峰时刻，避免 25 ns 离散台阶
    double t_peak = i_peak * kSampleDt;
    if (i_peak > 1 && i_peak < kSamples - 1) {
        const double ym = features.total_wave[i_peak - 1];
        const double y0 = features.total_wave[i_peak];
        const double yp = features.total_wave[i_peak + 1];
        const double denom = ym - 2. * y0 + yp;
        if (std::abs(denom) > kTiny) {
            const double delta = std::clamp(0.5 * (ym - yp) / denom, -0.5, 0.5);
            t_peak = (i_peak + delta) * kSampleDt;
        }
    }
    features.t_peak = t_peak;
    if (sum_pos_w > kTiny) {
        features.t_mean = sum_pos_wt / sum_pos_w;
        const double var_t = std::max(0., sum_pos_wt2 / sum_pos_w - features.t_mean * features.t_mean);
        features.t_rms = std::sqrt(var_t);
    }

    // 2. 逐条积分/峰值及共享/不对称比值
    double pos_sum_i = 0., pos_max_i = 0.;
    double pos_sum_p = 0., pos_max_p = 0.;
    for (int i_strip = 0; i_strip < n_strips; ++i_strip) {
        compute_strip_integral_peak(arr_strip_waves[i_strip], features.strip_integral[i_strip], features.strip_peak[i_strip]);
        const double value_i = std::max(0., features.strip_integral[i_strip]);
        const double value_p = std::max(0., features.strip_peak[i_strip]);
        pos_sum_i += value_i;
        pos_max_i = std::max(pos_max_i, value_i);
        pos_sum_p += value_p;
        pos_max_p = std::max(pos_max_p, value_p);
    }
    if (pos_sum_i > kTiny && pos_sum_p > kTiny) {
        features.valid_ratio = 1;
        features.sharing_i = 1.0 - pos_max_i / pos_sum_i;
        features.sharing_p = 1.0 - pos_max_p / pos_sum_p;
        if (n_strips == 2) {
            const double il = std::max(0., features.strip_integral[0]);
            const double ir = std::max(0., features.strip_integral[1]);
            const double pl = std::max(0., features.strip_peak[0]);
            const double pr = std::max(0., features.strip_peak[1]);
            features.asym_i = (ir - il) / pos_sum_i;
            features.asym_p = (pr - pl) / pos_sum_p;
            features.eta_i = ir / pos_sum_i;
            features.eta_p = pr / pos_sum_p;
        } else {
            // 3 条顺序为 [左, 中, 右]
            const double il = std::max(0., features.strip_integral[0]);
            const double ir = std::max(0., features.strip_integral[2]);
            const double pl = std::max(0., features.strip_peak[0]);
            const double pr = std::max(0., features.strip_peak[2]);
            features.asym_i = (ir - il) / pos_sum_i;
            features.asym_p = (pr - pl) / pos_sum_p;
            features.eta_i = features.asym_i;
            features.eta_p = features.asym_p;
            if (std::abs(features.strip_integral[1]) > kTiny) {
                features.left_to_center_i = features.strip_integral[0] / features.strip_integral[1];
                features.right_to_center_i = features.strip_integral[2] / features.strip_integral[1];
            }
            if (std::abs(features.strip_peak[1]) > kTiny) {
                features.left_to_center_p = features.strip_peak[0] / features.strip_peak[1];
                features.right_to_center_p = features.strip_peak[2] / features.strip_peak[1];
            }
        }
    }
    return features;
}

} // namespace

// 从 DLC560 10x10 雪崩库提取逐事例的连续 (x0, y0) 位置、ne、原始三模式 28 点总波形及幅值/比值/形状特征。
// 输入：samplelibrary_avalanche_y10.root（含 meta 与 region_ix_iy，50 ns 已整形 140 点 5 ns 波形）。
// 筛选：仅保留 ne > 0；无邻条筛选、无额外 ADC 噪声；X 原极性，Y 取反；奇偶 source_entry 标记训练/验证。
// 坐标单位统一保存为 mm（原库为 cm）；maxEntriesPerRegion > 0 时仅读取每格前 N 条供小样本验证。
void garfield_library_xy_features_prepare_AIinit(
    const char* library_file = "data/sim/samplelibrary_avalanche.root",
    const char* output_file = "result/sim/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/xy_features/prepared_features.root",
    Long64_t max_entries_per_region = 0) {
    // ===== 1. 读取雪崩库元数据 =====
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

    // ===== 2. 创建输出文件与特征树 =====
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
    TParameter<Long64_t>("max_entries_per_region", max_entries_per_region).Write();

    // 输出树分支变量
    Long64_t out_source_entry = -1;
    int out_is_train = 0;
    int out_region_x = 0, out_region_y = 0;
    int out_ne = 0;
    double out_x_mm = 0., out_y_mm = 0., out_z_mm = 0.;

    // 三种模式顺序：0=X_center (3 strips), 1=X_between (2 strips), 2=Y_center (3 strips)
    double out_total_integral[kModes]{};
    double out_total_peak[kModes]{};
    double out_unit_integral[kModes]{};
    double out_unit_peak[kModes]{};
    double out_peak_to_integral[kModes]{};
    double out_t_peak[kModes]{};
    double out_t_mean[kModes]{};
    double out_t_rms[kModes]{};
    double out_early_frac[kModes]{};
    double out_tail_frac[kModes]{};
    double out_asym_i[kModes]{};
    double out_asym_p[kModes]{};
    double out_sharing_i[kModes]{};
    double out_sharing_p[kModes]{};
    double out_eta_i[kModes]{};
    double out_eta_p[kModes]{};
    double out_left_to_center_i[kModes]{};
    double out_right_to_center_i[kModes]{};
    double out_left_to_center_p[kModes]{};
    double out_right_to_center_p[kModes]{};
    int out_valid_ratio[kModes]{};
    double out_strip_unit_integral[kModes][kMaxStrips]{};
    double out_strip_unit_peak[kModes][kMaxStrips]{};
    double out_wave[kModes][kSamples]{};

    // 模式间比值（ne 无关）
    double out_ratio_xbet_xcen_i = 0., out_ratio_xbet_xcen_p = 0.;
    double out_ratio_ycen_xcen_i = 0., out_ratio_ycen_xcen_p = 0.;

    TTree t_out("features", "DLC560 雪崩库三模式逐事例位置与信号特征（mm, ns, 25ns 28点）");
    t_out.Branch("source_entry", &out_source_entry);
    t_out.Branch("is_train", &out_is_train);
    t_out.Branch("region_x", &out_region_x);
    t_out.Branch("region_y", &out_region_y);
    t_out.Branch("ne", &out_ne);
    t_out.Branch("x0_mm", &out_x_mm);
    t_out.Branch("y0_mm", &out_y_mm);
    t_out.Branch("z0_mm", &out_z_mm);

    t_out.Branch("total_integral", out_total_integral, "total_integral[3]/D");
    t_out.Branch("total_peak", out_total_peak, "total_peak[3]/D");
    t_out.Branch("unit_integral", out_unit_integral, "unit_integral[3]/D");
    t_out.Branch("unit_peak", out_unit_peak, "unit_peak[3]/D");
    t_out.Branch("peak_to_integral", out_peak_to_integral, "peak_to_integral[3]/D");
    t_out.Branch("t_peak_ns", out_t_peak, "t_peak_ns[3]/D");
    t_out.Branch("t_mean_ns", out_t_mean, "t_mean_ns[3]/D");
    t_out.Branch("t_rms_ns", out_t_rms, "t_rms_ns[3]/D");
    t_out.Branch("early_frac", out_early_frac, "early_frac[3]/D");
    t_out.Branch("tail_frac", out_tail_frac, "tail_frac[3]/D");
    t_out.Branch("asym_i", out_asym_i, "asym_i[3]/D");
    t_out.Branch("asym_p", out_asym_p, "asym_p[3]/D");
    t_out.Branch("sharing_i", out_sharing_i, "sharing_i[3]/D");
    t_out.Branch("sharing_p", out_sharing_p, "sharing_p[3]/D");
    t_out.Branch("eta_i", out_eta_i, "eta_i[3]/D");
    t_out.Branch("eta_p", out_eta_p, "eta_p[3]/D");
    t_out.Branch("left_to_center_i", out_left_to_center_i, "left_to_center_i[3]/D");
    t_out.Branch("right_to_center_i", out_right_to_center_i, "right_to_center_i[3]/D");
    t_out.Branch("left_to_center_p", out_left_to_center_p, "left_to_center_p[3]/D");
    t_out.Branch("right_to_center_p", out_right_to_center_p, "right_to_center_p[3]/D");
    t_out.Branch("valid_ratio", out_valid_ratio, "valid_ratio[3]/I");
    t_out.Branch("strip_unit_integral", out_strip_unit_integral, "strip_unit_integral[3][3]/D");
    t_out.Branch("strip_unit_peak", out_strip_unit_peak, "strip_unit_peak[3][3]/D");
    t_out.Branch("total_wave", out_wave, "total_wave[3][28]/D");

    t_out.Branch("ratio_xbet_xcen_i", &out_ratio_xbet_xcen_i);
    t_out.Branch("ratio_xbet_xcen_p", &out_ratio_xbet_xcen_p);
    t_out.Branch("ratio_ycen_xcen_i", &out_ratio_ycen_xcen_i);
    t_out.Branch("ratio_ycen_xcen_p", &out_ratio_ycen_xcen_p);

    // ===== 3. 遍历全部 region_ix_iy 提取特征 =====
    // 8 路原始分支名：
    // X_center:  sigxtestminus2_shaped, sigzero_shaped, sigxtest2_shaped
    // X_between: sigxtestminus1_shaped, sigxtest1_shaped
    // Y_center:  sigytestminus1_shaped, sigy_shaped, sigytest1_shaped (取反)
    const char* k_branch_names[8] = {
        "sigxtestminus2_shaped", "sigzero_shaped", "sigxtest2_shaped",
        "sigxtestminus1_shaped", "sigxtest1_shaped",
        "sigytestminus1_shaped", "sigy_shaped", "sigytest1_shaped"
    };
    const int k_mode_sizes[kModes] = {3, 2, 3};
    const int k_mode_channel_indices[kModes][kMaxStrips] = {{0, 1, 2}, {3, 4, -1}, {5, 6, 7}};
    const double k_mode_polarity[kModes] = {1.0, 1.0, -1.0};

    Long64_t total_read = 0;
    Long64_t total_kept = 0;
    Long64_t total_train = 0;
    Long64_t total_val = 0;

    for (int i_region_x = 0; i_region_x < n_bins; ++i_region_x) {
        for (int i_region_y = 0; i_region_y < n_bins; ++i_region_y) {
            TTree* t_region = file_in.Get<TTree>(Form("region_%d_%d", i_region_x, i_region_y));
            if (!t_region)
                throw std::runtime_error(Form("缺少库格树 region_%d_%d", i_region_x, i_region_y));

            double x0 = 0., y0 = 0., z0 = 0.;
            int ne = 0;
            Long64_t source_entry = -1;
            std::array<std::vector<double>, 8> arr_raw_buffers;
            std::array<std::vector<double>*, 8> arr_raw_ptrs;
            for (int i_chan = 0; i_chan < 8; ++i_chan)
                arr_raw_ptrs[i_chan] = &arr_raw_buffers[i_chan];

            t_region->SetBranchStatus("*", 0);
            t_region->SetBranchStatus("x0", 1);
            t_region->SetBranchStatus("y0", 1);
            t_region->SetBranchStatus("z0", 1);
            t_region->SetBranchStatus("ne", 1);
            t_region->SetBranchStatus("source_entry", 1);
            if (t_region->SetBranchAddress("x0", &x0) < 0 || t_region->SetBranchAddress("y0", &y0) < 0 ||
                t_region->SetBranchAddress("z0", &z0) < 0 || t_region->SetBranchAddress("ne", &ne) < 0 ||
                t_region->SetBranchAddress("source_entry", &source_entry) < 0)
                throw std::runtime_error("无法绑定雪崩库基本分支");
            for (int i_chan = 0; i_chan < 8; ++i_chan) {
                t_region->SetBranchStatus(k_branch_names[i_chan], 1);
                if (t_region->SetBranchAddress(k_branch_names[i_chan], &arr_raw_ptrs[i_chan]) < 0)
                    throw std::runtime_error(std::string("无法绑定波形分支：") + k_branch_names[i_chan]);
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

                for (int i_mode = 0; i_mode < kModes; ++i_mode) {
                    double arr_strip_waves[kMaxStrips][kSamples]{};
                    for (int i_strip = 0; i_strip < k_mode_sizes[i_mode]; ++i_strip) {
                        const auto& vec_source = arr_raw_buffers[k_mode_channel_indices[i_mode][i_strip]];
                        if (static_cast<int>(vec_source.size()) < (kSamples - 1) * kRawStride + 1)
                            throw std::runtime_error("雪崩库波形长度不足 140 点");
                        for (int i_t = 0; i_t < kSamples; ++i_t)
                            arr_strip_waves[i_strip][i_t] = k_mode_polarity[i_mode] * vec_source[i_t * kRawStride];
                    }
                    const ModeFeatures features = compute_mode_features(arr_strip_waves, k_mode_sizes[i_mode]);
                    out_total_integral[i_mode] = features.total_integral;
                    out_total_peak[i_mode] = features.total_peak;
                    out_unit_integral[i_mode] = features.total_integral / ne;
                    out_unit_peak[i_mode] = features.total_peak / ne;
                    out_peak_to_integral[i_mode] = features.peak_to_integral;
                    out_t_peak[i_mode] = features.t_peak;
                    out_t_mean[i_mode] = features.t_mean;
                    out_t_rms[i_mode] = features.t_rms;
                    out_early_frac[i_mode] = features.early_frac;
                    out_tail_frac[i_mode] = features.tail_frac;
                    out_asym_i[i_mode] = features.asym_i;
                    out_asym_p[i_mode] = features.asym_p;
                    out_sharing_i[i_mode] = features.sharing_i;
                    out_sharing_p[i_mode] = features.sharing_p;
                    out_eta_i[i_mode] = features.eta_i;
                    out_eta_p[i_mode] = features.eta_p;
                    out_left_to_center_i[i_mode] = features.left_to_center_i;
                    out_right_to_center_i[i_mode] = features.right_to_center_i;
                    out_left_to_center_p[i_mode] = features.left_to_center_p;
                    out_right_to_center_p[i_mode] = features.right_to_center_p;
                    out_valid_ratio[i_mode] = features.valid_ratio;
                    for (int i_strip = 0; i_strip < kMaxStrips; ++i_strip) {
                        out_strip_unit_integral[i_mode][i_strip] = (i_strip < k_mode_sizes[i_mode]) ? (features.strip_integral[i_strip] / ne) : 0.;
                        out_strip_unit_peak[i_mode][i_strip] = (i_strip < k_mode_sizes[i_mode]) ? (features.strip_peak[i_strip] / ne) : 0.;
                    }
                    for (int i_t = 0; i_t < kSamples; ++i_t)
                        out_wave[i_mode][i_t] = features.total_wave[i_t];
                }

                out_ratio_xbet_xcen_i = (std::abs(out_total_integral[0]) > kTiny) ? (out_total_integral[1] / out_total_integral[0]) : 0.;
                out_ratio_xbet_xcen_p = (std::abs(out_total_peak[0]) > kTiny) ? (out_total_peak[1] / out_total_peak[0]) : 0.;
                out_ratio_ycen_xcen_i = (std::abs(out_total_integral[0]) > kTiny) ? (out_total_integral[2] / out_total_integral[0]) : 0.;
                out_ratio_ycen_xcen_p = (std::abs(out_total_peak[0]) > kTiny) ? (out_total_peak[2] / out_total_peak[0]) : 0.;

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

    std::cout << "[library_xy_prepare] read=" << total_read << " kept(ne>0)=" << total_kept
              << " train=" << total_train << " val=" << total_val
              << " x=[" << xmin_mm << "," << xmax_mm << "]mm y=[" << ymin_mm << "," << ymax_mm << "]mm\n";
}
