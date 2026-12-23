#include "../../../../../../pubilc/MatrixUtils.h"

#include <TDecompSVD.h>
#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr int kModes = 3;
constexpr int kMaxStrips = 3;
constexpr int kSamples = 28;
constexpr int kActiveSamples = 27; // 25..675 ns
constexpr double kSampleDt = 25.0;
constexpr double kTiny = 1e-12;

struct RunningStat {
    Long64_t n_points = 0;
    double mean_value = 0.;
    double sum_sq_dev = 0.;

    void add(double sample) {
        if (!std::isfinite(sample))
            return;
        ++n_points;
        const double delta = sample - mean_value;
        mean_value += delta / static_cast<double>(n_points);
        sum_sq_dev += delta * (sample - mean_value);
    }

    double mean() const { return n_points > 0 ? mean_value : 0.; }
    double sd() const { return n_points > 1 ? std::sqrt(std::max(0., sum_sq_dev / static_cast<double>(n_points - 1))) : 0.; }
};

struct EventRecord {
    Long64_t source_entry = -1;
    int is_train = 0;
    int region_x = 0;
    int region_y = 0;
    int ne = 0;
    double x0 = 0.;
    double y0 = 0.;
    double unit_integral[kModes]{};
    double unit_peak[kModes]{};
    double p_over_i[kModes]{};
    double t_peak[kModes]{};
    double t_mean[kModes]{};
    double t_rms[kModes]{};
    double early_frac[kModes]{};
    double tail_frac[kModes]{};
    double asym_i[kModes]{};
    double asym_p[kModes]{};
    double sharing_i[kModes]{};
    double sharing_p[kModes]{};
    double eta_i[kModes]{};
    double eta_p[kModes]{};
    double left_to_center_i[kModes]{};
    double right_to_center_i[kModes]{};
    int valid_ratio[kModes]{};
    double strip_unit_integral[kModes][kMaxStrips]{};
    double ratio_xbet_xcen_i = 0.;
    double ratio_ycen_xcen_i = 0.;
    double ratio_ycen_xcen_p = 0.;
    double waveform[kModes][kSamples]{};
};

struct SimpleGlsModel {
    TVectorD vec_response = TVectorD(kSamples);
    TVectorD vec_bias = TVectorD(kSamples);
    TMatrixD mat_M = TMatrixD(1, kSamples);
    bool is_valid = false;
};

SimpleGlsModel fit_gls_subset(const std::vector<const EventRecord*>& vec_subset, int mode) {
    SimpleGlsModel model;
    if (vec_subset.size() < 30)
        return model;
    model.vec_response.Zero();
    double sum_ne = 0.;
    for (const auto* p_event : vec_subset) {
        for (int i_t = 0; i_t < kSamples; ++i_t)
            model.vec_response(i_t) += p_event->waveform[mode][i_t];
        sum_ne += p_event->ne;
    }
    if (!(sum_ne > 0.))
        return model;
    model.vec_response *= 1. / sum_ne;

    model.vec_bias.Zero();
    std::vector<TVectorD> vec_residuals;
    vec_residuals.reserve(vec_subset.size());
    for (const auto* p_event : vec_subset) {
        TVectorD vec_res(kSamples);
        for (int i_t = 0; i_t < kSamples; ++i_t)
            vec_res(i_t) = p_event->waveform[mode][i_t] - p_event->ne * model.vec_response(i_t);
        model.vec_bias += vec_res;
        vec_residuals.push_back(std::move(vec_res));
    }
    model.vec_bias *= 1. / static_cast<double>(vec_subset.size());

    TMatrixD mat_vwave(kSamples, kSamples);
    mat_vwave.Zero();
    for (const auto& vec_res : vec_residuals) {
        TVectorD vec_centered = vec_res - model.vec_bias;
        mat_vwave.Rank1Update(vec_centered, 1.);
    }
    mat_vwave *= 1. / static_cast<double>(vec_subset.size() - 1);

    TMatrixD mat_A(kSamples, 1);
    TMatrixDColumn(mat_A, 0) = model.vec_response;
    try {
        const auto solved = SimAnalysis::WhitenWithExactConstraints(mat_A, mat_vwave);
        if (!std::isfinite(solved.C(0, 0)) || solved.C(0, 0) < 0.)
            return model;
        model.mat_M.ResizeTo(solved.M);
        model.mat_M = solved.M;
        model.is_valid = true;
    } catch (...) {
        model.is_valid = false;
    }
    return model;
}

double eval_gls_charge(const SimpleGlsModel& model, const double waveform[kSamples]) {
    double charge_est = 0.;
    for (int i_t = 0; i_t < kSamples; ++i_t)
        charge_est += model.mat_M(0, i_t) * (waveform[i_t] - model.vec_bias(i_t));
    return charge_est;
}

double compute_pearson(const std::vector<double>& vec_a, const std::vector<double>& vec_b) {
    if (vec_a.size() != vec_b.size() || vec_a.size() < 2)
        return 0.;
    double mean_a = 0., mean_b = 0.;
    for (std::size_t i_event = 0; i_event < vec_a.size(); ++i_event) {
        mean_a += vec_a[i_event];
        mean_b += vec_b[i_event];
    }
    mean_a /= static_cast<double>(vec_a.size());
    mean_b /= static_cast<double>(vec_b.size());
    double sum_xx = 0., sum_yy = 0., sum_xy = 0.;
    for (std::size_t i_event = 0; i_event < vec_a.size(); ++i_event) {
        const double diff_a = vec_a[i_event] - mean_a;
        const double diff_b = vec_b[i_event] - mean_b;
        sum_xx += diff_a * diff_a;
        sum_yy += diff_b * diff_b;
        sum_xy += diff_a * diff_b;
    }
    if (sum_xx <= kTiny || sum_yy <= kTiny)
        return 0.;
    return sum_xy / std::sqrt(sum_xx * sum_yy);
}

// 100 档单轴汇总与模板 SVD
struct AxisScanResult {
    TMatrixD mat_svd_basis[kModes];      // 27 x 3（总单位电子模板偏差的前 3 阶左奇异向量）
    TMatrixD mat_shape_svd_basis[kModes]; // 27 x 3（单位积分纯形状偏差的前 3 阶左奇异向量）
    double amp_var_frac[kModes]{};
    double ortho_var_frac[kModes]{};
    double svd_cum_frac[kModes][3]{};
    double shape_svd_cum_frac[kModes][3]{};
};

} // namespace

// 对 prepared_features.root 执行：
// 1. x0 100 档、y0 100 档逐模式幅值/比值/形状扫描与单位电子模板 SVD 分解；
// 2. 10x10 二维网格交叉耦合方差分解（X / Y / X*Y 交互）；
// 3. 独立训练/验证（奇偶 source_entry）的 GLS 拓展候选观测量排序（含纯波形 SVD 投影比与 10 档分箱 GLS RMSE 对照）。
void garfield_library_xy_features_scan_AIinit(
    const char* prepared_file = "result/sim/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/xy_features/prepared_features.root",
    const char* output_file = "result/sim/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/xy_features/xy_100bin_summary.root",
    int n_bins_1d = 100,
    int n_gls_bins = 10) {
    if (n_bins_1d < 10 || n_gls_bins < 2)
        throw std::runtime_error("分档数过小");

    // ===== 1. 读取 prepared_features.root =====
    TFile file_in(prepared_file, "READ");
    if (file_in.IsZombie())
        throw std::runtime_error(std::string("无法打开准备文件：") + prepared_file);
    const auto* p_status = file_in.Get<TNamed>("data/solve_status");
    auto* t_input = file_in.Get<TTree>("data/features");
    const auto* p_xmin = file_in.Get<TParameter<double>>("data/xmin_mm");
    const auto* p_xmax = file_in.Get<TParameter<double>>("data/xmax_mm");
    const auto* p_ymin = file_in.Get<TParameter<double>>("data/ymin_mm");
    const auto* p_ymax = file_in.Get<TParameter<double>>("data/ymax_mm");
    if (!p_status || TString(p_status->GetTitle()) != "success" || !t_input || !p_xmin || !p_xmax || !p_ymin || !p_ymax)
        throw std::runtime_error("准备文件缺少有效 solve_status、features 树或坐标边界");

    const double xmin = p_xmin->GetVal();
    const double xmax = p_xmax->GetVal();
    const double ymin = p_ymin->GetVal();
    const double ymax = p_ymax->GetVal();
    const double step_x = (xmax - xmin) / n_bins_1d;
    const double step_y = (ymax - ymin) / n_bins_1d;

    EventRecord row;
    t_input->SetBranchAddress("source_entry", &row.source_entry);
    t_input->SetBranchAddress("is_train", &row.is_train);
    t_input->SetBranchAddress("region_x", &row.region_x);
    t_input->SetBranchAddress("region_y", &row.region_y);
    t_input->SetBranchAddress("ne", &row.ne);
    t_input->SetBranchAddress("x0_mm", &row.x0);
    t_input->SetBranchAddress("y0_mm", &row.y0);
    t_input->SetBranchAddress("unit_integral", row.unit_integral);
    t_input->SetBranchAddress("unit_peak", row.unit_peak);
    t_input->SetBranchAddress("peak_to_integral", row.p_over_i);
    t_input->SetBranchAddress("t_peak_ns", row.t_peak);
    t_input->SetBranchAddress("t_mean_ns", row.t_mean);
    t_input->SetBranchAddress("t_rms_ns", row.t_rms);
    t_input->SetBranchAddress("early_frac", row.early_frac);
    t_input->SetBranchAddress("tail_frac", row.tail_frac);
    t_input->SetBranchAddress("asym_i", row.asym_i);
    t_input->SetBranchAddress("asym_p", row.asym_p);
    t_input->SetBranchAddress("sharing_i", row.sharing_i);
    t_input->SetBranchAddress("sharing_p", row.sharing_p);
    t_input->SetBranchAddress("eta_i", row.eta_i);
    t_input->SetBranchAddress("eta_p", row.eta_p);
    t_input->SetBranchAddress("left_to_center_i", row.left_to_center_i);
    t_input->SetBranchAddress("right_to_center_i", row.right_to_center_i);
    t_input->SetBranchAddress("valid_ratio", row.valid_ratio);
    t_input->SetBranchAddress("strip_unit_integral", row.strip_unit_integral);
    t_input->SetBranchAddress("ratio_xbet_xcen_i", &row.ratio_xbet_xcen_i);
    t_input->SetBranchAddress("ratio_ycen_xcen_i", &row.ratio_ycen_xcen_i);
    t_input->SetBranchAddress("ratio_ycen_xcen_p", &row.ratio_ycen_xcen_p);
    t_input->SetBranchAddress("total_wave", row.waveform);

    std::vector<EventRecord> vec_events;
    vec_events.reserve(t_input->GetEntries());
    for (Long64_t i_entry = 0; i_entry < t_input->GetEntries(); ++i_entry) {
        if (t_input->GetEntry(i_entry) <= 0)
            throw std::runtime_error("读取准备特征树失败");
        vec_events.push_back(row);
    }
    file_in.Close();

    if (vec_events.size() < 200)
        throw std::runtime_error("有效事例数过少");

    // ===== 2. 全局单位电子模板与归一化形状（全库用于结构扫描，训练集用于后续 GLS 对照） =====
    TVectorD arr_global_tpl[kModes];
    TVectorD arr_global_shape[kModes];
    double arr_global_tpl_i[kModes]{};
    double arr_global_tpl_norm[kModes]{};
    double arr_global_shape_norm[kModes]{};
    double total_ne_all = 0.;
    for (int i_mode = 0; i_mode < kModes; ++i_mode) {
        arr_global_tpl[i_mode].ResizeTo(kSamples);
        arr_global_tpl[i_mode].Zero();
        arr_global_shape[i_mode].ResizeTo(kSamples);
        arr_global_shape[i_mode].Zero();
    }
    for (const auto& p_event : vec_events) {
        total_ne_all += p_event.ne;
        for (int i_mode = 0; i_mode < kModes; ++i_mode)
            for (int i_t = 0; i_t < kSamples; ++i_t)
                arr_global_tpl[i_mode](i_t) += p_event.waveform[i_mode][i_t];
    }
    for (int i_mode = 0; i_mode < kModes; ++i_mode) {
        arr_global_tpl[i_mode] *= 1. / total_ne_all;
        double sum_integral = 0., norm2 = 0.;
        for (int i_t = 1; i_t < kSamples; ++i_t) {
            sum_integral += arr_global_tpl[i_mode](i_t);
            norm2 += arr_global_tpl[i_mode](i_t) * arr_global_tpl[i_mode](i_t);
        }
        arr_global_tpl_i[i_mode] = sum_integral * kSampleDt;
        arr_global_tpl_norm[i_mode] = std::sqrt(norm2);
        double snorm2 = 0.;
        for (int i_t = 1; i_t < kSamples; ++i_t) {
            arr_global_shape[i_mode](i_t) = (std::abs(arr_global_tpl_i[i_mode]) > kTiny) ? (arr_global_tpl[i_mode](i_t) / arr_global_tpl_i[i_mode]) : 0.;
            snorm2 += arr_global_shape[i_mode](i_t) * arr_global_shape[i_mode](i_t);
        }
        arr_global_shape_norm[i_mode] = std::sqrt(snorm2);
    }

    // ===== 3. 创建输出文件 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie())
        throw std::runtime_error(std::string("无法创建输出文件（可能已存在）：") + output_file);
    auto* dir_data = file_out.mkdir("data");
    dir_data->cd();
    TNamed named_status("solve_status", "failed");
    named_status.Write();
    TNamed("prepared_file", prepared_file).Write();
    TParameter<int>("n_bins_1d", n_bins_1d).Write();
    TParameter<int>("n_gls_bins", n_gls_bins).Write();
    TParameter<double>("xmin_mm", xmin).Write();
    TParameter<double>("xmax_mm", xmax).Write();
    TParameter<double>("ymin_mm", ymin).Write();
    TParameter<double>("ymax_mm", ymax).Write();
    for (int i_mode = 0; i_mode < kModes; ++i_mode)
        arr_global_tpl[i_mode].Write(Form("global_template_m%d", i_mode));

    // ===== 4. 沿 x0 和 y0 各做 nBins1D 档扫描与模板 SVD =====
    AxisScanResult arr_axis_result[2];
    const char* k_axis_tree_names[2] = {"scan_x", "scan_y"};
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        const double coord_min = (i_axis == 0) ? xmin : ymin;
        const double coord_step = (i_axis == 0) ? step_x : step_y;

        // 每个 (mode, bin) 累计模板与统计
        struct BinAccum {
            Long64_t count = 0;
            double sum_ne = 0.;
            double sum_coord = 0.;
            double sum_wave[kSamples]{};
            RunningStat unit_integral, unit_peak, p_over_i, t_peak, t_mean, t_rms, early_frac, tail_frac;
            RunningStat asym_i, asym_p, sharing_i, sharing_p, eta_i, eta_p, left_to_center_i, right_to_center_i;
            RunningStat strip_unit_integral[kMaxStrips];
            RunningStat ratio_xbet_xcen_i, ratio_ycen_xcen_i;
        };
        std::vector<std::vector<BinAccum>> arr_bins(kModes, std::vector<BinAccum>(n_bins_1d));

        for (const auto& p_event : vec_events) {
            const double coord = (i_axis == 0) ? p_event.x0 : p_event.y0;
            int i_bin = static_cast<int>(std::floor((coord - coord_min) / coord_step));
            i_bin = std::clamp(i_bin, 0, n_bins_1d - 1);
            for (int i_mode = 0; i_mode < kModes; ++i_mode) {
                auto& bin_acc = arr_bins[i_mode][i_bin];
                bin_acc.count++;
                bin_acc.sum_ne += p_event.ne;
                bin_acc.sum_coord += coord;
                for (int i_t = 0; i_t < kSamples; ++i_t)
                    bin_acc.sum_wave[i_t] += p_event.waveform[i_mode][i_t];
                bin_acc.unit_integral.add(p_event.unit_integral[i_mode]);
                bin_acc.unit_peak.add(p_event.unit_peak[i_mode]);
                bin_acc.p_over_i.add(p_event.p_over_i[i_mode]);
                bin_acc.t_peak.add(p_event.t_peak[i_mode]);
                bin_acc.t_mean.add(p_event.t_mean[i_mode]);
                bin_acc.t_rms.add(p_event.t_rms[i_mode]);
                bin_acc.early_frac.add(p_event.early_frac[i_mode]);
                bin_acc.tail_frac.add(p_event.tail_frac[i_mode]);
                if (p_event.valid_ratio[i_mode]) {
                    bin_acc.asym_i.add(p_event.asym_i[i_mode]);
                    bin_acc.asym_p.add(p_event.asym_p[i_mode]);
                    bin_acc.sharing_i.add(p_event.sharing_i[i_mode]);
                    bin_acc.sharing_p.add(p_event.sharing_p[i_mode]);
                    bin_acc.eta_i.add(p_event.eta_i[i_mode]);
                    bin_acc.eta_p.add(p_event.eta_p[i_mode]);
                    bin_acc.left_to_center_i.add(p_event.left_to_center_i[i_mode]);
                    bin_acc.right_to_center_i.add(p_event.right_to_center_i[i_mode]);
                }
                for (int i_strip = 0; i_strip < kMaxStrips; ++i_strip)
                    bin_acc.strip_unit_integral[i_strip].add(p_event.strip_unit_integral[i_mode][i_strip]);
                bin_acc.ratio_xbet_xcen_i.add(p_event.ratio_xbet_xcen_i);
                bin_acc.ratio_ycen_xcen_i.add(p_event.ratio_ycen_xcen_i);
            }
        }

        // 对每个模式构造 27 x nBins1D 模板偏差矩阵并做 SVD
        std::vector<std::vector<std::array<double, 3>>> arr_svd_coeff(kModes, std::vector<std::array<double, 3>>(n_bins_1d));
        std::vector<std::vector<std::array<double, 3>>> arr_shape_svd_coeff(kModes, std::vector<std::array<double, 3>>(n_bins_1d));
        std::vector<std::vector<double>> arr_bin_tpl_i(kModes, std::vector<double>(n_bins_1d, 0.));
        std::vector<std::vector<double>> arr_bin_tpl_p(kModes, std::vector<double>(n_bins_1d, 0.));
        std::vector<std::vector<double>> arr_bin_amp_rel(kModes, std::vector<double>(n_bins_1d, 0.));
        std::vector<std::vector<double>> arr_bin_shape_diff(kModes, std::vector<double>(n_bins_1d, 0.));
        std::vector<std::vector<double>> arr_bin_ortho_rel(kModes, std::vector<double>(n_bins_1d, 0.));

        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            TMatrixD mat_diff(kActiveSamples, n_bins_1d);
            TMatrixD mat_shape_diff(kActiveSamples, n_bins_1d);
            mat_diff.Zero();
            mat_shape_diff.Zero();
            double sum_total_diff_sq = 0., sum_parallel_sq = 0., sum_ortho_sq = 0.;
            for (int i_bin = 0; i_bin < n_bins_1d; ++i_bin) {
                const auto& bin_acc = arr_bins[i_mode][i_bin];
                if (bin_acc.sum_ne <= 0.)
                    continue;
                double arr_tpl[kSamples]{};
                double sum_integral = 0., max_val = -1e30;
                for (int i_t = 1; i_t < kSamples; ++i_t) {
                    arr_tpl[i_t] = bin_acc.sum_wave[i_t] / bin_acc.sum_ne;
                    sum_integral += arr_tpl[i_t];
                    if (arr_tpl[i_t] > max_val)
                        max_val = arr_tpl[i_t];
                }
                arr_bin_tpl_i[i_mode][i_bin] = sum_integral * kSampleDt;
                arr_bin_tpl_p[i_mode][i_bin] = max_val;
                arr_bin_amp_rel[i_mode][i_bin] = (std::abs(arr_global_tpl_i[i_mode]) > kTiny) ? (arr_bin_tpl_i[i_mode][i_bin] / arr_global_tpl_i[i_mode] - 1.0) : 0.;

                // 计算总偏差、沿全局模板方向的平行分量（纯幅度缩放）与正交分量（纯形状变化）
                double dot_global = 0., diff_sq = 0., shape_diff_sq = 0.;
                for (int i_t = 1; i_t < kSamples; ++i_t) {
                    const double diff = arr_tpl[i_t] - arr_global_tpl[i_mode](i_t);
                    mat_diff(i_t - 1, i_bin) = diff;
                    dot_global += diff * arr_global_tpl[i_mode](i_t);
                    diff_sq += diff * diff;
                    const double shape_sample = (std::abs(arr_bin_tpl_i[i_mode][i_bin]) > kTiny) ? (arr_tpl[i_t] / arr_bin_tpl_i[i_mode][i_bin]) : 0.;
                    const double shape_dev = shape_sample - arr_global_shape[i_mode](i_t);
                    mat_shape_diff(i_t - 1, i_bin) = shape_dev;
                    shape_diff_sq += shape_dev * shape_dev;
                }
                const double parallel_amp = (arr_global_tpl_norm[i_mode] > kTiny) ? (dot_global / arr_global_tpl_norm[i_mode]) : 0.;
                const double ortho_sq = std::max(0., diff_sq - parallel_amp * parallel_amp);
                sum_total_diff_sq += diff_sq;
                sum_parallel_sq += parallel_amp * parallel_amp;
                sum_ortho_sq += ortho_sq;
                arr_bin_shape_diff[i_mode][i_bin] = (arr_global_shape_norm[i_mode] > kTiny) ? (std::sqrt(shape_diff_sq) / arr_global_shape_norm[i_mode]) : 0.;
                arr_bin_ortho_rel[i_mode][i_bin] = (arr_global_tpl_norm[i_mode] > kTiny) ? (std::sqrt(ortho_sq) / arr_global_tpl_norm[i_mode]) : 0.;
            }
            arr_axis_result[i_axis].amp_var_frac[i_mode] = (sum_total_diff_sq > kTiny) ? (sum_parallel_sq / sum_total_diff_sq) : 0.;
            arr_axis_result[i_axis].ortho_var_frac[i_mode] = (sum_total_diff_sq > kTiny) ? (sum_ortho_sq / sum_total_diff_sq) : 0.;

            // SVD 分解（总模板偏差）：ROOT TDecompSVD 要求 rows >= cols，对 nBins1D x 27 转置矩阵分解，
            // 其右奇异向量矩阵 V (27 x 27) 的前三列即为时间波形空间的 SVD 主基。
            {
                TMatrixD mat_diff_t(TMatrixD::kTransposed, mat_diff);
                TDecompSVD svd_solver(mat_diff_t);
                const TMatrixD mat_V = svd_solver.GetV();
                const TVectorD vec_sigma = svd_solver.GetSig();
                double total_sq = 0.;
                for (int i_sigma = 0; i_sigma < vec_sigma.GetNrows(); ++i_sigma)
                    total_sq += vec_sigma(i_sigma) * vec_sigma(i_sigma);
                arr_axis_result[i_axis].mat_svd_basis[i_mode].ResizeTo(kActiveSamples, 3);
                double cum_var = 0.;
                for (int i_comp = 0; i_comp < 3; ++i_comp) {
                    if (i_comp < vec_sigma.GetNrows())
                        cum_var += vec_sigma(i_comp) * vec_sigma(i_comp);
                    arr_axis_result[i_axis].svd_cum_frac[i_mode][i_comp] = (total_sq > kTiny) ? (cum_var / total_sq) : 0.;
                    for (int i_t = 0; i_t < kActiveSamples; ++i_t)
                        arr_axis_result[i_axis].mat_svd_basis[i_mode](i_t, i_comp) = (i_comp < mat_V.GetNcols()) ? mat_V(i_t, i_comp) : 0.;
                }
                for (int i_bin = 0; i_bin < n_bins_1d; ++i_bin) {
                    for (int i_comp = 0; i_comp < 3; ++i_comp) {
                        double coeff = 0.;
                        for (int i_t = 0; i_t < kActiveSamples; ++i_t)
                            coeff += mat_diff(i_t, i_bin) * arr_axis_result[i_axis].mat_svd_basis[i_mode](i_t, i_comp);
                        arr_svd_coeff[i_mode][i_bin][i_comp] = coeff;
                    }
                }
                dir_data->cd();
                arr_axis_result[i_axis].mat_svd_basis[i_mode].Write(Form("svd_basis_axis%d_m%d", i_axis, i_mode));
            }
            // SVD 分解（纯形状偏差）
            {
                TMatrixD mat_shape_diff_t(TMatrixD::kTransposed, mat_shape_diff);
                TDecompSVD svd_solver(mat_shape_diff_t);
                const TMatrixD mat_V = svd_solver.GetV();
                const TVectorD vec_sigma = svd_solver.GetSig();
                double total_sq = 0.;
                for (int i_sigma = 0; i_sigma < vec_sigma.GetNrows(); ++i_sigma)
                    total_sq += vec_sigma(i_sigma) * vec_sigma(i_sigma);
                arr_axis_result[i_axis].mat_shape_svd_basis[i_mode].ResizeTo(kActiveSamples, 3);
                double cum_var = 0.;
                for (int i_comp = 0; i_comp < 3; ++i_comp) {
                    if (i_comp < vec_sigma.GetNrows())
                        cum_var += vec_sigma(i_comp) * vec_sigma(i_comp);
                    arr_axis_result[i_axis].shape_svd_cum_frac[i_mode][i_comp] = (total_sq > kTiny) ? (cum_var / total_sq) : 0.;
                    for (int i_t = 0; i_t < kActiveSamples; ++i_t)
                        arr_axis_result[i_axis].mat_shape_svd_basis[i_mode](i_t, i_comp) = (i_comp < mat_V.GetNcols()) ? mat_V(i_t, i_comp) : 0.;
                }
                for (int i_bin = 0; i_bin < n_bins_1d; ++i_bin) {
                    for (int i_comp = 0; i_comp < 3; ++i_comp) {
                        double shape_coeff = 0.;
                        for (int i_t = 0; i_t < kActiveSamples; ++i_t)
                            shape_coeff += mat_shape_diff(i_t, i_bin) * arr_axis_result[i_axis].mat_shape_svd_basis[i_mode](i_t, i_comp);
                        arr_shape_svd_coeff[i_mode][i_bin][i_comp] = shape_coeff;
                    }
                }
                dir_data->cd();
                arr_axis_result[i_axis].mat_shape_svd_basis[i_mode].Write(Form("shape_svd_basis_axis%d_m%d", i_axis, i_mode));
            }
        }

        // 写入 scan_x / scan_y 树
        dir_data->cd();
        int out_mode = 0, out_bin = 0;
        Long64_t out_count = 0;
        double out_coord_center = 0., out_coord_mean = 0.;
        double out_tpl_i = 0., out_tpl_p = 0., out_amp_rel = 0., out_shape_diff = 0., out_ortho_rel = 0.;
        double out_svd_c[3]{}, out_shape_svd_c[3]{};
        double out_unit_i_mean = 0., out_unit_i_sd = 0., out_unit_p_mean = 0., out_unit_p_sd = 0.;
        double out_p_over_i_mean = 0., out_p_over_i_sd = 0.;
        double out_t_peak_mean = 0., out_t_peak_sd = 0., out_t_mean_mean = 0., out_t_mean_sd = 0., out_t_rms_mean = 0., out_t_rms_sd = 0.;
        double out_early_frac_mean = 0., out_early_frac_sd = 0., out_tail_frac_mean = 0., out_tail_frac_sd = 0.;
        double out_asym_i_mean = 0., out_asym_i_sd = 0., out_asym_p_mean = 0., out_asym_p_sd = 0.;
        double out_sharing_i_mean = 0., out_sharing_i_sd = 0., out_sharing_p_mean = 0., out_sharing_p_sd = 0.;
        double out_eta_i_mean = 0., out_eta_i_sd = 0., out_eta_p_mean = 0., out_eta_p_sd = 0.;
        double out_left_to_center_i_mean = 0., out_right_to_center_i_mean = 0.;
        double out_strip_unit_i_mean[kMaxStrips]{};
        double out_ratio_xbet_xcen_i_mean = 0., out_ratio_ycen_xcen_i_mean = 0.;

        TTree t_scan(k_axis_tree_names[i_axis], "100 档逐模式幅值/比值/形状与模板 SVD 扫描");
        t_scan.Branch("mode", &out_mode);
        t_scan.Branch("bin", &out_bin);
        t_scan.Branch("count", &out_count);
        t_scan.Branch("coord_center_mm", &out_coord_center);
        t_scan.Branch("coord_mean_mm", &out_coord_mean);
        t_scan.Branch("tpl_unit_i", &out_tpl_i);
        t_scan.Branch("tpl_unit_p", &out_tpl_p);
        t_scan.Branch("amp_rel", &out_amp_rel);
        t_scan.Branch("shape_diff", &out_shape_diff);
        t_scan.Branch("ortho_rel", &out_ortho_rel);
        t_scan.Branch("svd_c", out_svd_c, "svd_c[3]/D");
        t_scan.Branch("shape_svd_c", out_shape_svd_c, "shape_svd_c[3]/D");
        t_scan.Branch("unit_i_mean", &out_unit_i_mean);
        t_scan.Branch("unit_i_sd", &out_unit_i_sd);
        t_scan.Branch("unit_p_mean", &out_unit_p_mean);
        t_scan.Branch("unit_p_sd", &out_unit_p_sd);
        t_scan.Branch("p_over_i_mean", &out_p_over_i_mean);
        t_scan.Branch("p_over_i_sd", &out_p_over_i_sd);
        t_scan.Branch("t_peak_mean", &out_t_peak_mean);
        t_scan.Branch("t_peak_sd", &out_t_peak_sd);
        t_scan.Branch("t_mean_mean", &out_t_mean_mean);
        t_scan.Branch("t_mean_sd", &out_t_mean_sd);
        t_scan.Branch("t_rms_mean", &out_t_rms_mean);
        t_scan.Branch("t_rms_sd", &out_t_rms_sd);
        t_scan.Branch("early_frac_mean", &out_early_frac_mean);
        t_scan.Branch("early_frac_sd", &out_early_frac_sd);
        t_scan.Branch("tail_frac_mean", &out_tail_frac_mean);
        t_scan.Branch("tail_frac_sd", &out_tail_frac_sd);
        t_scan.Branch("asym_i_mean", &out_asym_i_mean);
        t_scan.Branch("asym_i_sd", &out_asym_i_sd);
        t_scan.Branch("asym_p_mean", &out_asym_p_mean);
        t_scan.Branch("asym_p_sd", &out_asym_p_sd);
        t_scan.Branch("sharing_i_mean", &out_sharing_i_mean);
        t_scan.Branch("sharing_i_sd", &out_sharing_i_sd);
        t_scan.Branch("sharing_p_mean", &out_sharing_p_mean);
        t_scan.Branch("sharing_p_sd", &out_sharing_p_sd);
        t_scan.Branch("eta_i_mean", &out_eta_i_mean);
        t_scan.Branch("eta_i_sd", &out_eta_i_sd);
        t_scan.Branch("eta_p_mean", &out_eta_p_mean);
        t_scan.Branch("eta_p_sd", &out_eta_p_sd);
        t_scan.Branch("left_to_center_i_mean", &out_left_to_center_i_mean);
        t_scan.Branch("right_to_center_i_mean", &out_right_to_center_i_mean);
        t_scan.Branch("strip_unit_i_mean", out_strip_unit_i_mean, "strip_unit_i_mean[3]/D");
        t_scan.Branch("ratio_xbet_xcen_i_mean", &out_ratio_xbet_xcen_i_mean);
        t_scan.Branch("ratio_ycen_xcen_i_mean", &out_ratio_ycen_xcen_i_mean);

        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            for (int i_bin = 0; i_bin < n_bins_1d; ++i_bin) {
                const auto& bin_acc = arr_bins[i_mode][i_bin];
                out_mode = i_mode;
                out_bin = i_bin;
                out_count = bin_acc.count;
                out_coord_center = coord_min + (i_bin + 0.5) * coord_step;
                out_coord_mean = bin_acc.count > 0 ? (bin_acc.sum_coord / bin_acc.count) : out_coord_center;
                out_tpl_i = arr_bin_tpl_i[i_mode][i_bin];
                out_tpl_p = arr_bin_tpl_p[i_mode][i_bin];
                out_amp_rel = arr_bin_amp_rel[i_mode][i_bin];
                out_shape_diff = arr_bin_shape_diff[i_mode][i_bin];
                out_ortho_rel = arr_bin_ortho_rel[i_mode][i_bin];
                for (int i_comp = 0; i_comp < 3; ++i_comp) {
                    out_svd_c[i_comp] = arr_svd_coeff[i_mode][i_bin][i_comp];
                    out_shape_svd_c[i_comp] = arr_shape_svd_coeff[i_mode][i_bin][i_comp];
                }
                out_unit_i_mean = bin_acc.unit_integral.mean();
                out_unit_i_sd = bin_acc.unit_integral.sd();
                out_unit_p_mean = bin_acc.unit_peak.mean();
                out_unit_p_sd = bin_acc.unit_peak.sd();
                out_p_over_i_mean = bin_acc.p_over_i.mean();
                out_p_over_i_sd = bin_acc.p_over_i.sd();
                out_t_peak_mean = bin_acc.t_peak.mean();
                out_t_peak_sd = bin_acc.t_peak.sd();
                out_t_mean_mean = bin_acc.t_mean.mean();
                out_t_mean_sd = bin_acc.t_mean.sd();
                out_t_rms_mean = bin_acc.t_rms.mean();
                out_t_rms_sd = bin_acc.t_rms.sd();
                out_early_frac_mean = bin_acc.early_frac.mean();
                out_early_frac_sd = bin_acc.early_frac.sd();
                out_tail_frac_mean = bin_acc.tail_frac.mean();
                out_tail_frac_sd = bin_acc.tail_frac.sd();
                out_asym_i_mean = bin_acc.asym_i.mean();
                out_asym_i_sd = bin_acc.asym_i.sd();
                out_asym_p_mean = bin_acc.asym_p.mean();
                out_asym_p_sd = bin_acc.asym_p.sd();
                out_sharing_i_mean = bin_acc.sharing_i.mean();
                out_sharing_i_sd = bin_acc.sharing_i.sd();
                out_sharing_p_mean = bin_acc.sharing_p.mean();
                out_sharing_p_sd = bin_acc.sharing_p.sd();
                out_eta_i_mean = bin_acc.eta_i.mean();
                out_eta_i_sd = bin_acc.eta_i.sd();
                out_eta_p_mean = bin_acc.eta_p.mean();
                out_eta_p_sd = bin_acc.eta_p.sd();
                out_left_to_center_i_mean = bin_acc.left_to_center_i.mean();
                out_right_to_center_i_mean = bin_acc.right_to_center_i.mean();
                for (int i_strip = 0; i_strip < kMaxStrips; ++i_strip)
                    out_strip_unit_i_mean[i_strip] = bin_acc.strip_unit_integral[i_strip].mean();
                out_ratio_xbet_xcen_i_mean = bin_acc.ratio_xbet_xcen_i.mean();
                out_ratio_ycen_xcen_i_mean = bin_acc.ratio_ycen_xcen_i.mean();
                t_scan.Fill();
            }
        }
        t_scan.Write();
    }

    // 写入 SVD 汇总树
    {
        dir_data->cd();
        int out_axis = 0, out_mode = 0;
        double out_amp_var_frac = 0., out_ortho_var_frac = 0.;
        double out_svd_cum_frac[3]{}, out_shape_svd_cum_frac[3]{};
        TTree t_svd_summary("svd_summary", "100 档模板偏差的幅度/形状分解与 SVD 累计方差占比");
        t_svd_summary.Branch("axis", &out_axis);
        t_svd_summary.Branch("mode", &out_mode);
        t_svd_summary.Branch("amp_var_frac", &out_amp_var_frac);
        t_svd_summary.Branch("ortho_var_frac", &out_ortho_var_frac);
        t_svd_summary.Branch("svd_cum_frac", out_svd_cum_frac, "svd_cum_frac[3]/D");
        t_svd_summary.Branch("shape_svd_cum_frac", out_shape_svd_cum_frac, "shape_svd_cum_frac[3]/D");
        for (int i_axis = 0; i_axis < 2; ++i_axis) {
            for (int i_mode = 0; i_mode < kModes; ++i_mode) {
                out_axis = i_axis;
                out_mode = i_mode;
                out_amp_var_frac = arr_axis_result[i_axis].amp_var_frac[i_mode];
                out_ortho_var_frac = arr_axis_result[i_axis].ortho_var_frac[i_mode];
                for (int i_comp = 0; i_comp < 3; ++i_comp) {
                    out_svd_cum_frac[i_comp] = arr_axis_result[i_axis].svd_cum_frac[i_mode][i_comp];
                    out_shape_svd_cum_frac[i_comp] = arr_axis_result[i_axis].shape_svd_cum_frac[i_mode][i_comp];
                }
                t_svd_summary.Fill();
            }
        }
        t_svd_summary.Write();
    }

    // ===== 5. 10x10 2D 网格与 X/Y/交互方差分解（ANOVA） =====
    {
        constexpr int kGrid = 10;
        struct Cell2D {
            Long64_t count = 0;
            double sum_ne = 0.;
            double sum_wave[kSamples]{};
            RunningStat sharing_i, asym_i, p_over_i, t_mean, early_frac;
        };
        Cell2D arr_grid[kModes][kGrid][kGrid];
        for (const auto& p_event : vec_events) {
            const int i_region_x = std::clamp(p_event.region_x, 0, kGrid - 1);
            const int i_region_y = std::clamp(p_event.region_y, 0, kGrid - 1);
            for (int i_mode = 0; i_mode < kModes; ++i_mode) {
                auto& cell = arr_grid[i_mode][i_region_x][i_region_y];
                cell.count++;
                cell.sum_ne += p_event.ne;
                for (int i_t = 0; i_t < kSamples; ++i_t)
                    cell.sum_wave[i_t] += p_event.waveform[i_mode][i_t];
                if (p_event.valid_ratio[i_mode]) {
                    cell.sharing_i.add(p_event.sharing_i[i_mode]);
                    cell.asym_i.add(p_event.asym_i[i_mode]);
                }
                cell.p_over_i.add(p_event.p_over_i[i_mode]);
                cell.t_mean.add(p_event.t_mean[i_mode]);
                cell.early_frac.add(p_event.early_frac[i_mode]);
            }
        }

        dir_data->cd();
        int out_mode = 0, out_region_x = 0, out_region_y = 0;
        Long64_t out_count = 0;
        double out_x_center = 0., out_y_center = 0., out_amp_rel = 0., out_shape_diff = 0.;
        double out_sharing_i = 0., out_asym_i = 0., out_p_over_i = 0., out_t_mean = 0., out_early_frac = 0.;
        TTree t_grid("grid_2d", "10x10 二维 (x0, y0) 格幅值与形状特征");
        t_grid.Branch("mode", &out_mode);
        t_grid.Branch("ix", &out_region_x);
        t_grid.Branch("iy", &out_region_y);
        t_grid.Branch("x_center_mm", &out_x_center);
        t_grid.Branch("y_center_mm", &out_y_center);
        t_grid.Branch("count", &out_count);
        t_grid.Branch("amp_rel", &out_amp_rel);
        t_grid.Branch("shape_diff", &out_shape_diff);
        t_grid.Branch("sharing_i", &out_sharing_i);
        t_grid.Branch("asym_i", &out_asym_i);
        t_grid.Branch("p_over_i", &out_p_over_i);
        t_grid.Branch("t_mean_ns", &out_t_mean);
        t_grid.Branch("early_frac", &out_early_frac);

        double arr_amp_2d[kModes][kGrid][kGrid]{};
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            for (int i_region_x = 0; i_region_x < kGrid; ++i_region_x) {
                for (int i_region_y = 0; i_region_y < kGrid; ++i_region_y) {
                    const auto& cell = arr_grid[i_mode][i_region_x][i_region_y];
                    out_mode = i_mode;
                    out_region_x = i_region_x;
                    out_region_y = i_region_y;
                    out_x_center = xmin + (i_region_x + 0.5) * (xmax - xmin) / kGrid;
                    out_y_center = ymin + (i_region_y + 0.5) * (ymax - ymin) / kGrid;
                    out_count = cell.count;
                    double sum_integral = 0., shape_diff_sq = 0.;
                    double arr_tpl[kSamples]{};
                    if (cell.sum_ne > 0.) {
                        for (int i_t = 1; i_t < kSamples; ++i_t) {
                            arr_tpl[i_t] = cell.sum_wave[i_t] / cell.sum_ne;
                            sum_integral += arr_tpl[i_t];
                        }
                    }
                    const double bin_tpl_i = sum_integral * kSampleDt;
                    out_amp_rel = (std::abs(arr_global_tpl_i[i_mode]) > kTiny) ? (bin_tpl_i / arr_global_tpl_i[i_mode] - 1.0) : 0.;
                    arr_amp_2d[i_mode][i_region_x][i_region_y] = out_amp_rel;
                    for (int i_t = 1; i_t < kSamples; ++i_t) {
                        const double shape_sample = (std::abs(bin_tpl_i) > kTiny) ? (arr_tpl[i_t] / bin_tpl_i) : 0.;
                        const double shape_dev = shape_sample - arr_global_shape[i_mode](i_t);
                        shape_diff_sq += shape_dev * shape_dev;
                    }
                    out_shape_diff = (arr_global_shape_norm[i_mode] > kTiny) ? (std::sqrt(shape_diff_sq) / arr_global_shape_norm[i_mode]) : 0.;
                    out_sharing_i = cell.sharing_i.mean();
                    out_asym_i = cell.asym_i.mean();
                    out_p_over_i = cell.p_over_i.mean();
                    out_t_mean = cell.t_mean.mean();
                    out_early_frac = cell.early_frac.mean();
                    t_grid.Fill();
                }
            }
        }
        t_grid.Write();

        // 二维 ANOVA：分解 amp_rel 的总方差为 X 边际、Y 边际与 X*Y 交互
        int anova_mode = 0;
        double amp_var_total = 0., amp_frac_x = 0., amp_frac_y = 0., amp_frac_xy = 0.;
        TTree t_anova("anova_2d", "10x10 网格 amp_rel 方差的 X / Y / X*Y 交互分解");
        t_anova.Branch("mode", &anova_mode);
        t_anova.Branch("amp_var_total", &amp_var_total);
        t_anova.Branch("amp_frac_x", &amp_frac_x);
        t_anova.Branch("amp_frac_y", &amp_frac_y);
        t_anova.Branch("amp_frac_xy", &amp_frac_xy);
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            double grand_mean = 0.;
            double vec_mean_x[kGrid]{}, vec_mean_y[kGrid]{};
            for (int i_region_x = 0; i_region_x < kGrid; ++i_region_x) {
                for (int i_region_y = 0; i_region_y < kGrid; ++i_region_y) {
                    grand_mean += arr_amp_2d[i_mode][i_region_x][i_region_y];
                    vec_mean_x[i_region_x] += arr_amp_2d[i_mode][i_region_x][i_region_y];
                    vec_mean_y[i_region_y] += arr_amp_2d[i_mode][i_region_x][i_region_y];
                }
            }
            grand_mean /= (kGrid * kGrid);
            for (int i_grid = 0; i_grid < kGrid; ++i_grid) {
                vec_mean_x[i_grid] /= kGrid;
                vec_mean_y[i_grid] /= kGrid;
            }
            double ss_total = 0., ss_x = 0., ss_y = 0., ss_xy = 0.;
            for (int i_region_x = 0; i_region_x < kGrid; ++i_region_x) {
                for (int i_region_y = 0; i_region_y < kGrid; ++i_region_y) {
                    const double value = arr_amp_2d[i_mode][i_region_x][i_region_y];
                    ss_total += (value - grand_mean) * (value - grand_mean);
                    ss_x += (vec_mean_x[i_region_x] - grand_mean) * (vec_mean_x[i_region_x] - grand_mean);
                    ss_y += (vec_mean_y[i_region_y] - grand_mean) * (vec_mean_y[i_region_y] - grand_mean);
                    const double interaction = value - vec_mean_x[i_region_x] - vec_mean_y[i_region_y] + grand_mean;
                    ss_xy += interaction * interaction;
                }
            }
            anova_mode = i_mode;
            amp_var_total = ss_total / (kGrid * kGrid);
            amp_frac_x = (ss_total > kTiny) ? (ss_x / ss_total) : 0.;
            amp_frac_y = (ss_total > kTiny) ? (ss_y / ss_total) : 0.;
            amp_frac_xy = (ss_total > kTiny) ? (ss_xy / ss_total) : 0.;
            t_anova.Fill();
        }
        t_anova.Write();
    }

    // ===== 6. GLS 拓展候选观测量对比（仅用 is_train==1 标定，is_train==0 独立验证） =====
    std::vector<const EventRecord*> vec_train_events, vec_val_events;
    for (const auto& p_event : vec_events) {
        if (p_event.is_train)
            vec_train_events.push_back(&p_event);
        else
            vec_val_events.push_back(&p_event);
    }

    // 仅用训练集计算全局模板与 Y-100 档第一 SVD 形状基（确保纯波形投影比无验证泄漏）
    TVectorD arr_train_global_tpl[kModes];
    TVectorD arr_train_svd_u1[kModes];
    TVectorD arr_train_svd_u2[kModes];
    {
        double sum_ne_train = 0.;
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            arr_train_global_tpl[i_mode].ResizeTo(kSamples);
            arr_train_global_tpl[i_mode].Zero();
        }
        for (const auto* p_event : vec_train_events) {
            sum_ne_train += p_event->ne;
            for (int i_mode = 0; i_mode < kModes; ++i_mode)
                for (int i_t = 0; i_t < kSamples; ++i_t)
                    arr_train_global_tpl[i_mode](i_t) += p_event->waveform[i_mode][i_t];
        }
        for (int i_mode = 0; i_mode < kModes; ++i_mode)
            arr_train_global_tpl[i_mode] *= 1. / sum_ne_train;

        // 用训练集按 y0 分 20 档求 SVD 基（稳定且完全无验证泄漏）
        constexpr int kSvdBins = 20;
        const double step_y_svd = (ymax - ymin) / kSvdBins;
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            std::vector<double> vec_bin_ne(kSvdBins, 0.);
            std::vector<std::array<double, kSamples>> arr_bin_wave(kSvdBins);
            for (auto& vec_waveform : arr_bin_wave)
                vec_waveform.fill(0.);
            for (const auto* p_event : vec_train_events) {
                int i_bin = std::clamp(static_cast<int>(std::floor((p_event->y0 - ymin) / step_y_svd)), 0, kSvdBins - 1);
                vec_bin_ne[i_bin] += p_event->ne;
                for (int i_t = 0; i_t < kSamples; ++i_t)
                    arr_bin_wave[i_bin][i_t] += p_event->waveform[i_mode][i_t];
            }
            TMatrixD mat_D(kActiveSamples, kSvdBins);
            mat_D.Zero();
            for (int i_bin = 0; i_bin < kSvdBins; ++i_bin) {
                if (vec_bin_ne[i_bin] <= 0.)
                    continue;
                for (int i_t = 1; i_t < kSamples; ++i_t)
                    mat_D(i_t - 1, i_bin) = arr_bin_wave[i_bin][i_t] / vec_bin_ne[i_bin] - arr_train_global_tpl[i_mode](i_t);
            }
            TDecompSVD svd_solver(mat_D);
            const TMatrixD mat_U = svd_solver.GetU();
            arr_train_svd_u1[i_mode].ResizeTo(kSamples);
            arr_train_svd_u2[i_mode].ResizeTo(kSamples);
            arr_train_svd_u1[i_mode].Zero();
            arr_train_svd_u2[i_mode].Zero();
            for (int i_t = 1; i_t < kSamples; ++i_t) {
                arr_train_svd_u1[i_mode](i_t) = mat_U(i_t - 1, 0);
                arr_train_svd_u2[i_mode](i_t) = mat_U(i_t - 1, 1);
            }
        }
    }

    auto wave_proj_ratio = [&](const EventRecord& event_row, int i_mode, int order) -> double {
        const TVectorD& vec_u = (order == 1) ? arr_train_svd_u1[i_mode] : arr_train_svd_u2[i_mode];
        double num_proj = 0., den_proj = 0.;
        for (int i_t = 1; i_t < kSamples; ++i_t) {
            num_proj += event_row.waveform[i_mode][i_t] * vec_u(i_t);
            den_proj += event_row.waveform[i_mode][i_t] * arr_train_global_tpl[i_mode](i_t);
        }
        return (std::abs(den_proj) > kTiny) ? (num_proj / den_proj) : 0.;
    };

    struct CandidateDef {
        std::string feature_name;
        int is_oracle = 0; // 1 表示使用真值坐标作为上界对照
        std::function<double(const EventRecord&)> extract;
    };

    std::vector<CandidateDef> vec_candidates = {
        {"global_baseline", 0, [](const EventRecord&) { return 0.; }},
        {"oracle_truth_y0", 1, [](const EventRecord& event_row) { return event_row.y0; }},
        {"oracle_truth_abs_dy", 1, [](const EventRecord& event_row) { return std::abs(event_row.y0 - 0.60); }},
        {"oracle_truth_x0", 1, [](const EventRecord& event_row) { return event_row.x0; }},
        // Y_center 空间比值（与 X/Y 同时读出）
        {"Y_center_sharing_i", 0, [](const EventRecord& event_row) { return event_row.sharing_i[2]; }},
        {"Y_center_sharing_p", 0, [](const EventRecord& event_row) { return event_row.sharing_p[2]; }},
        {"Y_center_nbr_over_c", 0, [](const EventRecord& event_row) { return event_row.left_to_center_i[2] + event_row.right_to_center_i[2]; }},
        {"Y_center_asym_i", 0, [](const EventRecord& event_row) { return event_row.asym_i[2]; }},
        {"Y_center_abs_asym_i", 0, [](const EventRecord& event_row) { return std::abs(event_row.asym_i[2]); }},
        // X_center 自身单波形形状特征（无需邻条、无需 Y 读出！）
        {"X_center_p_over_i", 0, [](const EventRecord& event_row) { return event_row.p_over_i[0]; }},
        {"X_center_t_mean", 0, [](const EventRecord& event_row) { return event_row.t_mean[0]; }},
        {"X_center_t_peak", 0, [](const EventRecord& event_row) { return event_row.t_peak[0]; }},
        {"X_center_early_frac", 0, [](const EventRecord& event_row) { return event_row.early_frac[0]; }},
        {"X_center_tail_frac", 0, [](const EventRecord& event_row) { return event_row.tail_frac[0]; }},
        {"X_center_svd_proj1", 0, [&](const EventRecord& event_row) { return wave_proj_ratio(event_row, 0, 1); }},
        {"X_center_svd_proj2", 0, [&](const EventRecord& event_row) { return wave_proj_ratio(event_row, 0, 2); }},
        // X_center / X_between 条共享特征
        {"X_center_sharing_i", 0, [](const EventRecord& event_row) { return event_row.sharing_i[0]; }},
        {"X_between_eta_i", 0, [](const EventRecord& event_row) { return event_row.eta_i[1]; }},
        // Y_center 自身单波形形状特征
        {"Y_center_p_over_i", 0, [](const EventRecord& event_row) { return event_row.p_over_i[2]; }},
        {"Y_center_t_mean", 0, [](const EventRecord& event_row) { return event_row.t_mean[2]; }},
        {"Y_center_early_frac", 0, [](const EventRecord& event_row) { return event_row.early_frac[2]; }},
        {"Y_center_svd_proj1", 0, [&](const EventRecord& event_row) { return wave_proj_ratio(event_row, 2, 1); }},
        // 跨模式比值（实际物理事例中 X 与 Y 同时读出）
        {"cross_Y_over_X_i", 0, [](const EventRecord& event_row) { return event_row.ratio_ycen_xcen_i; }},
        {"cross_Y_over_X_p", 0, [](const EventRecord& event_row) { return event_row.ratio_ycen_xcen_p; }}
    };

    // 预计算各模式全局 GLS 基线
    SimpleGlsModel arr_global_model[kModes];
    for (int i_mode = 0; i_mode < kModes; ++i_mode)
        arr_global_model[i_mode] = fit_gls_subset(vec_train_events, i_mode);

    std::vector<double> vec_val_x0, vec_val_y0, vec_val_abs_dy;
    vec_val_x0.reserve(vec_val_events.size());
    vec_val_y0.reserve(vec_val_events.size());
    vec_val_abs_dy.reserve(vec_val_events.size());
    for (const auto* p_event : vec_val_events) {
        vec_val_x0.push_back(p_event->x0);
        vec_val_y0.push_back(p_event->y0);
        vec_val_abs_dy.push_back(std::abs(p_event->y0 - 0.60));
    }

    dir_data->cd();
    std::string feature_name;
    int is_oracle = 0;
    double corr_x0 = 0., corr_y0 = 0., corr_abs_dy = 0.;
    double snr_x100 = 0., snr_y100 = 0.;
    double vec_gls_val_rmse[kModes]{};
    double vec_gls_val_bias[kModes]{};
    TTree t_ranking("gls_feature_ranking", "GLS 拓展候选观测量相关性、信噪比与 10 档独立验证 RMSE 排序");
    t_ranking.Branch("feature_name", &feature_name);
    t_ranking.Branch("is_oracle", &is_oracle);
    t_ranking.Branch("corr_x0", &corr_x0);
    t_ranking.Branch("corr_y0", &corr_y0);
    t_ranking.Branch("corr_abs_dy", &corr_abs_dy);
    t_ranking.Branch("snr_x100", &snr_x100);
    t_ranking.Branch("snr_y100", &snr_y100);
    t_ranking.Branch("gls_val_rmse", vec_gls_val_rmse, "gls_val_rmse[3]/D");
    t_ranking.Branch("gls_val_bias", vec_gls_val_bias, "gls_val_bias[3]/D");

    std::cout << "\n===== GLS 拓展候选观测量对照（独立验证 " << vec_val_events.size()
              << " 事例，分 " << n_gls_bins << " 档，RMSE 单位：电子）=====\n";
    std::cout << std::left << std::setw(24) << "Feature"
              << std::right << std::setw(8) << "|r_y|"
              << std::setw(8) << "|r_|dy||"
              << std::setw(8) << "SNR_y"
              << std::setw(10) << "X_cen"
              << std::setw(10) << "X_bet"
              << std::setw(10) << "Y_cen" << "\n";

    for (const auto& candidate : vec_candidates) {
        feature_name = candidate.feature_name;
        is_oracle = candidate.is_oracle;

        std::vector<double> vec_val_feature;
        vec_val_feature.reserve(vec_val_events.size());
        for (const auto* p_event : vec_val_events)
            vec_val_feature.push_back(candidate.extract(*p_event));

        corr_x0 = compute_pearson(vec_val_feature, vec_val_x0);
        corr_y0 = compute_pearson(vec_val_feature, vec_val_y0);
        corr_abs_dy = compute_pearson(vec_val_feature, vec_val_abs_dy);

        // 计算 100 档间标准差 / 档内均方根标准差（SNR）
        auto ComputeAxisSnr = [&](int i_axis) -> double {
            const double coord_min = (i_axis == 0) ? xmin : ymin;
            const double coord_step = (i_axis == 0) ? step_x : step_y;
            std::vector<RunningStat> vec_bin_stats(n_bins_1d);
            for (std::size_t i_event = 0; i_event < vec_val_events.size(); ++i_event) {
                const double coord = (i_axis == 0) ? vec_val_events[i_event]->x0 : vec_val_events[i_event]->y0;
                const int i_bin = std::clamp(static_cast<int>(std::floor((coord - coord_min) / coord_step)), 0, n_bins_1d - 1);
                vec_bin_stats[i_bin].add(vec_val_feature[i_event]);
            }
            RunningStat between_stat;
            double within_var_sum = 0.;
            int n_valid = 0;
            for (int i_bin = 0; i_bin < n_bins_1d; ++i_bin) {
                if (vec_bin_stats[i_bin].n_points > 1) {
                    between_stat.add(vec_bin_stats[i_bin].mean());
                    within_var_sum += vec_bin_stats[i_bin].sd() * vec_bin_stats[i_bin].sd();
                    ++n_valid;
                }
            }
            const double within_rms = (n_valid > 0) ? std::sqrt(within_var_sum / n_valid) : 0.;
            return (within_rms > kTiny) ? (between_stat.sd() / within_rms) : 0.;
        };
        snr_x100 = ComputeAxisSnr(0);
        snr_y100 = ComputeAxisSnr(1);

        // 在训练集上做 nGlsBins 等频分箱并分别标定各模式 GLS，在验证集上评分
        if (candidate.feature_name == "global_baseline") {
            for (int i_mode = 0; i_mode < kModes; ++i_mode) {
                double sum_res = 0., sum_res2 = 0.;
                for (const auto* p_event : vec_val_events) {
                    const double residual = eval_gls_charge(arr_global_model[i_mode], p_event->waveform[i_mode]) - p_event->ne;
                    sum_res += residual;
                    sum_res2 += residual * residual;
                }
                vec_gls_val_bias[i_mode] = sum_res / vec_val_events.size();
                vec_gls_val_rmse[i_mode] = std::sqrt(sum_res2 / vec_val_events.size());
            }
        } else {
            std::vector<double> vec_train_feature;
            vec_train_feature.reserve(vec_train_events.size());
            for (const auto* p_event : vec_train_events)
                vec_train_feature.push_back(candidate.extract(*p_event));
            std::vector<double> vec_sorted = vec_train_feature;
            std::sort(vec_sorted.begin(), vec_sorted.end());
            std::vector<double> vec_edges(n_gls_bins - 1);
            for (int i_bin = 1; i_bin < n_gls_bins; ++i_bin) {
                const std::size_t i_edge = (vec_sorted.size() * i_bin) / n_gls_bins;
                vec_edges[i_bin - 1] = vec_sorted[std::min(i_edge, vec_sorted.size() - 1)];
            }
            std::vector<std::vector<const EventRecord*>> vec_binned_train(n_gls_bins);
            for (std::size_t i_event = 0; i_event < vec_train_events.size(); ++i_event) {
                int i_bin = 0;
                while (i_bin < static_cast<int>(vec_edges.size()) && !(vec_train_feature[i_event] < vec_edges[i_bin]))
                    ++i_bin;
                vec_binned_train[i_bin].push_back(vec_train_events[i_event]);
            }

            for (int i_mode = 0; i_mode < kModes; ++i_mode) {
                std::vector<SimpleGlsModel> vec_bin_models(n_gls_bins);
                for (int i_bin = 0; i_bin < n_gls_bins; ++i_bin) {
                    vec_bin_models[i_bin] = fit_gls_subset(vec_binned_train[i_bin], i_mode);
                    if (!vec_bin_models[i_bin].is_valid)
                        vec_bin_models[i_bin] = arr_global_model[i_mode];
                }
                double sum_res = 0., sum_res2 = 0.;
                for (std::size_t i_event = 0; i_event < vec_val_events.size(); ++i_event) {
                    int i_bin = 0;
                    const double feature_value = vec_val_feature[i_event];
                    while (i_bin < static_cast<int>(vec_edges.size()) && !(feature_value < vec_edges[i_bin]))
                        ++i_bin;
                    const double residual = eval_gls_charge(vec_bin_models[i_bin], vec_val_events[i_event]->waveform[i_mode]) - vec_val_events[i_event]->ne;
                    sum_res += residual;
                    sum_res2 += residual * residual;
                }
                vec_gls_val_bias[i_mode] = sum_res / vec_val_events.size();
                vec_gls_val_rmse[i_mode] = std::sqrt(sum_res2 / vec_val_events.size());
            }
        }
        t_ranking.Fill();
        std::cout << std::left << std::setw(24) << feature_name
                  << std::right << std::fixed << std::setprecision(3)
                  << std::setw(8) << std::abs(corr_y0)
                  << std::setw(8) << std::abs(corr_abs_dy)
                  << std::setw(8) << snr_y100
                  << std::setprecision(2)
                  << std::setw(10) << vec_gls_val_rmse[0]
                  << std::setw(10) << vec_gls_val_rmse[1]
                  << std::setw(10) << vec_gls_val_rmse[2] << "\n";
    }
    t_ranking.Write();

    // 打印 SVD 汇总
    std::cout << "\n===== 100 档模板偏差 SVD 汇总（幅度占比 vs 正交形状占比 / K=1,2,3 累计方差）=====\n";
    const char* k_mode_labels[kModes] = {"X_center", "X_between", "Y_center"};
    const char* k_axis_labels[2] = {"X(100bin)", "Y(100bin)"};
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            std::cout << std::left << std::setw(11) << k_axis_labels[i_axis]
                      << std::setw(11) << k_mode_labels[i_mode]
                      << " amp=" << std::fixed << std::setprecision(2) << 100. * arr_axis_result[i_axis].amp_var_frac[i_mode] << "%"
                      << " ortho=" << 100. * arr_axis_result[i_axis].ortho_var_frac[i_mode] << "%"
                      << " | SVD K1/2/3=" << 100. * arr_axis_result[i_axis].svd_cum_frac[i_mode][0] << "%/"
                      << 100. * arr_axis_result[i_axis].svd_cum_frac[i_mode][1] << "%/"
                      << 100. * arr_axis_result[i_axis].svd_cum_frac[i_mode][2] << "%"
                      << " | PureShape K1/2/3=" << 100. * arr_axis_result[i_axis].shape_svd_cum_frac[i_mode][0] << "%/"
                      << 100. * arr_axis_result[i_axis].shape_svd_cum_frac[i_mode][1] << "%/"
                      << 100. * arr_axis_result[i_axis].shape_svd_cum_frac[i_mode][2] << "%\n";
        }
    }

    dir_data->cd();
    named_status.SetTitle("success");
    named_status.Write("", TObject::kOverwrite);
    file_out.Close();
}
