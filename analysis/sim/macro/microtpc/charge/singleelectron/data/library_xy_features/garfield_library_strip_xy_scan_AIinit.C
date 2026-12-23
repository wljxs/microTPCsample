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
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr int kChannels = 8;
constexpr int kModes = 3;
constexpr int kSamples = 28;
constexpr int kActiveSamples = 27; // 25..675 ns
constexpr double kSampleDt = 25.0;
constexpr double kTiny = 1e-12;

constexpr const char* kChanNames[kChannels] = {
    "X_cen_L", "X_cen_C", "X_cen_R",
    "X_bet_L", "X_bet_R",
    "Y_cen_L", "Y_cen_C", "Y_cen_R"
};
constexpr int kChanMode[kChannels] = {0, 0, 0, 1, 1, 2, 2, 2};
constexpr int kModeCenterChan[kModes] = {1, 3, 6};
constexpr int kModeFirstChan[kModes] = {0, 3, 5};
constexpr int kModeNChans[kModes] = {3, 2, 3};

struct RunningStat {
    Long64_t n_points = 0;
    double mean_value = 0.;
    double sum_sq_dev = 0.;

    void add(double sample) {
        if (!std::isfinite(sample))
            return;
        ++n_points;
        const double diff = sample - mean_value;
        mean_value += diff / static_cast<double>(n_points);
        sum_sq_dev += diff * (sample - mean_value);
    }
    double mean() const { return n_points > 0 ? mean_value : 0.; }
    double sd() const { return n_points > 1 ? std::sqrt(std::max(0., sum_sq_dev / static_cast<double>(n_points - 1))) : 0.; }
};

struct StripEvent {
    Long64_t source_entry = -1;
    int is_train = 0;
    int region_x = 0;
    int region_y = 0;
    int ne = 0;
    double x0 = 0.;
    double y0 = 0.;
    double strip_i[kChannels]{};
    double strip_peak[kChannels]{};
    double bipolar_ratio[kChannels]{};
    double neg_frac[kChannels]{};
    double t_peak[kChannels]{};
    double t_mean[kChannels]{};
    double early_frac[kChannels]{};
    double tail_frac[kChannels]{};
    double frac_mode_i[kChannels]{};
    double frac_mode_p[kChannels]{};
    double ratio_to_center_i[kChannels]{};
    double ratio_to_center_p[kChannels]{};
    double waveform[kChannels][kSamples]{};
};

struct GenericGlsModel {
    int dim = 0;
    TVectorD vec_response;
    TVectorD vec_bias;
    TMatrixD mat_M;
    bool is_valid = false;

    void assign_from(const GenericGlsModel& other) {
        dim = other.dim;
        is_valid = other.is_valid;
        vec_response.ResizeTo(other.vec_response);
        vec_response = other.vec_response;
        vec_bias.ResizeTo(other.vec_bias);
        vec_bias = other.vec_bias;
        mat_M.ResizeTo(other.mat_M);
        mat_M = other.mat_M;
    }
};

// 通用维度单电荷 GLS 标定（支持 28D 单条/总波形，或 56D/84D 多条联合波形）
template <typename Extractor>
GenericGlsModel fit_generic_gls(const std::vector<const StripEvent*>& subset, int dim, Extractor&& extract) {
    GenericGlsModel model;
    model.dim = dim;
    if (static_cast<int>(subset.size()) < std::max(30, dim + 5))
        return model;
    model.vec_response.ResizeTo(dim);
    model.vec_response.Zero();
    double sum_ne = 0.;
    TVectorD buf(dim);
    for (const auto* p_event : subset) {
        extract(*p_event, buf);
        model.vec_response += buf;
        sum_ne += p_event->ne;
    }
    if (!(sum_ne > 0.))
        return model;
    model.vec_response *= 1. / sum_ne;

    model.vec_bias.ResizeTo(dim);
    model.vec_bias.Zero();
    std::vector<TVectorD> residuals;
    residuals.reserve(subset.size());
    for (const auto* p_event : subset) {
        extract(*p_event, buf);
        TVectorD vec_res = buf - static_cast<double>(p_event->ne) * model.vec_response;
        model.vec_bias += vec_res;
        residuals.push_back(std::move(vec_res));
    }
    model.vec_bias *= 1. / static_cast<double>(subset.size());

    TMatrixD Vwave(dim, dim);
    Vwave.Zero();
    for (const auto& vec_res : residuals) {
        TVectorD centered = vec_res - model.vec_bias;
        Vwave.Rank1Update(centered, 1.);
    }
    Vwave *= 1. / static_cast<double>(subset.size() - 1);

    TMatrixD A(dim, 1);
    TMatrixDColumn(A, 0) = model.vec_response;
    try {
        const auto solved = SimAnalysis::WhitenWithExactConstraints(A, Vwave);
        if (!std::isfinite(solved.C(0, 0)) || solved.C(0, 0) < 0.)
            return model;
        model.mat_M.ResizeTo(solved.M);
        model.mat_M = solved.M;
        model.is_valid = true;
    } catch (const std::exception& ex) {
        std::cerr << "[fit_generic_gls dim=" << dim << " n=" << subset.size() << "] " << ex.what() << "\n";
        model.is_valid = false;
    }
    return model;
}

double eval_generic_gls(const GenericGlsModel& model, const TVectorD& vec_y) {
    if (!model.is_valid || model.mat_M.GetNrows() < 1 || model.mat_M.GetNcols() != model.dim || model.vec_bias.GetNrows() != model.dim)
        return std::numeric_limits<double>::quiet_NaN();
    double charge_proj = 0.;
    for (int i_dim = 0; i_dim < model.dim; ++i_dim)
        charge_proj += model.mat_M(0, i_dim) * (vec_y(i_dim) - model.vec_bias(i_dim));
    return charge_proj;
}

} // namespace

// 对 8 路单条波形执行：
// 1. 沿 x0 和 y0 各 100 档单条幅值、双极性、比值、形状与单条模板 SVD 扫描；
// 2. 8 路单条各自的 10x10 二维网格与 X/Y/交互方差分解（ANOVA）；
// 3. 单条、逐条加和、多条联合（56D/84D）及 Y 共享分档多条联合 GLS 的独立验证对照。
void garfield_library_strip_xy_scan_AIinit(
    const char* prepared_file = "result/sim/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/xy_features/prepared_strip_features.root",
    const char* output_file = "result/sim/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/xy_features/strip_xy_100bin_summary.root",
    int n_bins_1d = 100,
    int n_gls_bins = 10) {
    // ===== 1. 读取 prepared_strip_features.root =====
    TFile file_in(prepared_file, "READ");
    if (file_in.IsZombie())
        throw std::runtime_error(std::string("无法打开准备文件：") + prepared_file);
    const auto* p_status = file_in.Get<TNamed>("data/solve_status");
    auto* t_input = file_in.Get<TTree>("data/strip_features");
    const auto* p_xmin = file_in.Get<TParameter<double>>("data/xmin_mm");
    const auto* p_xmax = file_in.Get<TParameter<double>>("data/xmax_mm");
    const auto* p_ymin = file_in.Get<TParameter<double>>("data/ymin_mm");
    const auto* p_ymax = file_in.Get<TParameter<double>>("data/ymax_mm");
    if (!p_status || TString(p_status->GetTitle()) != "success" || !t_input || !p_xmin || !p_xmax || !p_ymin || !p_ymax)
        throw std::runtime_error("准备文件缺少必要对象");

    const double xmin = p_xmin->GetVal(), xmax = p_xmax->GetVal();
    const double ymin = p_ymin->GetVal(), ymax = p_ymax->GetVal();
    const double step_x = (xmax - xmin) / n_bins_1d;
    const double step_y = (ymax - ymin) / n_bins_1d;

    StripEvent row;
    t_input->SetBranchAddress("source_entry", &row.source_entry);
    t_input->SetBranchAddress("is_train", &row.is_train);
    t_input->SetBranchAddress("region_x", &row.region_x);
    t_input->SetBranchAddress("region_y", &row.region_y);
    t_input->SetBranchAddress("ne", &row.ne);
    t_input->SetBranchAddress("x0_mm", &row.x0);
    t_input->SetBranchAddress("y0_mm", &row.y0);
    t_input->SetBranchAddress("strip_i", row.strip_i);
    t_input->SetBranchAddress("strip_peak", row.strip_peak);
    t_input->SetBranchAddress("bipolar_ratio", row.bipolar_ratio);
    t_input->SetBranchAddress("neg_frac", row.neg_frac);
    t_input->SetBranchAddress("t_peak_ns", row.t_peak);
    t_input->SetBranchAddress("t_mean_ns", row.t_mean);
    t_input->SetBranchAddress("early_frac", row.early_frac);
    t_input->SetBranchAddress("tail_frac", row.tail_frac);
    t_input->SetBranchAddress("frac_mode_i", row.frac_mode_i);
    t_input->SetBranchAddress("frac_mode_p", row.frac_mode_p);
    t_input->SetBranchAddress("ratio_to_center_i", row.ratio_to_center_i);
    t_input->SetBranchAddress("ratio_to_center_p", row.ratio_to_center_p);
    t_input->SetBranchAddress("strip_wave", row.waveform);

    std::vector<StripEvent> vec_events;
    vec_events.reserve(t_input->GetEntries());
    for (Long64_t i_entry = 0; i_entry < t_input->GetEntries(); ++i_entry) {
        if (t_input->GetEntry(i_entry) <= 0)
            throw std::runtime_error("读取单条特征树失败");
        vec_events.push_back(row);
    }
    file_in.Close();

    // ===== 2. 全局单条单位电子模板（L2 归一化形状，兼容双极性邻条） =====
    TVectorD arr_global_tpl[kChannels];
    TVectorD arr_global_unit_l2[kChannels];
    double arr_global_tpl_i[kChannels]{};
    double arr_global_tpl_norm[kChannels]{};
    double total_ne = 0.;
    for (int i_channel = 0; i_channel < kChannels; ++i_channel) {
        arr_global_tpl[i_channel].ResizeTo(kSamples);
        arr_global_tpl[i_channel].Zero();
        arr_global_unit_l2[i_channel].ResizeTo(kSamples);
        arr_global_unit_l2[i_channel].Zero();
    }
    for (const auto& p_event : vec_events) {
        total_ne += p_event.ne;
        for (int i_channel = 0; i_channel < kChannels; ++i_channel)
            for (int i_t = 0; i_t < kSamples; ++i_t)
                arr_global_tpl[i_channel](i_t) += p_event.waveform[i_channel][i_t];
    }
    for (int i_channel = 0; i_channel < kChannels; ++i_channel) {
        arr_global_tpl[i_channel] *= 1. / total_ne;
        double sum_integral = 0., norm_sq = 0.;
        for (int i_t = 1; i_t < kSamples; ++i_t) {
            sum_integral += arr_global_tpl[i_channel](i_t);
            norm_sq += arr_global_tpl[i_channel](i_t) * arr_global_tpl[i_channel](i_t);
        }
        arr_global_tpl_i[i_channel] = sum_integral * kSampleDt;
        arr_global_tpl_norm[i_channel] = std::sqrt(norm_sq);
        if (arr_global_tpl_norm[i_channel] > kTiny) {
            for (int i_t = 1; i_t < kSamples; ++i_t)
                arr_global_unit_l2[i_channel](i_t) = arr_global_tpl[i_channel](i_t) / arr_global_tpl_norm[i_channel];
        }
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
    TParameter<double>("xmin_mm", xmin).Write();
    TParameter<double>("xmax_mm", xmax).Write();
    TParameter<double>("ymin_mm", ymin).Write();
    TParameter<double>("ymax_mm", ymax).Write();
    for (int i_channel = 0; i_channel < kChannels; ++i_channel)
        arr_global_tpl[i_channel].Write(Form("global_strip_tpl_c%d", i_channel));

    // ===== 4. 沿 x0 和 y0 各做 100 档单条扫描与单条模板 SVD =====
    double arr_svd_amp_frac[2][kChannels]{};
    double arr_svd_ortho_frac[2][kChannels]{};
    double arr_svd_cum[2][kChannels][3]{};
    double arr_shape_svd_cum[2][kChannels][3]{};
    const char* k_axis_tree_names[2] = {"strip_scan_x", "strip_scan_y"};

    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        const double coord_min = (i_axis == 0) ? xmin : ymin;
        const double coord_step = (i_axis == 0) ? step_x : step_y;

        struct BinAcc {
            Long64_t count = 0;
            double sum_ne = 0.;
            double sum_coord = 0.;
            double sum_wave[kSamples]{};
            RunningStat bipolar_ratio, neg_frac, t_peak, t_mean, early_frac, tail_frac;
            RunningStat frac_mode_i, frac_mode_p, ratio_to_center_i, ratio_to_center_p;
        };
        std::vector<std::vector<BinAcc>> arr_bins(kChannels, std::vector<BinAcc>(n_bins_1d));
        for (const auto& p_event : vec_events) {
            const double coord = (i_axis == 0) ? p_event.x0 : p_event.y0;
            const int i_bin = std::clamp(static_cast<int>(std::floor((coord - coord_min) / coord_step)), 0, n_bins_1d - 1);
            for (int i_channel = 0; i_channel < kChannels; ++i_channel) {
                auto& bin_acc = arr_bins[i_channel][i_bin];
                bin_acc.count++;
                bin_acc.sum_ne += p_event.ne;
                bin_acc.sum_coord += coord;
                for (int i_t = 0; i_t < kSamples; ++i_t)
                    bin_acc.sum_wave[i_t] += p_event.waveform[i_channel][i_t];
                bin_acc.bipolar_ratio.add(p_event.bipolar_ratio[i_channel]);
                bin_acc.neg_frac.add(p_event.neg_frac[i_channel]);
                bin_acc.t_peak.add(p_event.t_peak[i_channel]);
                bin_acc.t_mean.add(p_event.t_mean[i_channel]);
                bin_acc.early_frac.add(p_event.early_frac[i_channel]);
                bin_acc.tail_frac.add(p_event.tail_frac[i_channel]);
                bin_acc.frac_mode_i.add(p_event.frac_mode_i[i_channel]);
                bin_acc.frac_mode_p.add(p_event.frac_mode_p[i_channel]);
                bin_acc.ratio_to_center_i.add(p_event.ratio_to_center_i[i_channel]);
                bin_acc.ratio_to_center_p.add(p_event.ratio_to_center_p[i_channel]);
            }
        }

        dir_data->cd();
        int out_channel = 0, out_mode = 0, out_bin = 0;
        Long64_t out_count = 0;
        double out_coord_center = 0., out_coord_mean = 0.;
        double out_tpl_i = 0., out_tpl_p = 0., out_tpl_min = 0., out_tpl_norm = 0.;
        double out_tpl_bipolar = 0., out_tpl_neg_frac = 0., out_tpl_p_over_i = 0., out_tpl_t_mean = 0.;
        double out_norm_rel = 0., out_shape_diff = 0., out_cos_to_global = 0., out_cos_to_center = 0.;
        double out_svd_c[3]{}, out_shape_svd_c[3]{};
        double out_frac_mode_i = 0., out_frac_mode_p = 0., out_ratio_to_center_i = 0., out_ratio_to_center_p = 0.;
        double out_bipolar_mean = 0., out_neg_frac_mean = 0., out_t_peak_mean = 0., out_t_mean_mean = 0., out_early_mean = 0., out_tail_mean = 0.;

        TTree t_scan(k_axis_tree_names[i_axis], "8 路单条 100 档幅值、双极性、比值、形状与模板 SVD 扫描");
        t_scan.Branch("channel", &out_channel);
        t_scan.Branch("mode", &out_mode);
        t_scan.Branch("bin", &out_bin);
        t_scan.Branch("count", &out_count);
        t_scan.Branch("coord_center_mm", &out_coord_center);
        t_scan.Branch("coord_mean_mm", &out_coord_mean);
        t_scan.Branch("tpl_unit_i", &out_tpl_i);
        t_scan.Branch("tpl_unit_p", &out_tpl_p);
        t_scan.Branch("tpl_unit_min", &out_tpl_min);
        t_scan.Branch("tpl_unit_norm", &out_tpl_norm);
        t_scan.Branch("tpl_bipolar", &out_tpl_bipolar);
        t_scan.Branch("tpl_neg_frac", &out_tpl_neg_frac);
        t_scan.Branch("tpl_p_over_i", &out_tpl_p_over_i);
        t_scan.Branch("tpl_t_mean", &out_tpl_t_mean);
        t_scan.Branch("norm_rel", &out_norm_rel);
        t_scan.Branch("shape_diff_l2", &out_shape_diff);
        t_scan.Branch("cos_to_global", &out_cos_to_global);
        t_scan.Branch("cos_to_center_strip", &out_cos_to_center);
        t_scan.Branch("svd_c", out_svd_c, "svd_c[3]/D");
        t_scan.Branch("shape_svd_c", out_shape_svd_c, "shape_svd_c[3]/D");
        t_scan.Branch("frac_mode_i_mean", &out_frac_mode_i);
        t_scan.Branch("frac_mode_p_mean", &out_frac_mode_p);
        t_scan.Branch("ratio_to_center_i_mean", &out_ratio_to_center_i);
        t_scan.Branch("ratio_to_center_p_mean", &out_ratio_to_center_p);
        t_scan.Branch("bipolar_mean", &out_bipolar_mean);
        t_scan.Branch("neg_frac_mean", &out_neg_frac_mean);
        t_scan.Branch("t_peak_mean", &out_t_peak_mean);
        t_scan.Branch("t_mean_mean", &out_t_mean_mean);
        t_scan.Branch("early_frac_mean", &out_early_mean);
        t_scan.Branch("tail_frac_mean", &out_tail_mean);

        for (int i_channel = 0; i_channel < kChannels; ++i_channel) {
            const int i_center = kModeCenterChan[kChanMode[i_channel]];
            TMatrixD mat_diff(kActiveSamples, n_bins_1d);
            TMatrixD mat_shape_diff(kActiveSamples, n_bins_1d);
            mat_diff.Zero();
            mat_shape_diff.Zero();

            std::vector<double> vec_bin_i(n_bins_1d), vec_bin_p(n_bins_1d), vec_bin_min(n_bins_1d), vec_bin_norm(n_bins_1d);
            std::vector<double> vec_bin_bipolar(n_bins_1d), vec_bin_neg_frac(n_bins_1d), vec_bin_p_over_i(n_bins_1d), vec_bin_t_mean(n_bins_1d);
            std::vector<double> vec_bin_norm_rel(n_bins_1d), vec_bin_shape_diff(n_bins_1d), vec_bin_cos_global(n_bins_1d), vec_bin_cos_center(n_bins_1d);
            double sum_total_sq = 0., sum_parallel_sq = 0., sum_ortho_sq = 0.;

            for (int i_bin = 0; i_bin < n_bins_1d; ++i_bin) {
                const auto& bin_acc = arr_bins[i_channel][i_bin];
                if (bin_acc.sum_ne <= 0.)
                    continue;
                double arr_tpl[kSamples]{};
                double sum_all = 0., sum_pos = 0., sum_neg = 0., sum_pos_t = 0., norm_sq = 0.;
                double max_val = -1e30, min_val = 1e30;
                for (int i_t = 1; i_t < kSamples; ++i_t) {
                    const double value = bin_acc.sum_wave[i_t] / bin_acc.sum_ne;
                    arr_tpl[i_t] = value;
                    sum_all += value;
                    norm_sq += value * value;
                    if (value > 0.) {
                        sum_pos += value;
                        sum_pos_t += value * (i_t * kSampleDt);
                    } else {
                        sum_neg += -value;
                    }
                    max_val = std::max(max_val, value);
                    min_val = std::min(min_val, value);
                }
                vec_bin_i[i_bin] = sum_all * kSampleDt;
                vec_bin_p[i_bin] = max_val;
                vec_bin_min[i_bin] = min_val;
                vec_bin_norm[i_bin] = std::sqrt(norm_sq);
                vec_bin_bipolar[i_bin] = (max_val > kTiny) ? ((min_val < 0. ? -min_val : 0.) / max_val) : 0.;
                vec_bin_neg_frac[i_bin] = (sum_pos + sum_neg > kTiny) ? (sum_neg / (sum_pos + sum_neg)) : 0.;
                vec_bin_p_over_i[i_bin] = (std::abs(vec_bin_i[i_bin]) > kTiny) ? (max_val / vec_bin_i[i_bin]) : 0.;
                vec_bin_t_mean[i_bin] = (sum_pos > kTiny) ? (sum_pos_t / sum_pos) : 0.;
                vec_bin_norm_rel[i_bin] = (arr_global_tpl_norm[i_channel] > kTiny) ? (vec_bin_norm[i_bin] / arr_global_tpl_norm[i_channel] - 1.0) : 0.;

                double dot_global = 0., diff_sq = 0., shape_diff_sq = 0., cos_global = 0., cos_center = 0.;
                for (int i_t = 1; i_t < kSamples; ++i_t) {
                    const double diff = arr_tpl[i_t] - arr_global_tpl[i_channel](i_t);
                    mat_diff(i_t - 1, i_bin) = diff;
                    dot_global += diff * arr_global_tpl[i_channel](i_t);
                    diff_sq += diff * diff;

                    const double unit_sample = (vec_bin_norm[i_bin] > kTiny) ? (arr_tpl[i_t] / vec_bin_norm[i_bin]) : 0.;
                    const double shape_dev = unit_sample - arr_global_unit_l2[i_channel](i_t);
                    mat_shape_diff(i_t - 1, i_bin) = shape_dev;
                    shape_diff_sq += shape_dev * shape_dev;
                    cos_global += unit_sample * arr_global_unit_l2[i_channel](i_t);
                    cos_center += unit_sample * arr_global_unit_l2[i_center](i_t);
                }
                const double parallel_amp = (arr_global_tpl_norm[i_channel] > kTiny) ? (dot_global / arr_global_tpl_norm[i_channel]) : 0.;
                const double ortho_sq = std::max(0., diff_sq - parallel_amp * parallel_amp);
                sum_total_sq += diff_sq;
                sum_parallel_sq += parallel_amp * parallel_amp;
                sum_ortho_sq += ortho_sq;
                vec_bin_shape_diff[i_bin] = std::sqrt(shape_diff_sq);
                vec_bin_cos_global[i_bin] = cos_global;
                vec_bin_cos_center[i_bin] = cos_center;
            }
            arr_svd_amp_frac[i_axis][i_channel] = (sum_total_sq > kTiny) ? (sum_parallel_sq / sum_total_sq) : 0.;
            arr_svd_ortho_frac[i_axis][i_channel] = (sum_total_sq > kTiny) ? (sum_ortho_sq / sum_total_sq) : 0.;

            auto run_svd = [&](const TMatrixD& mat_input, double vec_cum_out[3], std::vector<std::array<double, 3>>& vec_coeff_out) {
                TMatrixD mat_transposed(TMatrixD::kTransposed, mat_input);
                TDecompSVD svd_solver(mat_transposed);
                const TMatrixD mat_V = svd_solver.GetV();
                const TVectorD vec_sigma = svd_solver.GetSig();
                double total_sq = 0.;
                for (int i_sigma = 0; i_sigma < vec_sigma.GetNrows(); ++i_sigma)
                    total_sq += vec_sigma(i_sigma) * vec_sigma(i_sigma);
                double cum_var = 0.;
                for (int i_comp = 0; i_comp < 3; ++i_comp) {
                    if (i_comp < vec_sigma.GetNrows())
                        cum_var += vec_sigma(i_comp) * vec_sigma(i_comp);
                    vec_cum_out[i_comp] = (total_sq > kTiny) ? (cum_var / total_sq) : 0.;
                }
                vec_coeff_out.assign(n_bins_1d, {0., 0., 0.});
                for (int i_bin = 0; i_bin < n_bins_1d; ++i_bin) {
                    for (int i_comp = 0; i_comp < 3; ++i_comp) {
                        double value = 0.;
                        for (int i_t = 0; i_t < kActiveSamples; ++i_t)
                            value += mat_input(i_t, i_bin) * ((i_comp < mat_V.GetNcols()) ? mat_V(i_t, i_comp) : 0.);
                        vec_coeff_out[i_bin][i_comp] = value;
                    }
                }
            };
            std::vector<std::array<double, 3>> vec_coeff_full, vec_coeff_shape;
            run_svd(mat_diff, arr_svd_cum[i_axis][i_channel], vec_coeff_full);
            run_svd(mat_shape_diff, arr_shape_svd_cum[i_axis][i_channel], vec_coeff_shape);

            for (int i_bin = 0; i_bin < n_bins_1d; ++i_bin) {
                const auto& bin_acc = arr_bins[i_channel][i_bin];
                out_channel = i_channel;
                out_mode = kChanMode[i_channel];
                out_bin = i_bin;
                out_count = bin_acc.count;
                out_coord_center = coord_min + (i_bin + 0.5) * coord_step;
                out_coord_mean = bin_acc.count > 0 ? (bin_acc.sum_coord / bin_acc.count) : out_coord_center;
                out_tpl_i = vec_bin_i[i_bin];
                out_tpl_p = vec_bin_p[i_bin];
                out_tpl_min = vec_bin_min[i_bin];
                out_tpl_norm = vec_bin_norm[i_bin];
                out_tpl_bipolar = vec_bin_bipolar[i_bin];
                out_tpl_neg_frac = vec_bin_neg_frac[i_bin];
                out_tpl_p_over_i = vec_bin_p_over_i[i_bin];
                out_tpl_t_mean = vec_bin_t_mean[i_bin];
                out_norm_rel = vec_bin_norm_rel[i_bin];
                out_shape_diff = vec_bin_shape_diff[i_bin];
                out_cos_to_global = vec_bin_cos_global[i_bin];
                out_cos_to_center = vec_bin_cos_center[i_bin];
                for (int i_comp = 0; i_comp < 3; ++i_comp) {
                    out_svd_c[i_comp] = vec_coeff_full[i_bin][i_comp];
                    out_shape_svd_c[i_comp] = vec_coeff_shape[i_bin][i_comp];
                }
                out_frac_mode_i = bin_acc.frac_mode_i.mean();
                out_frac_mode_p = bin_acc.frac_mode_p.mean();
                out_ratio_to_center_i = bin_acc.ratio_to_center_i.mean();
                out_ratio_to_center_p = bin_acc.ratio_to_center_p.mean();
                out_bipolar_mean = bin_acc.bipolar_ratio.mean();
                out_neg_frac_mean = bin_acc.neg_frac.mean();
                out_t_peak_mean = bin_acc.t_peak.mean();
                out_t_mean_mean = bin_acc.t_mean.mean();
                out_early_mean = bin_acc.early_frac.mean();
                out_tail_mean = bin_acc.tail_frac.mean();
                t_scan.Fill();
            }
        }
        t_scan.Write();
    }

    // 写入单条 SVD 汇总树并打印
    {
        dir_data->cd();
        int out_axis = 0, out_channel = 0;
        double out_amp_var_frac = 0., out_ortho_var_frac = 0., out_svd_cum_frac[3]{}, out_shape_svd_cum_frac[3]{};
        TTree t_svd("strip_svd_summary", "8 路单条 100 档模板偏差幅度/正交形状分解与 SVD 累计方差");
        t_svd.Branch("axis", &out_axis);
        t_svd.Branch("channel", &out_channel);
        t_svd.Branch("amp_var_frac", &out_amp_var_frac);
        t_svd.Branch("ortho_var_frac", &out_ortho_var_frac);
        t_svd.Branch("svd_cum_frac", out_svd_cum_frac, "svd_cum_frac[3]/D");
        t_svd.Branch("shape_svd_cum_frac", out_shape_svd_cum_frac, "shape_svd_cum_frac[3]/D");

        std::cout << "\n===== 8 路单条 100 档模板偏差 SVD（幅度缩放 vs 正交纯形状 / K=1,2,3）=====\n";
        const char* k_axis_names[2] = {"X(100bin)", "Y(100bin)"};
        for (int i_axis = 0; i_axis < 2; ++i_axis) {
            for (int i_channel = 0; i_channel < kChannels; ++i_channel) {
                out_axis = i_axis;
                out_channel = i_channel;
                out_amp_var_frac = arr_svd_amp_frac[i_axis][i_channel];
                out_ortho_var_frac = arr_svd_ortho_frac[i_axis][i_channel];
                for (int i_comp = 0; i_comp < 3; ++i_comp) {
                    out_svd_cum_frac[i_comp] = arr_svd_cum[i_axis][i_channel][i_comp];
                    out_shape_svd_cum_frac[i_comp] = arr_shape_svd_cum[i_axis][i_channel][i_comp];
                }
                t_svd.Fill();
                std::cout << std::left << std::setw(11) << k_axis_names[i_axis]
                          << std::setw(10) << kChanNames[i_channel]
                          << " amp=" << std::fixed << std::setprecision(2) << std::setw(6) << 100. * out_amp_var_frac << "%"
                          << " ortho=" << std::setw(6) << 100. * out_ortho_var_frac << "%"
                          << " | SVD=" << 100. * out_svd_cum_frac[0] << "%/" << 100. * out_svd_cum_frac[1] << "%/" << 100. * out_svd_cum_frac[2] << "%"
                          << " | Shape=" << 100. * out_shape_svd_cum_frac[0] << "%/" << 100. * out_shape_svd_cum_frac[1] << "%\n";
            }
        }
        t_svd.Write();
    }

    // ===== 5. 8 路单条 10x10 2D 网格与 X/Y/交互方差分解（ANOVA） =====
    {
        constexpr int kGrid = 10;
        struct Cell {
            Long64_t count = 0;
            double sum_ne = 0.;
            double sum_wave[kSamples]{};
        };
        Cell arr_grid[kChannels][kGrid][kGrid];
        for (const auto& p_event : vec_events) {
            const int i_region_x = std::clamp(p_event.region_x, 0, kGrid - 1);
            const int i_region_y = std::clamp(p_event.region_y, 0, kGrid - 1);
            for (int i_channel = 0; i_channel < kChannels; ++i_channel) {
                auto& cell = arr_grid[i_channel][i_region_x][i_region_y];
                cell.count++;
                cell.sum_ne += p_event.ne;
                for (int i_t = 0; i_t < kSamples; ++i_t)
                    cell.sum_wave[i_t] += p_event.waveform[i_channel][i_t];
            }
        }

        dir_data->cd();
        int out_channel = 0, out_region_x = 0, out_region_y = 0;
        double out_x_center = 0., out_y_center = 0., out_tpl_i = 0., out_tpl_norm = 0., out_shape_diff = 0., out_cos_to_center = 0., out_tpl_bipolar = 0.;
        TTree t_grid("strip_grid_2d", "8 路单条 10x10 二维网格单位电子积分、L2 范数、双极性与纯形状差");
        t_grid.Branch("channel", &out_channel);
        t_grid.Branch("ix", &out_region_x);
        t_grid.Branch("iy", &out_region_y);
        t_grid.Branch("x_center_mm", &out_x_center);
        t_grid.Branch("y_center_mm", &out_y_center);
        t_grid.Branch("tpl_unit_i", &out_tpl_i);
        t_grid.Branch("tpl_unit_norm", &out_tpl_norm);
        t_grid.Branch("shape_diff_l2", &out_shape_diff);
        t_grid.Branch("cos_to_center", &out_cos_to_center);
        t_grid.Branch("tpl_bipolar", &out_tpl_bipolar);

        double arr_val_i[kChannels][kGrid][kGrid]{};
        double arr_val_norm[kChannels][kGrid][kGrid]{};
        for (int i_channel = 0; i_channel < kChannels; ++i_channel) {
            const int i_center = kModeCenterChan[kChanMode[i_channel]];
            for (int i_region_x = 0; i_region_x < kGrid; ++i_region_x) {
                for (int i_region_y = 0; i_region_y < kGrid; ++i_region_y) {
                    const auto& cell = arr_grid[i_channel][i_region_x][i_region_y];
                    out_channel = i_channel;
                    out_region_x = i_region_x;
                    out_region_y = i_region_y;
                    out_x_center = xmin + (i_region_x + 0.5) * (xmax - xmin) / kGrid;
                    out_y_center = ymin + (i_region_y + 0.5) * (ymax - ymin) / kGrid;
                    double sum_all = 0., norm_sq = 0., max_val = -1e30, min_val = 1e30;
                    double arr_tpl[kSamples]{};
                    if (cell.sum_ne > 0.) {
                        for (int i_t = 1; i_t < kSamples; ++i_t) {
                            arr_tpl[i_t] = cell.sum_wave[i_t] / cell.sum_ne;
                            sum_all += arr_tpl[i_t];
                            norm_sq += arr_tpl[i_t] * arr_tpl[i_t];
                            max_val = std::max(max_val, arr_tpl[i_t]);
                            min_val = std::min(min_val, arr_tpl[i_t]);
                        }
                    }
                    out_tpl_i = sum_all * kSampleDt;
                    out_tpl_norm = std::sqrt(norm_sq);
                    out_tpl_bipolar = (max_val > kTiny) ? ((min_val < 0. ? -min_val : 0.) / max_val) : 0.;
                    double shape_dev_sq = 0., cos_center = 0.;
                    for (int i_t = 1; i_t < kSamples; ++i_t) {
                        const double unit_sample = (out_tpl_norm > kTiny) ? (arr_tpl[i_t] / out_tpl_norm) : 0.;
                        const double diff = unit_sample - arr_global_unit_l2[i_channel](i_t);
                        shape_dev_sq += diff * diff;
                        cos_center += unit_sample * arr_global_unit_l2[i_center](i_t);
                    }
                    out_shape_diff = std::sqrt(shape_dev_sq);
                    out_cos_to_center = cos_center;
                    arr_val_i[i_channel][i_region_x][i_region_y] = out_tpl_i;
                    arr_val_norm[i_channel][i_region_x][i_region_y] = out_tpl_norm;
                    t_grid.Fill();
                }
            }
        }
        t_grid.Write();

        // 8 路单条 2D ANOVA（同时分解单位电子积分与 L2 范数）
        int anova_channel = 0;
        double i_frac_x = 0., i_frac_y = 0., i_frac_xy = 0., norm_frac_x = 0., norm_frac_y = 0., norm_frac_xy = 0.;
        TTree t_anova("strip_anova_2d", "8 路单条 10x10 网格积分与 L2 范数的 X / Y / X*Y 方差占比");
        t_anova.Branch("channel", &anova_channel);
        t_anova.Branch("i_frac_x", &i_frac_x);
        t_anova.Branch("i_frac_y", &i_frac_y);
        t_anova.Branch("i_frac_xy", &i_frac_xy);
        t_anova.Branch("norm_frac_x", &norm_frac_x);
        t_anova.Branch("norm_frac_y", &norm_frac_y);
        t_anova.Branch("norm_frac_xy", &norm_frac_xy);

        auto compute_anova = [&](const double mat_values[kGrid][kGrid], double& frac_x, double& frac_y, double& frac_xy) {
            double grand_mean = 0., vec_mean_x[kGrid]{}, vec_mean_y[kGrid]{};
            for (int i_region_x = 0; i_region_x < kGrid; ++i_region_x)
                for (int i_region_y = 0; i_region_y < kGrid; ++i_region_y) {
                    grand_mean += mat_values[i_region_x][i_region_y];
                    vec_mean_x[i_region_x] += mat_values[i_region_x][i_region_y];
                    vec_mean_y[i_region_y] += mat_values[i_region_x][i_region_y];
                }
            grand_mean /= (kGrid * kGrid);
            for (int i_grid = 0; i_grid < kGrid; ++i_grid) {
                vec_mean_x[i_grid] /= kGrid;
                vec_mean_y[i_grid] /= kGrid;
            }
            double ss_total = 0., ss_x = 0., ss_y = 0., ss_xy = 0.;
            for (int i_region_x = 0; i_region_x < kGrid; ++i_region_x)
                for (int i_region_y = 0; i_region_y < kGrid; ++i_region_y) {
                    const double value = mat_values[i_region_x][i_region_y];
                    ss_total += (value - grand_mean) * (value - grand_mean);
                    ss_x += (vec_mean_x[i_region_x] - grand_mean) * (vec_mean_x[i_region_x] - grand_mean);
                    ss_y += (vec_mean_y[i_region_y] - grand_mean) * (vec_mean_y[i_region_y] - grand_mean);
                    const double interaction = value - vec_mean_x[i_region_x] - vec_mean_y[i_region_y] + grand_mean;
                    ss_xy += interaction * interaction;
                }
            frac_x = ss_total > kTiny ? ss_x / ss_total : 0.;
            frac_y = ss_total > kTiny ? ss_y / ss_total : 0.;
            frac_xy = ss_total > kTiny ? ss_xy / ss_total : 0.;
        };

        std::cout << "\n===== 8 路单条 10x10 二维方差分解（X% / Y% / X*Y%）=====\n";
        for (int i_channel = 0; i_channel < kChannels; ++i_channel) {
            anova_channel = i_channel;
            compute_anova(arr_val_i[i_channel], i_frac_x, i_frac_y, i_frac_xy);
            compute_anova(arr_val_norm[i_channel], norm_frac_x, norm_frac_y, norm_frac_xy);
            t_anova.Fill();
            std::cout << std::left << std::setw(10) << kChanNames[i_channel]
                      << " Integral: X=" << std::fixed << std::setprecision(2) << std::setw(6) << 100. * i_frac_x << "%"
                      << " Y=" << std::setw(6) << 100. * i_frac_y << "%"
                      << " XY=" << std::setw(5) << 100. * i_frac_xy << "%"
                      << " | L2-Norm: X=" << std::setw(6) << 100. * norm_frac_x << "%"
                      << " Y=" << std::setw(6) << 100. * norm_frac_y << "%"
                      << " XY=" << std::setw(5) << 100. * norm_frac_xy << "%\n";
        }
        t_anova.Write();
    }

    // ===== 6. 单条 vs 逐条加和 vs 多条联合（56D/84D）GLS 独立验证对照 =====
    std::vector<const StripEvent*> vec_train_events, vec_val_events;
    for (const auto& p_event : vec_events) {
        if (p_event.is_train)
            vec_train_events.push_back(&p_event);
        else
            vec_val_events.push_back(&p_event);
    }

    // 计算 Y_center 峰值共享量（用于观测分档对照，完全无真值）
    auto get_y_sharing_p = [](const StripEvent& p_event) -> double {
        double sum_peak = 0., max_val = 0.;
        for (int i_channel = 5; i_channel <= 7; ++i_channel) {
            const double peak_value = std::max(0., p_event.strip_peak[i_channel]);
            sum_peak += peak_value;
            max_val = std::max(max_val, peak_value);
        }
        return sum_peak > kTiny ? (1.0 - max_val / sum_peak) : 0.;
    };
    std::vector<double> vec_train_sharing;
    vec_train_sharing.reserve(vec_train_events.size());
    for (const auto* p_event : vec_train_events)
        vec_train_sharing.push_back(get_y_sharing_p(*p_event));
    std::vector<double> vec_sorted_sharing = vec_train_sharing;
    std::sort(vec_sorted_sharing.begin(), vec_sorted_sharing.end());
    std::vector<double> vec_sharing_edges(n_gls_bins - 1);
    for (int i_bin = 1; i_bin < n_gls_bins; ++i_bin)
        vec_sharing_edges[i_bin - 1] = vec_sorted_sharing[std::min((vec_sorted_sharing.size() * i_bin) / n_gls_bins, vec_sorted_sharing.size() - 1)];
    std::vector<std::vector<const StripEvent*>> vec_binned_train(n_gls_bins);
    for (std::size_t i_event = 0; i_event < vec_train_events.size(); ++i_event) {
        int i_bin = 0;
        while (i_bin < static_cast<int>(vec_sharing_edges.size()) && !(vec_train_sharing[i_event] < vec_sharing_edges[i_bin]))
            ++i_bin;
        vec_binned_train[i_bin].push_back(vec_train_events[i_event]);
    }

    dir_data->cd();
    std::string method_name;
    double vec_val_rmse[kModes]{}, vec_val_bias[kModes]{};
    TTree t_comparison("strip_gls_comparison", "单条/总波形/多条联合（56D/84D）及 Y 共享分档 GLS 独立验证对照");
    t_comparison.Branch("method_name", &method_name);
    t_comparison.Branch("val_rmse", vec_val_rmse, "val_rmse[3]/D");
    t_comparison.Branch("val_bias", vec_val_bias, "val_bias[3]/D");

    std::cout << "\n===== 单条 vs 总波形 vs 多条联合（56D/84D）GLS 对照（验证 " << vec_val_events.size()
              << " 事例，RMSE 单位：电子）=====\n";
    std::cout << std::left << std::setw(30) << "Architecture"
              << std::right << std::setw(10) << "X_cen"
              << std::setw(10) << "X_bet"
              << std::setw(10) << "Y_cen" << "\n";

    auto record_method = [&](const std::string& name, const std::array<double, kModes>& vec_rmses,
                            const std::array<double, kModes>& vec_biases) {
        method_name = name;
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            vec_val_rmse[i_mode] = vec_rmses[i_mode];
            vec_val_bias[i_mode] = vec_biases[i_mode];
        }
        t_comparison.Fill();
        std::cout << std::left << std::setw(30) << name
                  << std::right << std::fixed << std::setprecision(2)
                  << std::setw(10) << vec_rmses[0]
                  << std::setw(10) << vec_rmses[1]
                  << std::setw(10) << vec_rmses[2] << "\n";
    };

    auto total_extractor = [](int i_mode) {
        return [i_mode](const StripEvent& p_event, TVectorD& vec_out) {
            vec_out.Zero();
            const int first_channel = kModeFirstChan[i_mode], n_channels = kModeNChans[i_mode];
            for (int i_strip = 0; i_strip < n_channels; ++i_strip)
                for (int i_t = 0; i_t < kSamples; ++i_t)
                    vec_out(i_t) += p_event.waveform[first_channel + i_strip][i_t];
        };
    };
    auto concat_extractor = [](int i_mode) {
        return [i_mode](const StripEvent& p_event, TVectorD& vec_out) {
            const int first_channel = kModeFirstChan[i_mode], n_channels = kModeNChans[i_mode];
            for (int i_strip = 0; i_strip < n_channels; ++i_strip)
                for (int i_t = 0; i_t < kSamples; ++i_t)
                    vec_out(i_strip * kSamples + i_t) = p_event.waveform[first_channel + i_strip][i_t];
        };
    };
    auto center_only_extractor = [](int i_mode) {
        return [i_mode](const StripEvent& p_event, TVectorD& vec_out) {
            const int i_center = kModeCenterChan[i_mode];
            for (int i_t = 0; i_t < kSamples; ++i_t)
                vec_out(i_t) = p_event.waveform[i_center][i_t];
        };
    };

    // 1. 总波形全局 28D GLS
    {
        std::array<double, kModes> vec_rmses{}, vec_biases{};
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            auto extractor = total_extractor(i_mode);
            const auto model_fit = fit_generic_gls(vec_train_events, kSamples, extractor);
            double sum_res = 0., sum_res2 = 0.;
            TVectorD vec_y(kSamples);
            for (const auto* p_event : vec_val_events) {
                extractor(*p_event, vec_y);
                const double residual = eval_generic_gls(model_fit, vec_y) - p_event->ne;
                sum_res += residual;
                sum_res2 += residual * residual;
            }
            vec_biases[i_mode] = sum_res / vec_val_events.size();
            vec_rmses[i_mode] = std::sqrt(sum_res2 / vec_val_events.size());
        }
        record_method("total_28d_global_gls", vec_rmses, vec_biases);
    }

    // 2. 仅中心条 28D GLS
    {
        std::array<double, kModes> vec_rmses{}, vec_biases{};
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            auto extractor = center_only_extractor(i_mode);
            const auto model_fit = fit_generic_gls(vec_train_events, kSamples, extractor);
            double sum_res = 0., sum_res2 = 0.;
            TVectorD vec_y(kSamples);
            for (const auto* p_event : vec_val_events) {
                extractor(*p_event, vec_y);
                const double residual = eval_generic_gls(model_fit, vec_y) - p_event->ne;
                sum_res += residual;
                sum_res2 += residual * residual;
            }
            vec_biases[i_mode] = sum_res / vec_val_events.size();
            vec_rmses[i_mode] = std::sqrt(sum_res2 / vec_val_events.size());
        }
        record_method("center_strip_28d_global_gls", vec_rmses, vec_biases);
    }

    // 3. 多条联合全局 GLS（X_cen 84D / X_bet 56D / Y_cen 84D，利用跨条协方差）
    {
        std::array<double, kModes> vec_rmses{}, vec_biases{};
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            const int dim = kModeNChans[i_mode] * kSamples;
            auto extractor = concat_extractor(i_mode);
            const auto model_fit = fit_generic_gls(vec_train_events, dim, extractor);
            double sum_res = 0., sum_res2 = 0.;
            TVectorD vec_y(dim);
            for (const auto* p_event : vec_val_events) {
                extractor(*p_event, vec_y);
                const double residual = eval_generic_gls(model_fit, vec_y) - p_event->ne;
                sum_res += residual;
                sum_res2 += residual * residual;
            }
            vec_biases[i_mode] = sum_res / vec_val_events.size();
            vec_rmses[i_mode] = std::sqrt(sum_res2 / vec_val_events.size());
        }
        record_method("multistrip_concat_global_gls", vec_rmses, vec_biases);
    }

    // 4. 总波形 28D + Y 共享 10 档 GLS
    {
        std::array<double, kModes> vec_rmses{}, vec_biases{};
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            auto extractor = total_extractor(i_mode);
            const auto global_model = fit_generic_gls(vec_train_events, kSamples, extractor);
            std::vector<GenericGlsModel> arr_bin_models(n_gls_bins);
            for (int i_bin = 0; i_bin < n_gls_bins; ++i_bin) {
                auto fitted_model = fit_generic_gls(vec_binned_train[i_bin], kSamples, extractor);
                arr_bin_models[i_bin].assign_from(fitted_model.is_valid ? fitted_model : global_model);
            }
            double sum_res = 0., sum_res2 = 0.;
            TVectorD vec_y(kSamples);
            for (const auto* p_event : vec_val_events) {
                int i_bin = 0;
                const double sharing = get_y_sharing_p(*p_event);
                while (i_bin < static_cast<int>(vec_sharing_edges.size()) && !(sharing < vec_sharing_edges[i_bin]))
                    ++i_bin;
                extractor(*p_event, vec_y);
                const double residual = eval_generic_gls(arr_bin_models[i_bin], vec_y) - p_event->ne;
                sum_res += residual;
                sum_res2 += residual * residual;
            }
            vec_biases[i_mode] = sum_res / vec_val_events.size();
            vec_rmses[i_mode] = std::sqrt(sum_res2 / vec_val_events.size());
        }
        record_method("total_28d_yshar10_gls", vec_rmses, vec_biases);
    }

    // 5. 多条联合（56D/84D）+ Y 共享 10 档 GLS
    {
        std::array<double, kModes> vec_rmses{}, vec_biases{};
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            const int dim = kModeNChans[i_mode] * kSamples;
            auto extractor = concat_extractor(i_mode);
            const auto global_model = fit_generic_gls(vec_train_events, dim, extractor);
            std::vector<GenericGlsModel> arr_bin_models(n_gls_bins);
            for (int i_bin = 0; i_bin < n_gls_bins; ++i_bin) {
                auto fitted_model = fit_generic_gls(vec_binned_train[i_bin], dim, extractor);
                arr_bin_models[i_bin].assign_from(fitted_model.is_valid ? fitted_model : global_model);
            }
            double sum_res = 0., sum_res2 = 0.;
            TVectorD vec_y(dim);
            for (const auto* p_event : vec_val_events) {
                int i_bin = 0;
                const double sharing = get_y_sharing_p(*p_event);
                while (i_bin < static_cast<int>(vec_sharing_edges.size()) && !(sharing < vec_sharing_edges[i_bin]))
                    ++i_bin;
                extractor(*p_event, vec_y);
                const double residual = eval_generic_gls(arr_bin_models[i_bin], vec_y) - p_event->ne;
                sum_res += residual;
                sum_res2 += residual * residual;
            }
            vec_biases[i_mode] = sum_res / vec_val_events.size();
            vec_rmses[i_mode] = std::sqrt(sum_res2 / vec_val_events.size());
        }
        record_method("multistrip_concat_yshar10_gls", vec_rmses, vec_biases);
    }

    // 6. 跨方向 168D 全条联合（X_center 3 条 + Y_center 3 条 = 168D）全局 vs Y 共享 10 档
    {
        auto xy_concat_extractor = [](const StripEvent& p_event, TVectorD& vec_out) {
            int i_flat = 0;
            for (int i_channel : {0, 1, 2, 5, 6, 7})
                for (int i_t = 0; i_t < kSamples; ++i_t)
                    vec_out(i_flat++) = p_event.waveform[i_channel][i_t];
        };
        const int dim = 6 * kSamples;
        const auto global_model = fit_generic_gls(vec_train_events, dim, xy_concat_extractor);
        double sum_res = 0., sum_res2 = 0.;
        TVectorD vec_y(dim);
        for (const auto* p_event : vec_val_events) {
            xy_concat_extractor(*p_event, vec_y);
            const double residual = eval_generic_gls(global_model, vec_y) - p_event->ne;
            sum_res += residual;
            sum_res2 += residual * residual;
        }
        const double global_rmse = std::sqrt(sum_res2 / vec_val_events.size());
        const double global_bias = sum_res / vec_val_events.size();
        record_method("xy_6strip_168d_global_gls", {global_rmse, 0., 0.}, {global_bias, 0., 0.});

        std::vector<GenericGlsModel> arr_bin_models(n_gls_bins);
        for (int i_bin = 0; i_bin < n_gls_bins; ++i_bin) {
            auto fitted_model = fit_generic_gls(vec_binned_train[i_bin], dim, xy_concat_extractor);
            arr_bin_models[i_bin].assign_from(fitted_model.is_valid ? fitted_model : global_model);
        }
        sum_res = 0.;
        sum_res2 = 0.;
        for (const auto* p_event : vec_val_events) {
            int i_bin = 0;
            const double sharing = get_y_sharing_p(*p_event);
            while (i_bin < static_cast<int>(vec_sharing_edges.size()) && !(sharing < vec_sharing_edges[i_bin]))
                ++i_bin;
            xy_concat_extractor(*p_event, vec_y);
            const double residual = eval_generic_gls(arr_bin_models[i_bin], vec_y) - p_event->ne;
            sum_res += residual;
            sum_res2 += residual * residual;
        }
        record_method("xy_6strip_168d_yshar10_gls", {std::sqrt(sum_res2 / vec_val_events.size()), 0., 0.}, {sum_res / vec_val_events.size(), 0., 0.});
    }

    t_comparison.Write();
    dir_data->cd();
    named_status.SetTitle("success");
    named_status.Write("", TObject::kOverwrite);
    file_out.Close();
}
