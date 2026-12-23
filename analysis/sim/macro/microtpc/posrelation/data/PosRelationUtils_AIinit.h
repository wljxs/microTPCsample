// 位置相关逐条重建公共工具：复用 analysis/common/StripResponse_AIinit.C、
// analysis/sim/pubilc/MatrixUtils.h 与 track1/xy_pos_seg/StripLayerSolver_AIinit.h。
// 全流程使用 ROOT TTree 存储数据与结果，使用 JSON 记录配置与摘要标注。
#ifndef POS_RELATION_UTILS_AIINIT_H
#define POS_RELATION_UTILS_AIINIT_H

#include <TCanvas.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TFile.h>
#include <TH1D.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TSystem.h>
#include <TString.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTree.h>
#include <TVectorD.h>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../../../../common/StripResponse_AIinit.C"
#include "../../../../pubilc/MatrixUtils.h"
#include "../../../../pubilc/ResidualStats_AIinit.h"
#include "../../../../pubilc/TrackLineFit_AIinit.h"
#include "../../charge/track1/data/strip/xy_pos_seg/StripLayerSolver_AIinit.h"

namespace PosRelation {

constexpr int kAxes = 2;
constexpr int kStrips = 20;
constexpr int kLayers = 5;
constexpr int kSubZ = 5;
constexpr int kAdcPts = 27;
constexpr double kPitchMm = 0.4;
constexpr double kZRefMm = 2.5;

using StripWaveforms = double[kAxes][kStrips][kAdcPts];

// 字段名与 JSON 键名保持 1 对 1 一致
struct Config {
    std::string simDir = "data/sim/raw_adc_full_AIinit";
    std::string templateDir = "data/template";
    std::string outputDir = "result/sim/microtpc/posrelation";
    std::vector<int> anglesDeg = {0, 10, 20, 30, 40};
    int shards = 100;
    int gridBins = 20;
    double noiseAdc = 5.0;
    unsigned long long noiseSeed = 42;
    int maxEventsPerAngle = 100;
    int maxIterations = 20;
    double damping = 0.5;
    double stepTolMm = 0.0005;
};

inline Config load_config(const std::string& json_path) {
    Config cfg;
    if (json_path.empty()) return cfg;
    std::ifstream in(json_path);
    if (!in.is_open()) throw std::runtime_error("PosRelation: cannot open config " + json_path);
    const auto json = nlohmann::json::parse(in);
    cfg.simDir = json.value("simDir", cfg.simDir);
    cfg.templateDir = json.value("templateDir", cfg.templateDir);
    cfg.outputDir = json.value("outputDir", cfg.outputDir);
    if (json.contains("anglesDeg")) cfg.anglesDeg = json.at("anglesDeg").get<std::vector<int>>();
    cfg.shards = json.value("shards", cfg.shards);
    cfg.gridBins = json.value("gridBins", cfg.gridBins);
    cfg.noiseAdc = json.value("noiseAdc", cfg.noiseAdc);
    cfg.noiseSeed = json.value("noiseSeed", cfg.noiseSeed);
    cfg.maxEventsPerAngle = json.value("maxEventsPerAngle", cfg.maxEventsPerAngle);
    cfg.maxIterations = json.value("maxIterations", cfg.maxIterations);
    cfg.damping = json.value("damping", cfg.damping);
    cfg.stepTolMm = json.value("stepTolMm", cfg.stepTolMm);
    return cfg;
}

// 统一逐事例重建输出格式（所有方法共用同一 TTree schema，便于 comparison 直接配对）
struct RecoRow {
    int event = -1;
    int angle_deg = 0;
    int status = 2;  // 0=converged, 1=cap, 2=invalid_initial
    int iterations = 0;
    int invalid_updates = 0;
    double mid[kAxes]{};
    double slope[kAxes]{};
    double charge[kAxes]{};
    double true_mid[kAxes]{};
    double true_slope[kAxes]{};
    double true_charge[kAxes]{};
};

struct PreparedTemplates {
    int shards = 100;
    int bins = 20;
    double layer_edges_mm[kLayers][6]{};
    double layer_centers_mm[kLayers]{};
    double global_response[kAxes][kLayers][kAdcPts]{};
    double a5_response[kAxes][kLayers][kSubZ][8][5][kAdcPts]{};
    // 展平顺序（Y 轴已转置为 [iy][ix]）：[axis][layer][subz][measure_bin][ortho_bin][27]
    std::vector<double> vec_weighted_response;
    std::vector<double> vec_unweighted_response;

    size_t offset(int i_axis, int i_layer, int i_subz, int i_measure, int i_ortho) const {
        return (((((static_cast<size_t>(i_axis) * kLayers + i_layer) * kSubZ + i_subz) * bins + i_measure) * bins) +
                i_ortho) *
               kAdcPts;
    }
};

inline PreparedTemplates load_prepared_templates(TFile& file) {
    PreparedTemplates tpl;
    auto* p_shards = file.Get<TParameter<int>>("shards");
    auto* p_bins = file.Get<TParameter<int>>("grid_bins");
    auto* t_templates = file.Get<TTree>("templates");
    if (!p_shards || !p_bins || !t_templates || t_templates->GetEntries() != 1) {
        throw std::runtime_error("PosRelation: invalid prepared templates tree");
    }
    tpl.shards = p_shards->GetVal();
    tpl.bins = p_bins->GetVal();
    std::vector<double>* vec_weighted_ptr = nullptr;
    std::vector<double>* vec_unweighted_ptr = nullptr;
    t_templates->SetBranchAddress("layer_edges_mm", tpl.layer_edges_mm);
    t_templates->SetBranchAddress("global_response", tpl.global_response);
    t_templates->SetBranchAddress("a5_response", tpl.a5_response);
    t_templates->SetBranchAddress("weighted_response", &vec_weighted_ptr);
    t_templates->SetBranchAddress("unweighted_response", &vec_unweighted_ptr);
    if (t_templates->GetEntry(0) <= 0 || !vec_weighted_ptr || !vec_unweighted_ptr) {
        throw std::runtime_error("PosRelation: failed reading templates entry");
    }
    tpl.vec_weighted_response = *vec_weighted_ptr;
    tpl.vec_unweighted_response = *vec_unweighted_ptr;
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        tpl.layer_centers_mm[i_layer] = 0.5 * (tpl.layer_edges_mm[i_layer][0] + tpl.layer_edges_mm[i_layer][5]);
    }
    t_templates->ResetBranchAddresses();
    return tpl;
}

// 正交坐标定位到最近条的格号（条边界归右）
inline int orthogonal_bin(double v_mm, int n_bins) {
    if (n_bins == 1) return 0;
    int strip = static_cast<int>(std::floor(v_mm / kPitchMm));
    if (v_mm >= (strip + 1) * 0.4) ++strip;
    if (v_mm < strip * 0.4) --strip;
    int i_bin = 0;
    while (i_bin < n_bins - 1 && v_mm >= (strip * 400 - 200 + (i_bin + 1) * (800 / n_bins)) / 1000.0) ++i_bin;
    return i_bin;
}

inline int orthogonal_bin_a5(double v_mm, int i_axis) {
    const double u = v_mm - 0.8;
    const int n_bins = i_axis ? 4 : 5;
    return std::clamp(static_cast<int>((u - 0.4 * std::floor(u / 0.4)) / 0.4 * n_bins), 0, n_bins - 1);
}

// 初值：复用 Track1StripSeg::SolveGlobalNNLS + FitTrackLine
inline Track1StripSeg::TrackLine initial_track(const double wave[kStrips][kAdcPts],
                                               const double response[kLayers][kAdcPts],
                                               const double layer_centers_mm[kLayers]) {
    double mat_samples[kStrips][Track1StripSeg::kNSamples]{};
    for (int i_strip = 0; i_strip < kStrips; ++i_strip) {
        for (int i_pt = 0; i_pt < kAdcPts; ++i_pt) mat_samples[i_strip][i_pt + 1] = wave[i_strip][i_pt];
    }
    TMatrixD mat_a(kAdcPts, kLayers);
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        for (int i_pt = 0; i_pt < kAdcPts; ++i_pt) mat_a(i_pt, i_layer) = response[i_layer][i_pt];
    }
    const auto result = Track1StripSeg::SolveGlobalNNLS(mat_samples, kStrips, kPitchMm, mat_a);
    for (double q_strip : result.charge) {
        if (!std::isfinite(q_strip) || q_strip < 0.0)
            throw std::runtime_error("PosRelation: invalid initial charge");
    }
    return Track1StripSeg::FitTrackLine(layer_centers_mm, result.pos, result.charge, kZRefMm);
}

struct AxisFit {
    Track1StripSeg::TrackLine line;
    double total_charge = 0.0;
};

// 单轴逐条 NNLS（支持有权/去权交点模板，以及 A5 模板）
inline AxisFit solve_strip_axis_grid(const PreparedTemplates& tpl, const StripWaveforms& wave, int i_axis,
                                     const Track1StripSeg::TrackLine& u, const Track1StripSeg::TrackLine& v,
                                     bool direct_unweighted) {
    const auto& table = direct_unweighted ? tpl.vec_unweighted_response : tpl.vec_weighted_response;
    const int n_bins = tpl.bins;
    double layer_charge[kLayers]{}, layer_pos[kLayers]{};

    for (int i_strip = 0; i_strip < kStrips; ++i_strip) {
        TVectorD vec_y(kAdcPts, wave[i_axis][i_strip]);
        if (vec_y.Norm2Sqr() <= 0.0) continue;
        TMatrixD mat_a(kAdcPts, kLayers);
        const double center = (i_strip + 0.5) * kPitchMm;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
            double wf_sum[kAdcPts]{}, w_sum = 0.0;
            for (int i_slice = 0; i_slice < 20; ++i_slice) {
                const double z = tpl.layer_edges_mm[i_layer][0] +
                                 (i_slice + 0.5) * (tpl.layer_edges_mm[i_layer][5] - tpl.layer_edges_mm[i_layer][0]) / 20.0;
                const double du = u.slope * z + (u.mid - kZRefMm * u.slope) - center;
                if (std::fabs(du) >= kPitchMm) continue;
                const int i_ortho = orthogonal_bin(v.slope * z + (v.mid - kZRefMm * v.slope), n_bins);
                const double weight = direct_unweighted ? 1.0 : (1.0 - std::fabs(du) / kPitchMm);
                const double bin_pos = std::clamp((du + kPitchMm) / (0.8 / n_bins) - 0.5, 0.0, n_bins - 1.0);
                const int i_bin0 = static_cast<int>(bin_pos);
                const int i_bin1 = std::min(i_bin0 + 1, n_bins - 1);
                const double r = bin_pos - i_bin0;
                const size_t offset_0 = tpl.offset(i_axis, i_layer, i_slice / 4, i_bin0, i_ortho);
                const size_t offset_1 = tpl.offset(i_axis, i_layer, i_slice / 4, i_bin1, i_ortho);
                for (int i_pt = 0; i_pt < kAdcPts; ++i_pt) {
                    wf_sum[i_pt] += weight * ((1.0 - r) * table[offset_0 + i_pt] + r * table[offset_1 + i_pt]);
                }
                w_sum += weight;
            }
            if (w_sum > 0.0) {
                for (int i_pt = 0; i_pt < kAdcPts; ++i_pt) mat_a(i_pt, i_layer) = wf_sum[i_pt] / w_sum;
            }
        }
        const auto vec_q = SimAnalysis::SolveNNLSLawHanson(vec_y, mat_a).first;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
            if (!std::isfinite(vec_q[i_layer]) || vec_q[i_layer] < 0.0) {
                throw std::runtime_error("PosRelation: invalid NNLS charge");
            }
            layer_charge[i_layer] += vec_q[i_layer];
            layer_pos[i_layer] += center * vec_q[i_layer];
        }
    }
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        layer_pos[i_layer] = (layer_charge[i_layer] > 1e-12)
                                 ? (layer_pos[i_layer] / layer_charge[i_layer])
                                 : std::numeric_limits<double>::quiet_NaN();
    }
    return {Track1StripSeg::FitTrackLine(tpl.layer_centers_mm, layer_pos, layer_charge, kZRefMm),
            std::accumulate(layer_charge, layer_charge + kLayers, 0.0)};
}

inline AxisFit solve_strip_axis_a5(const PreparedTemplates& tpl, const StripWaveforms& wave, int i_axis,
                                   const Track1StripSeg::TrackLine& u, const Track1StripSeg::TrackLine& v) {
    double layer_charge[kLayers]{}, layer_pos[kLayers]{};
    for (int i_strip = 0; i_strip < kStrips; ++i_strip) {
        TVectorD vec_y(kAdcPts, wave[i_axis][i_strip]);
        if (vec_y.Norm2Sqr() <= 0.0) continue;
        TMatrixD mat_a(kAdcPts, kLayers);
        const double center = (i_strip + 0.5) * kPitchMm;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
            double wf_sum[kAdcPts]{}, w_sum = 0.0;
            for (int i_slice = 0; i_slice < 20; ++i_slice) {
                const double z = tpl.layer_edges_mm[i_layer][0] +
                                 (i_slice + 0.5) * (tpl.layer_edges_mm[i_layer][5] - tpl.layer_edges_mm[i_layer][0]) / 20.0;
                const double du = u.slope * z + (u.mid - kZRefMm * u.slope) - center;
                if (std::fabs(du) >= kPitchMm) continue;
                const int i_ortho = orthogonal_bin_a5(v.slope * z + (v.mid - kZRefMm * v.slope), i_axis);
                const double weight = 1.0 - std::fabs(du) / kPitchMm;
                const double bin_pos = std::clamp((du + kPitchMm) / 0.1 - 0.5, 0.0, 7.0);
                const int i_bin0 = std::min(static_cast<int>(bin_pos), 6);
                const double r = bin_pos - i_bin0;
                for (int i_pt = 0; i_pt < kAdcPts; ++i_pt) {
                    const double val_0 = tpl.a5_response[i_axis][i_layer][i_slice / 4][i_bin0][i_ortho][i_pt];
                    const double val_1 = tpl.a5_response[i_axis][i_layer][i_slice / 4][i_bin0 + 1][i_ortho][i_pt];
                    wf_sum[i_pt] += weight * ((1.0 - r) * val_0 + r * val_1);
                }
                w_sum += weight;
            }
            if (w_sum > 0.0) {
                for (int i_pt = 0; i_pt < kAdcPts; ++i_pt) mat_a(i_pt, i_layer) = wf_sum[i_pt] / w_sum;
            }
        }
        const auto vec_q = SimAnalysis::SolveNNLSLawHanson(vec_y, mat_a).first;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
            if (!std::isfinite(vec_q[i_layer]) || vec_q[i_layer] < 0.0) {
                throw std::runtime_error("PosRelation: invalid A5 NNLS charge");
            }
            layer_charge[i_layer] += vec_q[i_layer];
            layer_pos[i_layer] += center * vec_q[i_layer];
        }
    }
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        layer_pos[i_layer] = (layer_charge[i_layer] > 1e-12)
                                 ? (layer_pos[i_layer] / layer_charge[i_layer])
                                 : std::numeric_limits<double>::quiet_NaN();
    }
    return {Track1StripSeg::FitTrackLine(tpl.layer_centers_mm, layer_pos, layer_charge, kZRefMm),
            std::accumulate(layer_charge, layer_charge + kLayers, 0.0)};
}

// 通用阻尼交替迭代（B、D、A5 共用）
template <typename SolveFn>
inline void run_blind_iteration(const PreparedTemplates& tpl, const StripWaveforms& wave, const Config& cfg,
                                SolveFn&& solve_axis, RecoRow& row) {
    Track1StripSeg::TrackLine line[kAxes]{};
    for (int i_axis = 0; i_axis < kAxes; ++i_axis) {
        line[i_axis] = initial_track(wave[i_axis], tpl.global_response[i_axis], tpl.layer_centers_mm);
    }
    if (!line[0].valid || !line[1].valid) {
        row.status = 2;
        for (int i_axis = 0; i_axis < kAxes; ++i_axis) {
            row.mid[i_axis] = row.slope[i_axis] = row.charge[i_axis] = std::numeric_limits<double>::quiet_NaN();
        }
        return;
    }

    int n_iter = 0, n_invalid_updates = 0;
    bool is_converged = false;
    while (n_iter < cfg.maxIterations && !is_converged) {
        ++n_iter;
        is_converged = true;
        for (int i_axis = 0; i_axis < kAxes; ++i_axis) {
            const auto cand_line = solve_axis(i_axis, line[i_axis], line[1 - i_axis]).line;
            if (!cand_line.valid) {
                ++n_invalid_updates;
                is_converged = false;
                continue;
            }
            const double d_mid = cfg.damping * (cand_line.mid - line[i_axis].mid);
            const double d_slope = cfg.damping * (cand_line.slope - line[i_axis].slope);
            line[i_axis].mid += d_mid;
            line[i_axis].slope += d_slope;
            if (std::fabs(d_mid) >= cfg.stepTolMm || std::fabs(d_slope) * kZRefMm >= cfg.stepTolMm) {
                is_converged = false;
            }
        }
    }
    row.status = is_converged ? 0 : 1;
    row.iterations = n_iter;
    row.invalid_updates = n_invalid_updates;
    for (int i_axis = 0; i_axis < kAxes; ++i_axis) {
        row.mid[i_axis] = line[i_axis].mid;
        row.slope[i_axis] = line[i_axis].slope;
        row.charge[i_axis] = solve_axis(i_axis, line[i_axis], line[1 - i_axis]).total_charge;
    }
}

inline void branch_reco_tree(TTree& tree, RecoRow& row) {
    tree.Branch("event", &row.event);
    tree.Branch("angle_deg", &row.angle_deg);
    tree.Branch("status", &row.status);
    tree.Branch("iterations", &row.iterations);
    tree.Branch("invalid_updates", &row.invalid_updates);
    tree.Branch("mid", row.mid, "mid[2]/D");
    tree.Branch("slope", row.slope, "slope[2]/D");
    tree.Branch("charge", row.charge, "charge[2]/D");
    tree.Branch("true_mid", row.true_mid, "true_mid[2]/D");
    tree.Branch("true_slope", row.true_slope, "true_slope[2]/D");
    tree.Branch("true_charge", row.true_charge, "true_charge[2]/D");
}

inline void set_reco_addresses(TTree& tree, RecoRow& row) {
    tree.SetBranchAddress("event", &row.event);
    tree.SetBranchAddress("angle_deg", &row.angle_deg);
    tree.SetBranchAddress("status", &row.status);
    tree.SetBranchAddress("iterations", &row.iterations);
    tree.SetBranchAddress("invalid_updates", &row.invalid_updates);
    tree.SetBranchAddress("mid", row.mid);
    tree.SetBranchAddress("slope", row.slope);
    tree.SetBranchAddress("charge", row.charge);
    tree.SetBranchAddress("true_mid", row.true_mid);
    tree.SetBranchAddress("true_slope", row.true_slope);
    tree.SetBranchAddress("true_charge", row.true_charge);
}

// 残差统计与 ROOT 两轮高斯核心拟合
struct ResidualStats {
    size_t n = 0;
    double bias = 0.0, sd = 0.0, rmse = 0.0, abs_p99 = 0.0;
};

inline double percentile(std::vector<double> vec_vals, double q) {
    return SimAnalysis::Percentile(std::move(vec_vals), q);
}

inline ResidualStats compute_stats(const std::vector<double>& vec_vals) {
    ResidualStats stats;
    stats.n = vec_vals.size();
    if (vec_vals.empty()) return stats;
    const auto summary = SimAnalysis::ComputeResidualSummary(vec_vals, false);
    stats.bias = summary.bias;
    stats.sd = summary.sd;
    stats.rmse = summary.rmse;
    std::vector<double> vec_abs;
    vec_abs.reserve(vec_vals.size());
    for (double v : vec_vals) vec_abs.push_back(std::fabs(v));
    stats.abs_p99 = SimAnalysis::Percentile(std::move(vec_abs), 99.0);
    return stats;
}

struct CoreFit {
    double mu = 0.0, sigma = 0.0, se = 0.0, s68 = 0.0, chi2 = 0.0, prob = 0.0;
    int status = -1, cov = -1, ndf = 0;
};

inline CoreFit fit_residual_core(const std::vector<double>& vec_vals) {
    CoreFit fit;
    if (vec_vals.size() < 10) return fit;
    const double p16 = percentile(vec_vals, 16.0);
    const double med = percentile(vec_vals, 50.0);
    const double p84 = percentile(vec_vals, 84.0);
    fit.s68 = 0.5 * (p84 - p16);
    if (!(fit.s68 > 0.0)) return fit;
    TH1D h_posrel_core("h_posrel_core", "", 160, med - 4.0 * fit.s68, med + 4.0 * fit.s68);
    h_posrel_core.SetDirectory(nullptr);
    for (double v : vec_vals) h_posrel_core.Fill(v);
    auto f_core_1 = h_posrel_core.Fit("gaus", "QRSN", "", med - 2.0 * fit.s68, med + 2.0 * fit.s68);
    const double mu_1 = f_core_1->Parameter(1), sigma_1 = f_core_1->Parameter(2);
    auto f_core_2 = h_posrel_core.Fit("gaus", "QRSN", "", mu_1 - 2.0 * sigma_1, mu_1 + 2.0 * sigma_1);
    fit.mu = f_core_2->Parameter(1);
    fit.sigma = f_core_2->Parameter(2);
    fit.se = f_core_2->ParError(2);
    fit.status = static_cast<int>(f_core_2);
    fit.cov = f_core_2->CovMatrixStatus();
    fit.chi2 = f_core_2->Chi2();
    fit.ndf = f_core_2->Ndf();
    fit.prob = f_core_2->Prob();
    return fit;
}

inline void apply_plot_style() {
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    gStyle->SetPalette(kBird);
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);
    gStyle->SetTitleFont(42, "XYZ");
    gStyle->SetLabelFont(42, "XYZ");
    gStyle->SetTextFont(42);
    gStyle->SetTitleSize(0.045, "XYZ");
    gStyle->SetLabelSize(0.040, "XYZ");
    gStyle->SetLegendBorderSize(0);
    gStyle->SetLegendFillColor(0);
}

}  // namespace PosRelation

#endif
