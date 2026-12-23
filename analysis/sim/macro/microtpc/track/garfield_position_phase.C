#include <Rtypes.h>
// clang-format off
R__LOAD_LIBRARY(analysis/sim/beamlib/build/libBeamAnalysisLib.so)
// clang-format on
#include "../../../beamlib/include/Event/DataModel.h"
#include <TCanvas.h>
#include <TFile.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TLatex.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TProfile.h>
#include <TSystem.h>
#include <TString.h>
#include <TTree.h>
#include <TVectorD.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <nlohmann/json.hpp>
#include <stdexcept>
#include <vector>

namespace {
constexpr double kMmToUm = 1000.;

// 当前物理条中心为 (ID+0.5)*pitch；返回相对最近条中心的相位/pitch，范围 [-0.5,0.5)。
double strip_phase_pitch(double position, double pitch) {
    double phase = std::fmod(position, pitch);
    if (phase < 0.)
        phase += pitch;
    return phase / pitch - .5;
}

struct PhaseStatistics {
    Long64_t events = 0, single_strip = 0, zero_strips = 0, near_center = 0, outside_range = 0;
    double sum_res = 0., sum_res2 = 0.;
    double sum_phase[2]{}, sum_phase2[2]{}, sum_product[2]{}; // 真实/重建相位与残差的相关统计。
};
} // namespace

// 要求：输入为新版 track_analysis.C 的五层结果，条中心约定为 (ID+0.5)*pitch。
// 检查原始层位置残差，不扣训练 bias、不施加相位修正；沿用配置中的最少有效层数。
// 默认输出要求输入位于研究目录/角度/tau成形时间ns/dt采样间隔ns；输出保留这三级条件目录。
// 输入需含 layer_active_strips：每层电荷超过正电荷总和1%的条数，负电荷不参与计数。
void garfield_position_phase(const char* analysis_file = "result/sim/microtpc/track_analysis_simple/normal/tau50ns/dt25ns/normal_native_n1_tau50_25ns.root",
                             const char* output_file = nullptr) {
    // ===== 1. 读取层位置、条间距和分析条件 =====
    TFile file_in(analysis_file, "READ");
    auto* t_clusters = file_in.Get<TTree>("clusters");
    auto* param_pitch = file_in.Get<TParameter<double>>("pitch_mm");
    auto* config_named = file_in.Get<TNamed>("configuration");
    if (file_in.IsZombie() || !t_clusters || !param_pitch || !config_named)
        throw std::runtime_error("Missing position-phase input data");
    const double pitch = param_pitch->GetVal();
    const auto config = nlohmann::json::parse(config_named->GetTitle());
    constexpr int kLayers = 5;
    const char* methods[]{"GLS_signed", "GLS_clipped", "NNLS"};
    const char* populations[]{"training", "validation"};
    int method = 0;
    ClusterResidual* cluster_result = nullptr;
    ClusterDeconv* deconv_cluster = nullptr;
    std::vector<int>* vec_active_strips = nullptr;
    t_clusters->SetBranchAddress("method", &method);
    t_clusters->SetBranchAddress("result", &cluster_result);
    t_clusters->SetBranchAddress("cluster", &deconv_cluster);
    if (t_clusters->SetBranchAddress("layer_active_strips", &vec_active_strips) < 0)
        throw std::runtime_error("Missing layer_active_strips; rerun track_analysis.C");

    // 只保存总画布、逐层派生数据和统计，放在独立目录，避免被比较宏当作分析输入。
    TString destination;
    if (output_file) {
        destination = output_file;
    } else {
        TString ancestor(analysis_file);
        for (int level = 0; level < 4; ++level)
            ancestor = gSystem->DirName(ancestor.Data());
        TString relative(analysis_file);
        const TString prefix = ancestor + "/";
        if (relative.BeginsWith(prefix.Data()))
            relative.Remove(0, prefix.Length());
        destination = TString::Format("result/sim/microtpc/position_phase/%s", relative.Data());
    }
    gSystem->mkdir(gSystem->DirName(destination.Data()), true);
    TFile file_out(destination.Data(), "RECREATE");
    if (file_out.IsZombie())
        throw std::runtime_error("Cannot create position-phase output");

    // ===== 2. 准备验证相位图和训练/验证均值曲线 =====
    std::vector<TH2D> vec_h2_res_true[2][3], vec_h2_res_reco[2][3], vec_h2_reco_true[2][3];
    std::vector<TProfile> vec_p_mean_true[2][3][2], vec_p_mean_reco[2][3][2];
    PhaseStatistics mat_phase_stats[2][3][2][kLayers];
    Long64_t mat_single_layer_counts[2][3][2][kLayers + 1]{}; // 每个方向/方法/样本中，含0～5个单条有效层的事例数。
    for (int i_dir = 0; i_dir < 2; ++i_dir)
        for (int i_method = 0; i_method < 3; ++i_method) {
            vec_h2_res_true[i_dir][i_method].reserve(kLayers);
            vec_h2_res_reco[i_dir][i_method].reserve(kLayers);
            vec_h2_reco_true[i_dir][i_method].reserve(kLayers);
            for (int i_pop = 0; i_pop < 2; ++i_pop) {
                vec_p_mean_true[i_dir][i_method][i_pop].reserve(kLayers);
                vec_p_mean_reco[i_dir][i_method][i_pop].reserve(kLayers);
            }
            for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                vec_h2_res_true[i_dir][i_method].emplace_back(Form("res_true_d%d_m%d_k%d", i_dir, i_method, i_layer),
                    Form("%c %s layer %d;MC phase / pitch;Residual / pitch", 'X' + i_dir, methods[i_method], i_layer), 100, -.5, .5, 160, -1., 1.);
                vec_h2_res_reco[i_dir][i_method].emplace_back(Form("res_reco_d%d_m%d_k%d", i_dir, i_method, i_layer),
                    Form("%c %s layer %d;Reco phase / pitch;Residual / pitch", 'X' + i_dir, methods[i_method], i_layer), 100, -.5, .5, 160, -1., 1.);
                vec_h2_reco_true[i_dir][i_method].emplace_back(Form("reco_true_d%d_m%d_k%d", i_dir, i_method, i_layer),
                    Form("%c %s layer %d;MC phase / pitch;Reco phase / pitch", 'X' + i_dir, methods[i_method], i_layer), 100, -.5, .5, 100, -.5, .5);
                vec_h2_res_true[i_dir][i_method].back().SetDirectory(nullptr);
                vec_h2_res_reco[i_dir][i_method].back().SetDirectory(nullptr);
                vec_h2_reco_true[i_dir][i_method].back().SetDirectory(nullptr);
                for (int i_pop = 0; i_pop < 2; ++i_pop) {
                    vec_p_mean_true[i_dir][i_method][i_pop].emplace_back(Form("mean_true_d%d_m%d_p%d_k%d", i_dir, i_method, i_pop, i_layer), "", 100, -.5, .5);
                    vec_p_mean_reco[i_dir][i_method][i_pop].emplace_back(Form("mean_reco_d%d_m%d_p%d_k%d", i_dir, i_method, i_pop, i_layer), "", 100, -.5, .5);
                    vec_p_mean_true[i_dir][i_method][i_pop].back().SetDirectory(nullptr);
                    vec_p_mean_reco[i_dir][i_method][i_pop].back().SetDirectory(nullptr);
                }
            }
        }

    // ===== 3. 逐簇计算真实/重建条内相位及原始位置残差 =====
    TTree t_phase_data("phase_data", "Uncorrected layer residuals; positions mm, phases divided by pitch");
    int event = 0, direction = 0, layer = 0, population = 0, cluster_size = 0, active_strip_count = 0;
    double position = 0., truth = 0., residual = 0., true_phase = 0., reco_phase = 0., layer_charge = 0.;
    t_phase_data.Branch("event", &event);
    t_phase_data.Branch("direction", &direction);
    t_phase_data.Branch("method", &method);
    t_phase_data.Branch("layer", &layer);
    t_phase_data.Branch("population", &population); // 0=训练，1=验证。
    t_phase_data.Branch("cluster_size", &cluster_size);
    t_phase_data.Branch("layer_charge", &layer_charge);
    t_phase_data.Branch("active_strips", &active_strip_count);
    t_phase_data.Branch("position_mm", &position);
    t_phase_data.Branch("truth_mm", &truth);
    t_phase_data.Branch("residual_mm", &residual);
    t_phase_data.Branch("true_phase_pitch", &true_phase);
    t_phase_data.Branch("reco_phase_pitch", &reco_phase);
    for (Long64_t i_evt = 0; i_evt < t_clusters->GetEntries(); ++i_evt) {
        if (t_clusters->GetEntry(i_evt) <= 0)
            throw std::runtime_error("Cannot read position-phase cluster");
        // 电离位置重心没有读出条，不参与条内相位和单条/多条统计。
        if (method == 3) continue;
        int n_finite_layers = 0;
        for (double value : cluster_result->residual)
            if (std::isfinite(value))
                ++n_finite_layers;
        if (n_finite_layers < config.at("cuts").at("clusterMinTierCharge").get<int>())
            continue;
        event = cluster_result->event;
        direction = cluster_result->type;
        population = cluster_result->calibration ? 0 : 1;
        cluster_size = deconv_cluster->size;
        int n_single_layers = 0;
        for (layer = 0; layer < kLayers; ++layer) {
            position = cluster_result->position[layer];
            residual = cluster_result->residual[layer];
            if (!std::isfinite(position) || !std::isfinite(residual))
                continue;
            truth = cluster_result->trueB + cluster_result->trueK * cluster_result->z_vec[layer];
            true_phase = strip_phase_pitch(truth, pitch);
            reco_phase = strip_phase_pitch(position, pitch);
            layer_charge = deconv_cluster->chargetier[layer];
            active_strip_count = vec_active_strips->at(layer);
            n_single_layers += active_strip_count == 1;
            t_phase_data.Fill();
            auto& phase_stat = mat_phase_stats[direction][method][population][layer];
            ++phase_stat.events;
            phase_stat.single_strip += active_strip_count == 1;
            phase_stat.zero_strips += active_strip_count == 0;
            phase_stat.near_center += std::abs(reco_phase) < .05;
            phase_stat.outside_range += std::abs(residual / pitch) >= 1.;
            phase_stat.sum_res += residual;
            phase_stat.sum_res2 += residual * residual;
            const double vec_phase[]{true_phase, reco_phase};
            for (int i_phase = 0; i_phase < 2; ++i_phase) {
                phase_stat.sum_phase[i_phase] += vec_phase[i_phase];
                phase_stat.sum_phase2[i_phase] += vec_phase[i_phase] * vec_phase[i_phase];
                phase_stat.sum_product[i_phase] += vec_phase[i_phase] * residual;
            }
            vec_p_mean_true[direction][method][population][layer].Fill(true_phase, residual / pitch);
            vec_p_mean_reco[direction][method][population][layer].Fill(reco_phase, residual / pitch);
            if (population == 1) {
                vec_h2_res_true[direction][method][layer].Fill(true_phase, residual / pitch);
                vec_h2_res_reco[direction][method][layer].Fill(reco_phase, residual / pitch);
                vec_h2_reco_true[direction][method][layer].Fill(true_phase, reco_phase);
            }
        }
        ++mat_single_layer_counts[direction][method][population][n_single_layers];
    }
    t_clusters->ResetBranchAddresses();
    delete cluster_result;
    delete deconv_cluster;
    delete vec_active_strips;

    // ===== 4. 保存层统计，量化相位相关和均值起伏 =====
    TTree t_summary("summary", "Position phase diagnostics; residual statistics um");
    Long64_t events = 0, outside_range = 0, single_strip_events = 0, zero_strip_events = 0;
    int occupied_bins = 0;
    double bias = 0., standard_deviation = 0., rmse = 0., vec_correlation[2]{}, near_center_fraction = 0., phase_mean_span = 0.;
    double single_strip_fraction = 0.;
    t_summary.Branch("direction", &direction);
    t_summary.Branch("method", &method);
    t_summary.Branch("layer", &layer);
    t_summary.Branch("population", &population);
    t_summary.Branch("events", &events);
    t_summary.Branch("single_strip_events", &single_strip_events);
    t_summary.Branch("single_strip_fraction", &single_strip_fraction);
    t_summary.Branch("zero_strip_events", &zero_strip_events);
    t_summary.Branch("bias_um", &bias);
    t_summary.Branch("std_um", &standard_deviation);
    t_summary.Branch("rmse_um", &rmse);
    t_summary.Branch("true_phase_res_correlation", &vec_correlation[0]);
    t_summary.Branch("reco_phase_res_correlation", &vec_correlation[1]);
    t_summary.Branch("near_center_fraction", &near_center_fraction); // |重建相位/pitch|<0.05。
    t_summary.Branch("residual_outside_plot", &outside_range); // |res/pitch|>=1，仍计入统计和数据树。
    t_summary.Branch("occupied_reco_phase_bins", &occupied_bins); // 至少20个事件的相位 bin。
    t_summary.Branch("reco_phase_mean_span_um", &phase_mean_span);
    for (direction = 0; direction < 2; ++direction)
        for (method = 0; method < 3; ++method)
            for (population = 0; population < 2; ++population)
                for (layer = 0; layer < kLayers; ++layer) {
                    const auto& phase_stat = mat_phase_stats[direction][method][population][layer];
                    events = phase_stat.events;
                    single_strip_events = phase_stat.single_strip;
                    zero_strip_events = phase_stat.zero_strips;
                    single_strip_fraction = events ? double(single_strip_events) / events : std::numeric_limits<double>::quiet_NaN();
                    bias = standard_deviation = rmse = near_center_fraction = phase_mean_span = std::numeric_limits<double>::quiet_NaN();
                    vec_correlation[0] = vec_correlation[1] = std::numeric_limits<double>::quiet_NaN();
                    outside_range = phase_stat.outside_range;
                    occupied_bins = 0;
                    if (events) {
                        const double variance_sum = std::max(0., phase_stat.sum_res2 - phase_stat.sum_res * phase_stat.sum_res / events);
                        bias = phase_stat.sum_res / events * kMmToUm;
                        rmse = std::sqrt(phase_stat.sum_res2 / events) * kMmToUm;
                        near_center_fraction = double(phase_stat.near_center) / events;
                        if (events > 1)
                            standard_deviation = std::sqrt(variance_sum / (events - 1)) * kMmToUm;
                        for (int i_phase = 0; i_phase < 2; ++i_phase) {
                            const double phase_variance = phase_stat.sum_phase2[i_phase] - phase_stat.sum_phase[i_phase] * phase_stat.sum_phase[i_phase] / events;
                            if (phase_variance > 0. && variance_sum > 0.)
                                vec_correlation[i_phase] = (phase_stat.sum_product[i_phase] - phase_stat.sum_phase[i_phase] * phase_stat.sum_res / events) / std::sqrt(phase_variance * variance_sum);
                        }
                    }
                    const auto& p_profile = vec_p_mean_reco[direction][method][population][layer];
                    double minimum = std::numeric_limits<double>::infinity(), maximum = -minimum;
                    for (int i_bin = 1; i_bin <= p_profile.GetNbinsX(); ++i_bin)
                        if (p_profile.GetBinEntries(i_bin) >= 20) {
                            ++occupied_bins;
                            minimum = std::min(minimum, p_profile.GetBinContent(i_bin));
                            maximum = std::max(maximum, p_profile.GetBinContent(i_bin));
                        }
                    if (occupied_bins >= 2)
                        phase_mean_span = (maximum - minimum) * pitch * kMmToUm;
                    t_summary.Fill();
                }

    // ===== 5. 五层相位图合并为总画布，训练/验证曲线在同一层叠加 =====
    for (int i_method = 0; i_method < 3; ++i_method) {
        auto* dir_method = file_out.mkdir(methods[i_method]);
        for (int i_dir = 0; i_dir < 2; ++i_dir)
            for (int i_plot = 0; i_plot < 3; ++i_plot) {
                const char* plot_name = i_plot == 0 ? "res_vs_true_phase" : (i_plot == 1 ? "res_vs_reco_phase" : "reco_vs_true_phase");
                TCanvas c_phase(Form("%s_%c", plot_name, 'X' + i_dir), plot_name, 1500, 1000);
                c_phase.Divide(3, 2);
                TH1* h_training_curve = nullptr;
                TH1* h_validation_curve = nullptr;
                for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                    c_phase.cd(i_layer + 1);
                    gPad->SetRightMargin(.15);
                    auto& h2_map = i_plot == 0 ? vec_h2_res_true[i_dir][i_method][i_layer] : (i_plot == 1 ? vec_h2_res_reco[i_dir][i_method][i_layer] : vec_h2_reco_true[i_dir][i_method][i_layer]);
                    h2_map.SetStats(false);
                    h2_map.DrawCopy("COLZ");
                    if (i_plot < 2) {
                        for (int i_pop = 0; i_pop < 2; ++i_pop) {
                            auto& p_profile = i_plot == 0 ? vec_p_mean_true[i_dir][i_method][i_pop][i_layer] : vec_p_mean_reco[i_dir][i_method][i_pop][i_layer];
                            p_profile.SetLineColor(i_pop ? kRed + 1 : kBlue + 1);
                            p_profile.SetMarkerColor(i_pop ? kRed + 1 : kBlue + 1);
                            p_profile.SetMarkerStyle(i_pop ? 24 : 20);
                            p_profile.SetMarkerSize(.5);
                            auto* h_drawn = p_profile.DrawCopy("E1 SAME");
                            if (i_layer == 0) {
                                if (i_pop)
                                    h_validation_curve = h_drawn;
                                else
                                    h_training_curve = h_drawn;
                            }
                        }
                        TLine line_zero(-.5, 0., .5, 0.);
                        line_zero.SetLineStyle(2);
                        line_zero.DrawClone();
                    } else {
                        TLine line_identity(-.5, -.5, .5, .5);
                        line_identity.SetLineColor(kRed + 1);
                        line_identity.SetLineStyle(2);
                        line_identity.DrawClone();
                    }
                }
                c_phase.cd(6);
                TLatex text;
                text.SetNDC();
                text.SetTextSize(.04);
                text.DrawLatex(.08, .9, "Validation density; uncorrected positions");
                text.DrawLatex(.08, .8, "phase: offset from strip center / pitch");
                text.DrawLatex(.08, .7, "residual: reconstructed - MC truth");
                text.DrawLatex(.08, .6, Form("pitch = %g mm, at least %d valid layers", pitch,
                                           config.at("cuts").at("clusterMinTierCharge").get<int>()));
                text.DrawLatex(.08, .5, "All layers shown; single-strip counts in summary");
                if (i_plot < 2) {
                    TLegend legend(.08, .2, .9, .4);
                    legend.SetBorderSize(0);
                    legend.SetFillStyle(0);
                    legend.SetTextSize(.04);
                    legend.AddEntry(h_training_curve, "Training mean #pm standard error", "lp");
                    legend.AddEntry(h_validation_curve, "Validation mean #pm standard error", "lp");
                    legend.DrawClone();
                }
                dir_method->cd();
                c_phase.Write();
            }
    }
    file_out.cd();
    t_phase_data.Write();
    t_summary.Write();
    // 事例按方向独立计数，不把同一事例中的多个单条层重复累计为多个事例。
    TTree t_event_summary("event_summary", "Counts of events with 0 to 5 single-strip valid layers");
    int n_single_layers = 0;
    Long64_t selected_events = 0;
    double fraction = 0.;
    t_event_summary.Branch("direction", &direction);
    t_event_summary.Branch("method", &method);
    t_event_summary.Branch("population", &population);
    t_event_summary.Branch("single_layers", &n_single_layers);
    t_event_summary.Branch("events", &events);
    t_event_summary.Branch("selected_events", &selected_events);
    t_event_summary.Branch("fraction", &fraction);
    for (direction = 0; direction < 2; ++direction)
        for (method = 0; method < 3; ++method)
            for (population = 0; population < 2; ++population) {
                selected_events = 0;
                for (n_single_layers = 0; n_single_layers <= kLayers; ++n_single_layers)
                    selected_events += mat_single_layer_counts[direction][method][population][n_single_layers];
                for (n_single_layers = 0; n_single_layers <= kLayers; ++n_single_layers) {
                    events = mat_single_layer_counts[direction][method][population][n_single_layers];
                    fraction = selected_events ? double(events) / selected_events : std::numeric_limits<double>::quiet_NaN();
                    t_event_summary.Fill();
                }
            }
    t_event_summary.Write();
    TParameter<double>("pitch_mm", pitch).Write();
    TNamed("source_file", analysis_file).Write();
    TNamed("configuration", config_named->GetTitle()).Write();
    TParameter<double>("active_strip_charge_fraction", .01).Write();
    TNamed("scope", "Diagnostic only: raw layer residuals; no corrections; active strip has charge > 1% of layer positive total").Write();
    file_out.Close();
}
