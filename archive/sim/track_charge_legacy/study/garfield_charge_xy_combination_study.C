#include "../../../../analysis/sim/public/RootPlotUtils.h"
#include <TH1D.h>
#include <TProfile.h>
#include <TMath.h>
#include <TLatex.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TString.h>
#include <array>
#include <iostream>
#include <map>

namespace {
struct XYChargeEvent {
    bool is_calibration = false, is_success[2]{};
    std::array<double, 5> truth_ne{};
    std::array<double, 5> charge_ne[2]{};
};

// 相对当前目录展开 "."、".." 和重复分隔符，等价于绝对路径的词法规范化。
TString normalized_absolute_path(const char* path_entry) {
    TString full_path(path_entry);
    if (!full_path.BeginsWith("/"))
        full_path = TString::Format("%s/%s", gSystem->WorkingDirectory(), full_path.Data());
    std::vector<TString> vec_parts;
    TString current_part;
    for (int i_part = 0; i_part <= full_path.Length(); ++i_part) {
        const char ch = i_part < full_path.Length() ? full_path[i_part] : '/';
        if (ch != '/') {
            current_part += ch;
            continue;
        }
        if (current_part.Length() == 0 || current_part == ".")
            current_part.Clear();
        else if (current_part == "..") {
            if (!vec_parts.empty()) vec_parts.pop_back();
            current_part.Clear();
        } else {
            vec_parts.push_back(current_part);
            current_part.Clear();
        }
    }
    TString result_path;
    for (std::size_t i_part = 0; i_part < vec_parts.size(); ++i_part)
        result_path += TString::Format("/%s", vec_parts[i_part].Data());
    return result_path.Length() > 0 ? result_path : TString("/");
}

void split_absolute_path(const TString& path_entry, std::vector<TString>& vec_parts) {
    TString current_part;
    for (int i_part = 0; i_part <= path_entry.Length(); ++i_part) {
        const char ch = i_part < path_entry.Length() ? path_entry[i_part] : '/';
        if (ch != '/') {
            current_part += ch;
            continue;
        }
        if (current_part.Length() == 0 || current_part == ".")
            current_part.Clear();
        else if (current_part == "..") {
            if (!vec_parts.empty()) vec_parts.pop_back();
            current_part.Clear();
        } else {
            vec_parts.push_back(current_part);
            current_part.Clear();
        }
    }
}

TString relative_file_path(const TString& base_path, const TString& target_path) {
    std::vector<TString> vec_base_parts, vec_target_parts;
    split_absolute_path(normalized_absolute_path(base_path.Data()), vec_base_parts);
    split_absolute_path(normalized_absolute_path(target_path.Data()), vec_target_parts);
    std::size_t common_count = 0;
    while (common_count < vec_base_parts.size() && common_count < vec_target_parts.size() && vec_base_parts[common_count] == vec_target_parts[common_count])
        ++common_count;
    std::vector<TString> vec_relative_parts;
    for (std::size_t i_part = common_count; i_part < vec_base_parts.size(); ++i_part)
        vec_relative_parts.push_back("..");
    for (std::size_t i_part = common_count; i_part < vec_target_parts.size(); ++i_part)
        vec_relative_parts.push_back(vec_target_parts[i_part]);
    if (vec_relative_parts.empty())
        return TString(".");
    TString result_path;
    for (std::size_t i_part = 0; i_part < vec_relative_parts.size(); ++i_part)
        result_path += TString::Format("%s%s", i_part ? "/" : "", vec_relative_parts[i_part].Data());
    return result_path;
}
}

// 输入要求：garfield_total_charge_analysis 的五层结果，X/Y具有相同事件号和MC真值。
// 只使用GLS_signed，按事件号配对且两方向均成功、电荷有限；沿用源文件的训练/验证划分。
// 电荷为雪崩电子数；组合不另扣电荷均值、不截零、不重新求解波形，也不使用验证样本确定权重。
void garfield_charge_xy_combination_study(const char* analysis_file = "result/sim/microtpc/charge/track/wave_residual_mean/inclined_x0_y10/tau25ns/dt25ns/inclined_x0_y10_n1_tau25_25ns.root") {
    using namespace SimAnalysis;
    constexpr int kLayers = 5, kMethods = 5;
    const char* method_names[]{"X", "Y", "average", "layer_BLUE", "joint_BLUE"};
    const char* method_labels[]{"X only", "Y only", "(X+Y)/2", "Layer BLUE", "Joint charge BLUE"};
    const int method_colors[]{kBlue + 1, kOrange + 7, kGreen + 2, kMagenta + 1, kBlack};

    // ===== 1. 读取同一事件的真值和两方向GLS signed电荷 =====
    TFile file_input(analysis_file, "READ");
    auto* t_observations = file_input.Get<TTree>("waveforms");
    auto* t_charges = file_input.Get<TTree>("charges");
    if (file_input.IsZombie() || !t_observations || !t_charges) throw std::runtime_error("Missing charge analysis trees");
    int event_id = 0, axis = 0, method_id = 0;
    bool is_calibration = false, is_success = false;
    double truth_ne[kLayers]{}, charge_ne[kLayers]{};
    std::map<int, XYChargeEvent> events_by_id;
    t_observations->SetBranchStatus("*", 0);
    for (const char* name : {"event", "direction", "calibration", "truth_ne"}) t_observations->SetBranchStatus(name, 1);
    t_observations->SetBranchAddress("event", &event_id); t_observations->SetBranchAddress("direction", &axis);
    t_observations->SetBranchAddress("calibration", &is_calibration); t_observations->SetBranchAddress("truth_ne", truth_ne);
    for (Long64_t i_event = 0; i_event < t_observations->GetEntries(); ++i_event) {
        if (t_observations->GetEntry(i_event) <= 0) throw std::runtime_error("Cannot read charge truth");
        if (axis != 0) continue;
        auto& event_entry = events_by_id[event_id]; event_entry.is_calibration = is_calibration;
        std::copy(truth_ne, truth_ne + kLayers, event_entry.truth_ne.begin());
    }
    t_observations->ResetBranchAddresses();
    t_charges->SetBranchStatus("*", 0);
    for (const char* name : {"event", "direction", "method", "success", "charge_ne"}) t_charges->SetBranchStatus(name, 1);
    t_charges->SetBranchAddress("event", &event_id); t_charges->SetBranchAddress("direction", &axis);
    t_charges->SetBranchAddress("method", &method_id); t_charges->SetBranchAddress("success", &is_success);
    t_charges->SetBranchAddress("charge_ne", charge_ne);
    for (Long64_t i_event = 0; i_event < t_charges->GetEntries(); ++i_event) {
        if (t_charges->GetEntry(i_event) <= 0) throw std::runtime_error("Cannot read signed charge");
        if (method_id != 0 || !is_success) continue;
        if (!std::all_of(charge_ne, charge_ne + kLayers, [](double q) { return std::isfinite(q); })) continue;
        auto& event_entry = events_by_id.at(event_id); event_entry.is_success[axis] = true;
        std::copy(charge_ne, charge_ne + kLayers, event_entry.charge_ne[axis].begin());
    }
    t_charges->ResetBranchAddresses();
    int n_training = 0, n_validation = 0;
    for (const auto& event_pair : events_by_id) {
        const auto& event_entry = event_pair.second;
        if (!event_entry.is_success[0] || !event_entry.is_success[1]) continue;
        if (event_entry.is_calibration) ++n_training; else ++n_validation;
    }
    if (n_training < 2 || n_validation < 2) throw std::runtime_error("Insufficient paired charge events");

    // ===== 2. 训练电荷残差协方差，构建保持共同信号的线性组合 =====
    // 每行一个训练事件；前五列为X各层残差，后五列为Y各层残差，均为重建减MC真值。
    TMatrixD mat_training_res(n_training, 2 * kLayers);
    int i_row = 0;
    for (const auto& event_pair : events_by_id) {
        const auto& event_entry = event_pair.second;
        if (!event_entry.is_calibration || !event_entry.is_success[0] || !event_entry.is_success[1]) continue;
        for (int i_axis = 0; i_axis < 2; ++i_axis)
            for (int i_layer = 0; i_layer < kLayers; ++i_layer) mat_training_res(i_row, i_axis * kLayers + i_layer) = event_entry.charge_ne[i_axis][i_layer] - event_entry.truth_ne[i_layer];
        ++i_row;
    }
    const TMatrixD mat_v_charge = Covariance(mat_training_res); // 10×10，两方向及层间残差交叉协方差，电子数平方。
    const TMatrixD mat_r_charge = Correlation(mat_v_charge);
    const TVectorD vec_training_mean = Mean(mat_training_res);
    TMatrixD mat_b(2 * kLayers, kLayers); // 10×5，共同电荷的观测模型z=B*Q+res，B=[I;I]。
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) { mat_b(i_layer, i_layer) = 1.; mat_b(kLayers + i_layer, i_layer) = 1.; }
    TMatrixD mat_comb[kMethods]; // 每个M为5×10，将z=(QX,QY)映射到五层组合电荷。
    for (auto& mat_curve : mat_comb) mat_curve.ResizeTo(kLayers, 2 * kLayers);
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        mat_comb[0](i_layer, i_layer) = 1.; mat_comb[1](i_layer, kLayers + i_layer) = 1.;
        mat_comb[2](i_layer, i_layer) = mat_comb[2](i_layer, kLayers + i_layer) = .5;
        // 单层BLUE权重满足wX+wY=1，使用残差协方差，不使用含真实电荷涨落的电荷协方差。
        const double variance_difference = mat_v_charge(i_layer, i_layer) + mat_v_charge(kLayers + i_layer, kLayers + i_layer) - 2. * mat_v_charge(i_layer, kLayers + i_layer);
        if (!(variance_difference > 0.)) throw std::runtime_error("Degenerate X/Y charge difference");
        mat_comb[3](i_layer, i_layer) = (mat_v_charge(kLayers + i_layer, kLayers + i_layer) - mat_v_charge(i_layer, kLayers + i_layer)) / variance_difference;
        mat_comb[3](i_layer, kLayers + i_layer) = 1. - mat_comb[3](i_layer, i_layer);
    }
    // 完整组合利用10×10交叉协方差；可利用邻层的X-Y差分，但仍满足M*B=I。
    const auto gls = StableWhiten(mat_b, mat_v_charge);
    mat_comb[4] = gls.M;

    // ===== 3. 独立验证样本重建，保存逐事件组合电荷 =====
    // 输出按源条件保留层级，按逐条/总波形输入分别放在study/xy_charge_combination_strip或_total，避免original/corrected同名覆盖。
    // 输入要求：分析文件位于result/sim/microtpc/charge/track目录内。
    const TString charge_root("result/sim/microtpc/charge/track");
    TString relative_path = relative_file_path(charge_root, analysis_file);
    if (relative_path == "study")
        relative_path = ".";
    else if (relative_path.BeginsWith("study/"))
        relative_path.Remove(0, 6);
    const char* result_directory = file_input.Get<TTree>("strip_charges")
        ? "xy_charge_combination_strip" : "xy_charge_combination_total";
    const TString destination_path = TString::Format("%s/study/%s/%s", charge_root.Data(), result_directory, relative_path.Data());
    gSystem->mkdir(gSystem->DirName(destination_path.Data()), true);
    TFile file_output(destination_path.Data(), "RECREATE");
    if (file_output.IsZombie()) throw std::runtime_error("Cannot create X/Y combination result");
    TTree t_combinations("charges", "Paired validation events; method 0 X, 1 Y, 2 average, 3 layer BLUE, 4 joint charge BLUE");
    double layer_res[kLayers]{}, total_charge = 0., total_truth = 0., total_residual = 0.;
    t_combinations.Branch("event", &event_id); t_combinations.Branch("method", &method_id);
    t_combinations.Branch("truth_ne", truth_ne, "truth_ne[5]/D"); t_combinations.Branch("charge_ne", charge_ne, "charge_ne[5]/D");
    t_combinations.Branch("residual_ne", layer_res, "residual_ne[5]/D");
    t_combinations.Branch("total_truth_ne", &total_truth); t_combinations.Branch("total_charge_ne", &total_charge);
    t_combinations.Branch("total_residual_ne", &total_residual);
    TMatrixD mat_validation_truth(n_validation, kLayers + 1);
    TMatrixD mat_validation_res[kMethods];
    for (auto& mat_curve : mat_validation_res) mat_curve.ResizeTo(n_validation, kLayers + 1);
    i_row = 0;
    for (const auto& event_pair : events_by_id) {
        const auto& event_entry = event_pair.second;
        if (event_entry.is_calibration || !event_entry.is_success[0] || !event_entry.is_success[1]) continue;
        event_id = event_pair.first; total_truth = 0.;
        TVectorD z(2 * kLayers);
        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
            truth_ne[i_layer] = event_entry.truth_ne[i_layer]; total_truth += truth_ne[i_layer];
            mat_validation_truth(i_row, i_layer) = truth_ne[i_layer];
            z(i_layer) = event_entry.charge_ne[0][i_layer]; z(kLayers + i_layer) = event_entry.charge_ne[1][i_layer];
        }
        mat_validation_truth(i_row, kLayers) = total_truth;
        for (method_id = 0; method_id < kMethods; ++method_id) {
            const TVectorD vec_combined = mat_comb[method_id] * z;
            if (!Finite(vec_combined)) throw std::runtime_error("Nonfinite combined charge");
            total_charge = 0.;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                charge_ne[i_layer] = vec_combined(i_layer); layer_res[i_layer] = charge_ne[i_layer] - truth_ne[i_layer]; total_charge += charge_ne[i_layer];
                mat_validation_res[method_id](i_row, i_layer) = layer_res[i_layer];
            }
            total_residual = total_charge - total_truth;
            mat_validation_res[method_id](i_row, kLayers) = total_residual;
            t_combinations.Fill();
        }
        ++i_row;
    }

    // ===== 4. 总体偏差、分辨率及理论协方差与验证协方差 =====
    TTree t_summary("summary", "Validation statistics; layer -1 denotes sum of five layers");
    int layer_id = 0;
    double bias = 0., sd = 0., rmse = 0., predicted_sd = 0.;
    t_summary.Branch("method", &method_id); t_summary.Branch("layer", &layer_id); t_summary.Branch("events", &n_validation);
    t_summary.Branch("bias_ne", &bias); t_summary.Branch("std_ne", &sd); t_summary.Branch("rmse_ne", &rmse);
    t_summary.Branch("predicted_std_ne", &predicted_sd);
    double bias_values[kMethods][kLayers + 1]{}, sd_values[kMethods][kLayers + 1]{}, rmse_values[kMethods][kLayers + 1]{};
    for (method_id = 0; method_id < kMethods; ++method_id) {
        const TVectorD vec_mean = Mean(mat_validation_res[method_id]);
        const TMatrixD mat_covariance = Covariance(mat_validation_res[method_id]);
        const TMatrixD mat_predicted = mat_comb[method_id] * mat_v_charge * TMatrixD(TMatrixD::kTransposed, mat_comb[method_id]);
        mat_comb[method_id].Write(Form("M_%s", method_names[method_id]));
        mat_covariance.Write(Form("VchargeRes_validation_%s", method_names[method_id])); // 6×6，包含总电荷。
        mat_predicted.Write(Form("VchargeRes_predicted_%s", method_names[method_id])); // 5×5，逐层理论协方差。
        for (int i_layer = 0; i_layer <= kLayers; ++i_layer) {
            layer_id = i_layer == kLayers ? -1 : i_layer; bias = vec_mean(i_layer); sd = std::sqrt(std::max(0., mat_covariance(i_layer, i_layer)));
            double sum_squares = 0., variance = 0.;
            for (int i_event = 0; i_event < n_validation; ++i_event) sum_squares += mat_validation_res[method_id](i_event, i_layer) * mat_validation_res[method_id](i_event, i_layer);
            rmse = std::sqrt(sum_squares / n_validation);
            if (i_layer < kLayers) variance = mat_predicted(i_layer, i_layer);
            else for (int i_event = 0; i_event < kLayers; ++i_event) for (int j_layer = 0; j_layer < kLayers; ++j_layer) variance += mat_predicted(i_layer, j_layer);
            predicted_sd = std::sqrt(std::max(0., variance));
            bias_values[method_id][i_layer] = bias; sd_values[method_id][i_layer] = sd; rmse_values[method_id][i_layer] = rmse;
            t_summary.Fill();
            std::cout << method_names[method_id] << " layer=" << layer_id << " bias=" << bias << " SD=" << sd << " RMSE=" << rmse << '\n';
        }
    }

    // ===== 5. 各组合方法的真值电荷与残差二维图 =====
    // 显示范围只用于绘图，不改变统计；五种方法及五个物理层统一坐标与色标，总电荷单独确定。
    double charge_upper[2]{}, residual_radius[2]{}, density_peaks[2]{};
    for (int i_layer = 0; i_layer <= kLayers; ++i_layer) {
        const int i_group = i_layer == kLayers;
        std::vector<double> vec_values(n_validation);
        for (int i_event = 0; i_event < n_validation; ++i_event) vec_values[i_event] = mat_validation_truth(i_event, i_layer);
        double probability = .995, quantile = 0.;
        TMath::Quantiles(n_validation, 1, vec_values.data(), &quantile, &probability, false);
        charge_upper[i_group] = std::max(charge_upper[i_group], quantile);
        for (int i_method = 0; i_method < kMethods; ++i_method) {
            for (int i_event = 0; i_event < n_validation; ++i_event) vec_values[i_event] = mat_validation_res[i_method](i_event, i_layer);
            double probabilities[]{.16, .5, .84}, quantiles[3]{};
            TMath::Quantiles(n_validation, 3, vec_values.data(), quantiles, probabilities, false);
            const double scale = .5 * (quantiles[2] - quantiles[0]);
            residual_radius[i_group] = std::max(residual_radius[i_group], std::abs(quantiles[1]) + 5. * scale);
        }
    }
    for (int i_group = 0; i_group < 2; ++i_group) {
        charge_upper[i_group] = std::max(100., std::ceil(1.05 * charge_upper[i_group] / 100.) * 100.);
        residual_radius[i_group] = std::max(100., std::ceil(residual_radius[i_group] / 100.) * 100.);
    }
    for (int i_method = 0; i_method < kMethods; ++i_method)
        for (int i_layer = 0; i_layer <= kLayers; ++i_layer) {
            const int i_group = i_layer == kLayers;
            TH2D h2_density_probe("truth_residual_peak", "", 100, 0., charge_upper[i_group],
                           100, -residual_radius[i_group], residual_radius[i_group]);
            h2_density_probe.SetDirectory(nullptr);
            for (int i_event = 0; i_event < n_validation; ++i_event) h2_density_probe.Fill(mat_validation_truth(i_event, i_layer), mat_validation_res[i_method](i_event, i_layer));
            density_peaks[i_group] = std::max(density_peaks[i_group], h2_density_probe.GetMaximum());
        }
    for (int i_method = 0; i_method < kMethods; ++i_method) {
        TCanvas c_truth_residual(Form("truth_charge_vs_residual_%s", method_names[i_method]), "MC charge vs combination residual", 1500, 1000);
        c_truth_residual.Divide(3, 2);
        for (int i_layer = 0; i_layer <= kLayers; ++i_layer) {
            c_truth_residual.cd(i_layer + 1); gPad->SetLeftMargin(.16); gPad->SetRightMargin(.17); gPad->SetBottomMargin(.13);
            const int i_group = i_layer == kLayers;
            const std::string metric_title = i_layer == kLayers ? Form("Total: %s", method_labels[i_method]) : Form("Layer %d: %s", i_layer, method_labels[i_method]);
            TH2D h2_residual_hist(Form("truth_res_m%d_k%d", i_method, i_layer),
                           Form("%s;Q_{MC} [avalanche electrons];Q_{reco}-Q_{MC} [electrons];Events / bin", metric_title.c_str()),
                           100, 0., charge_upper[i_group], 100, -residual_radius[i_group], residual_radius[i_group]);
            h2_residual_hist.SetDirectory(nullptr); h2_residual_hist.SetStats(false);
            h2_residual_hist.SetMinimum(0.); h2_residual_hist.SetMaximum(std::max(1., density_peaks[i_group]));
            h2_residual_hist.GetXaxis()->SetTitleSize(.035); h2_residual_hist.GetYaxis()->SetTitleSize(.035);
            h2_residual_hist.GetYaxis()->SetTitleOffset(1.6); h2_residual_hist.GetZaxis()->SetTitleSize(.03);
            // 不设置Profile的残差范围，分箱均值保留纵轴显示范围外的样本。
            TProfile p_residual(Form("mean_profile_m%d_k%d", i_method, i_layer), "", 20, 0., charge_upper[i_group]);
            p_residual.SetDirectory(nullptr);
            int n_outside = 0;
            for (int i_event = 0; i_event < n_validation; ++i_event) {
                const double q = mat_validation_truth(i_event, i_layer), res = mat_validation_res[i_method](i_event, i_layer);
                h2_residual_hist.Fill(q, res); p_residual.Fill(q, res);
                if (q < 0. || q >= charge_upper[i_group] || res < -residual_radius[i_group] || res >= residual_radius[i_group]) ++n_outside;
            }
            h2_residual_hist.DrawCopy("COLZ");
            TGraphErrors g_means;
            g_means.SetName(Form("mean_res_m%d_k%d", i_method, i_layer));
            g_means.SetMarkerStyle(20); g_means.SetMarkerSize(.55); g_means.SetMarkerColor(kBlack); g_means.SetLineColor(kBlack);
            for (int i_bin = 1; i_bin <= p_residual.GetNbinsX(); ++i_bin) {
                if (p_residual.GetBinEntries(i_bin) == 0.) continue;
                const int i_point = g_means.GetN();
                g_means.SetPoint(i_point, p_residual.GetBinCenter(i_bin), p_residual.GetBinContent(i_bin));
                g_means.SetPointError(i_point, 0., p_residual.GetBinError(i_bin));
            }
            auto* g_mean_drawn = g_means.DrawClone("P SAME");
            TLegend legend_curves(.37, .77, .82, .85); legend_curves.SetBorderSize(0); legend_curves.SetFillStyle(0); legend_curves.SetTextSize(.025);
            legend_curves.AddEntry(g_mean_drawn, "Mean residual #pm mean error", "pe"); legend_curves.DrawClone();
            TLine line_zero(0., 0., charge_upper[i_group], 0.); line_zero.SetLineStyle(2); line_zero.DrawClone();
            TLatex tex_note; tex_note.SetNDC(); tex_note.SetTextSize(.027);
            tex_note.DrawLatex(.18, .86, Form("N = %d, outside = %d", n_validation, n_outside));
        }
        c_truth_residual.Write();
    }

    // ===== 6. 总画布与研究条件 =====
    TCanvas c_residual("charge_residual_comparison", "X/Y charge combination residuals", 1500, 1000);
    c_residual.Divide(3, 2);
    double radius = 1.;
    for (const auto& mat_curve : mat_validation_res) radius = std::max(radius, std::max(std::abs(mat_curve.Min()), std::abs(mat_curve.Max())));
    radius = std::ceil(radius / 100.) * 100.; // 完整覆盖验证残差，不截去长尾。
    for (int i_layer = 0; i_layer <= kLayers; ++i_layer) {
        c_residual.cd(i_layer + 1);
        std::array<TH1D, kMethods> h_residuals;
        double peak = 1.;
        for (int i_method = 0; i_method < kMethods; ++i_method) {
            auto& h_curve = h_residuals[i_method];
            h_curve.SetNameTitle(Form("res_m%d_k%d", i_method, i_layer), Form("%s;Q_{reco}-Q_{MC} [electrons];Events", i_layer == kLayers ? "Total charge" : Form("Layer %d", i_layer)));
            h_curve.SetBins(180, -radius, radius); h_curve.SetDirectory(nullptr); h_curve.SetStats(false); h_curve.SetLineColor(method_colors[i_method]); h_curve.SetLineWidth(2);
            for (int i_event = 0; i_event < n_validation; ++i_event) h_curve.Fill(mat_validation_res[i_method](i_event, i_layer));
            peak = std::max(peak, h_curve.GetMaximum());
        }
        TLegend legend_curves(.5, .64, .94, .9); legend_curves.SetBorderSize(0); legend_curves.SetFillStyle(0); legend_curves.SetTextSize(.025);
        for (int i_method = 0; i_method < kMethods; ++i_method) {
            h_residuals[i_method].SetMaximum(peak * 1.25);
            legend_curves.AddEntry(h_residuals[i_method].DrawCopy(i_method ? "HIST SAME" : "HIST"), method_labels[i_method], "l");
        }
        legend_curves.DrawClone();
    }
    c_residual.Write();
    TCanvas c_metrics("charge_resolution_comparison", "X/Y charge combination statistics", 1500, 500);
    c_metrics.Divide(3, 1);
    for (int i_metric = 0; i_metric < 3; ++i_metric) {
        c_metrics.cd(i_metric + 1); gPad->SetLeftMargin(.14);
        const char* metric_title = i_metric == 0 ? "Residual SD" : (i_metric == 1 ? "Residual RMSE" : "Mean residual");
        double value_low = 0., value_high = 0.;
        for (int i_method = 0; i_method < kMethods; ++i_method) for (int i_layer = 0; i_layer <= kLayers; ++i_layer) {
            const double value = i_metric == 0 ? sd_values[i_method][i_layer] : (i_metric == 1 ? rmse_values[i_method][i_layer] : bias_values[i_method][i_layer]);
            const double mean_error = i_metric == 2 ? sd_values[i_method][i_layer] / std::sqrt(n_validation) : 0.;
            value_low = std::min(value_low, value - mean_error); value_high = std::max(value_high, value + mean_error);
        }
        TH1D h_frame(Form("metric_axis_%d", i_metric), Form("%s;;%s [electrons]", metric_title, metric_title), 6, -.5, 5.5);
        h_frame.SetDirectory(nullptr); h_frame.SetStats(false);
        for (int i_layer = 0; i_layer <= kLayers; ++i_layer) h_frame.GetXaxis()->SetBinLabel(i_layer + 1, i_layer == kLayers ? "Total" : Form("Layer %d", i_layer));
        const double padding = std::max(1., .2 * (value_high - value_low)); h_frame.SetMinimum(i_metric == 2 ? value_low - padding : 0.); h_frame.SetMaximum(value_high + 2. * padding); h_frame.DrawCopy("AXIS");
        TLegend legend_curves(.17, .72, .88, .9); legend_curves.SetNColumns(2); legend_curves.SetBorderSize(0); legend_curves.SetFillStyle(0); legend_curves.SetTextSize(.025);
        for (int i_method = 0; i_method < kMethods; ++i_method) {
            TGraphErrors g_metric;
            g_metric.SetName(Form("metric%d_%s", i_metric, method_names[i_method])); g_metric.SetMarkerStyle(20 + i_method); g_metric.SetMarkerSize(.75);
            g_metric.SetMarkerColor(method_colors[i_method]); g_metric.SetLineColor(method_colors[i_method]);
            for (int i_layer = 0; i_layer <= kLayers; ++i_layer) {
                g_metric.SetPoint(i_layer, i_layer + (i_method - 2) * .06, i_metric == 0 ? sd_values[i_method][i_layer] : (i_metric == 1 ? rmse_values[i_method][i_layer] : bias_values[i_method][i_layer]));
                if (i_metric == 2) g_metric.SetPointError(i_layer, 0., sd_values[i_method][i_layer] / std::sqrt(n_validation));
            }
            legend_curves.AddEntry(g_metric.DrawClone("P SAME"), method_labels[i_method], "p");
        }
        if (i_metric == 2) { TLine line_zero(-.5, 0., 5.5, 0.); line_zero.SetLineStyle(2); line_zero.DrawClone(); }
        legend_curves.DrawClone();
    }
    c_metrics.Write();
    mat_v_charge.Write("VchargeRes_training_XY"); mat_r_charge.Write("RchargeRes_training_XY"); vec_training_mean.Write("charge_residual_mean_training"); mat_b.Write("B");
    t_combinations.Write(); t_summary.Write();
    TNamed("source_file", analysis_file).Write();
    if (auto* named_configuration = file_input.Get<TNamed>("configuration")) TNamed("source_configuration", named_configuration->GetTitle()).Write();
    TNamed("definition", "GLS signed charge-level combination, not joint waveform GLS; train-only centered MC residual covariance, X0..X4 then Y0..Y4; no extra bias subtraction or clipping; all methods evaluated on same paired validation events; layer=-1 is sum of combined layer charges; weights can be negative").Write();
    TNamed("truth_residual_display", "x=QMC, y=Qreco-QMC [electrons]; 100x100 bins; x upper=rounded 1.05*q99.5; y symmetric union of median +/-5*(q84-q16)/2; common axes/colors across all methods and physical layers, total separate; black points=20 truth bins, TProfile means and mean errors, no residual truncation; overflow pairs retained").Write();
    TNamed("methods", "0=X, 1=Y, 2=average, 3=layer BLUE, 4=joint charge BLUE; metrics bias/SD/RMSE [avalanche electrons]; bias graph errors are validation SE with weights held fixed").Write();
    TParameter<int>("training_events", n_training).Write(); TParameter<int>("validation_events", n_validation).Write();
    file_output.Close();
    std::cout << "Saved X/Y charge combination: " << destination_path << std::endl;
}
