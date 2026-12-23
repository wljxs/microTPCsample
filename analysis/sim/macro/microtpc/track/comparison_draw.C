#include <Rtypes.h>
// clang-format off
R__LOAD_LIBRARY(analysis/sim/beamlib/build/libBeamAnalysisLib.so)
// clang-format on
#include "../../../beamlib/include/Event/DataModel.h"
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TMath.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TString.h>
#include <TTree.h>
#include <TVectorD.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <nlohmann/json.hpp>
#include <stdexcept>
#include <string>
#include <sys/stat.h>
#include <vector>

namespace {
constexpr double kMmToUm = 1000.;

// 每个点对应一个方向、电荷方法和径迹拟合；layer>=0 时表示未拟合的层残差。
struct ComparisonPoint {
    int direction = 0, method = 0, fit = -1, layer = -1, quantity = 0, events = 0;
    int gaussian_status = -1;
    double bias = std::numeric_limits<double>::quiet_NaN(), standard_deviation = bias, rmse = bias;
    double gaussian_mean = bias, gaussian_mean_error = bias, gaussian_sigma = bias, gaussian_sigma_error = bias;
};

struct ComparisonResult {
    std::string source_file, input_file, electronics_key, electronics_label;
    double theta = 0., phi = 0., sample_dt = 0., tau = 0.;
    double vec_projected_angle[2]{}; // 入射角的 X/Y 投影，deg。
    std::vector<ComparisonPoint> vec_points;
};

// 相对当前目录展开 "."、".." 和重复分隔符，等价于绝对路径的词法规范化。
TString normalized_absolute_path(const char* path) {
    TString full_path(path);
    if (!full_path.BeginsWith("/"))
        full_path = TString::Format("%s/%s", gSystem->WorkingDirectory(), full_path.Data());
    std::vector<TString> vec_parts;
    TString current_part;
    for (int i_char = 0; i_char <= full_path.Length(); ++i_char) {
        const char ch = i_char < full_path.Length() ? full_path[i_char] : '/';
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
    TString normalized;
    for (std::size_t i_char = 0; i_char < vec_parts.size(); ++i_char)
        normalized += TString::Format("/%s", vec_parts[i_char].Data());
    return normalized.Length() > 0 ? normalized : TString("/");
}

void collect_analysis_files(const TString& dir_condition, const TString& destination, std::vector<TString>& vec_files) {
    void* dir_handle = gSystem->OpenDirectory(dir_condition.Data());
    if (!dir_handle)
        return;
    const char* entry_name = nullptr;
    while ((entry_name = gSystem->GetDirEntry(dir_handle))) {
        const TString entry_string(entry_name);
        if (entry_string == "." || entry_string == "..")
            continue;
        const TString path = TString::Format("%s/%s", dir_condition.Data(), entry_name);
        FileStat_t file_info;
        if (gSystem->GetPathInfo(path.Data(), file_info) != 0)
            continue;
        if (S_ISDIR(file_info.fMode)) {
            collect_analysis_files(path, destination, vec_files);
            continue;
        }
        if (!S_ISREG(file_info.fMode))
            continue;
        const TString base_name(gSystem->BaseName(path.Data()));
        const int dot_pos = base_name.Last('.');
        const TString extension = dot_pos >= 0 ? TString(base_name.Data() + dot_pos) : TString("");
        const TString stem(base_name.Data(), dot_pos >= 0 ? dot_pos : base_name.Length());
        if (extension != ".root" || stem == "comparison" ||
            (stem.Length() >= 5 && TString(stem.Data() + stem.Length() - 5) == "_draw") ||
            normalized_absolute_path(path.Data()) == destination)
            continue;
        vec_files.push_back(path);
    }
    gSystem->FreeDirectory(dir_handle);
}
} // namespace

// 要求：目录内为新版单组分析及对应的 _draw.root，后者包含 Gaussian mean/sigma 和拟合状态。
// 电子学比较按相同 inputFile 分组，角度比较按相同 electronics 分组；其他分析条件由调用者保证一致。
// 分采样间隔的数值成形时间比较要求单分量核，同组除 tau 外的核参数一致。
// 各条件使用自身有效验证样本，不跨条件求交、不重新拟合；位置 um、角度 deg。
void comparison_draw(const char* analysis_directory = "result/sim/microtpc/track_analysis_simple",
                     const char* output_file = nullptr) {
    // ===== 1. 查找单组结果，读取电子学配置和已有统计 =====
    const TString destination = output_file ? TString(output_file)
                                           : TString::Format("%s/comparison.root", analysis_directory);
    std::vector<TString> vec_sources;
    collect_analysis_files(analysis_directory, normalized_absolute_path(destination.Data()), vec_sources);
    std::sort(vec_sources.begin(), vec_sources.end());
    if (vec_sources.empty())
        throw std::runtime_error("No analysis ROOT files in comparison directory");

    std::vector<ComparisonResult> vec_results;
    std::map<std::string, std::vector<int>> electronics_groups, angle_groups;
    std::map<std::string, std::vector<int>> sampling_groups, projected_x_groups, projected_y_groups;
    for (const auto& source_file : vec_sources) {
        TFile file_in(source_file.Data(), "READ");
        auto* config_named = file_in.Get<TNamed>("configuration");
        auto* t_clusters = file_in.Get<TTree>("clusters");
        auto* param_theta = file_in.Get<TParameter<double>>("theta_deg");
        auto* param_phi = file_in.Get<TParameter<double>>("phi_deg");
        if (file_in.IsZombie() || !config_named || !t_clusters || !param_theta || !param_phi)
            throw std::runtime_error("Missing new-format analysis data: " + std::string(source_file.Data()));
        const auto config = nlohmann::json::parse(config_named->GetTitle());
        const auto& electronics = config.at("electronics");
        ComparisonResult result;
        result.source_file = source_file.Data();
        result.input_file = config.at("inputFile").get<std::string>();
        result.theta = param_theta->GetVal();
        result.phi = param_phi->GetVal();
        result.sample_dt = electronics.at("sampleInterval").get<double>();
        result.tau = electronics.at("components").at(0).at("tau").get<double>();
        // tan(theta_X)=tan(theta)*cos(phi)，tan(theta_Y)=tan(theta)*sin(phi)。
        const double deg_to_rad = TMath::DegToRad();
        result.vec_projected_angle[0] = std::atan(std::tan(result.theta * deg_to_rad) * std::cos(result.phi * deg_to_rad)) / deg_to_rad;
        result.vec_projected_angle[1] = std::atan(std::tan(result.theta * deg_to_rad) * std::sin(result.phi * deg_to_rad)) / deg_to_rad;
        for (double& angle : result.vec_projected_angle)
            if (std::abs(angle) < 1.e-10)
                angle = 0.; // 消除 cos(90 deg) 等产生的舍入尾数。
        result.electronics_key = electronics.dump();
        for (const auto& component : electronics.at("components")) {
            if (!result.electronics_label.empty())
                result.electronics_label += "; ";
            result.electronics_label += Form("n%d #tau=%g w=%g", component.at("n").get<int>(),
                                            component.at("tau").get<double>(), component.at("weight").get<double>());
        }
        result.electronics_label = Form("#splitline{%s}{#Deltat=%g ns}", result.electronics_label.c_str(),
                                       electronics.at("sampleInterval").get<double>());
        TString source_stem(gSystem->BaseName(source_file.Data()));
        const int source_extension = source_stem.Last('.');
        if (source_extension > 0)
            source_stem.Remove(source_extension);
        const TString drawing_path = TString::Format("%s/%s_draw.root", gSystem->DirName(source_file.Data()), source_stem.Data());
        TFile file_drawing(drawing_path.Data(), "READ");
        auto* t_stats = file_drawing.Get<TTree>("summary");
        if (file_drawing.IsZombie() || !t_stats)
            throw std::runtime_error("Missing drawing summary: " + std::string(drawing_path.Data()));
        ComparisonPoint point;
        t_stats->SetBranchAddress("direction", &point.direction);
        t_stats->SetBranchAddress("method", &point.method);
        t_stats->SetBranchAddress("fit", &point.fit);
        t_stats->SetBranchAddress("quantity", &point.quantity);
        t_stats->SetBranchAddress("events", &point.events);
        t_stats->SetBranchAddress("bias", &point.bias);
        t_stats->SetBranchAddress("std", &point.standard_deviation);
        t_stats->SetBranchAddress("rmse", &point.rmse);
        t_stats->SetBranchAddress("gaussian_mean", &point.gaussian_mean);
        t_stats->SetBranchAddress("gaussian_mean_error", &point.gaussian_mean_error);
        t_stats->SetBranchAddress("gaussian_sigma", &point.gaussian_sigma);
        t_stats->SetBranchAddress("gaussian_sigma_error", &point.gaussian_sigma_error);
        t_stats->SetBranchAddress("gaussian_status", &point.gaussian_status);
        for (Long64_t i_evt = 0; i_evt < t_stats->GetEntries(); ++i_evt) {
            if (t_stats->GetEntry(i_evt) <= 0)
                throw std::runtime_error("Cannot read drawing summary");
            result.vec_points.push_back(point);
        }
        t_stats->ResetBranchAddresses();

        // ===== 2. 用验证簇统计五层残差，不做层残差 Gaussian 拟合 =====
        auto* param_method_count = file_in.Get<TParameter<int>>("n_methods");
        const int n_methods = param_method_count ? param_method_count->GetVal() : 3;
        std::vector<double> vec_layer_res[2][4][5];
        int method = 0;
        ClusterResidual* cluster_result = nullptr;
        t_clusters->SetBranchAddress("method", &method);
        t_clusters->SetBranchAddress("result", &cluster_result);
        TVectorD* vec_position_bias[2][4];
        for (int i_dir = 0; i_dir < 2; ++i_dir)
            for (int i_method = 0; i_method < n_methods; ++i_method)
                vec_position_bias[i_dir][i_method] = file_in.Get<TVectorD>(Form("position_bias_%d_%d", i_dir, i_method));
        for (Long64_t i_evt = 0; i_evt < t_clusters->GetEntries(); ++i_evt) {
            if (t_clusters->GetEntry(i_evt) <= 0)
                throw std::runtime_error("Cannot read validation cluster");
            if (cluster_result->calibration)
                continue;
            for (int i_layer = 0; i_layer < 5; ++i_layer) {
                const double bias = (*vec_position_bias[cluster_result->type][method])(i_layer);
                if (std::isfinite(cluster_result->residual[i_layer]) && std::isfinite(bias))
                    vec_layer_res[cluster_result->type][method][i_layer].push_back((cluster_result->residual[i_layer] - bias) * kMmToUm);
            }
        }
        t_clusters->ResetBranchAddresses();
        delete cluster_result;
        for (int i_dir = 0; i_dir < 2; ++i_dir)
            for (int i_method = 0; i_method < n_methods; ++i_method)
                for (int i_layer = 0; i_layer < 5; ++i_layer) {
                    const auto& vec_res = vec_layer_res[i_dir][i_method][i_layer];
                    ComparisonPoint layer_point;
                    layer_point.direction = i_dir;
                    layer_point.method = i_method;
                    layer_point.layer = i_layer;
                    layer_point.events = vec_res.size();
                    if (!vec_res.empty()) {
                        layer_point.bias = TMath::Mean(vec_res.begin(), vec_res.end());
                        double squares = 0.;
                        for (double value : vec_res)
                            squares += value * value;
                        layer_point.rmse = std::sqrt(squares / vec_res.size());
                    }
                    if (vec_res.size() > 1)
                        layer_point.standard_deviation = TMath::StdDev(vec_res.begin(), vec_res.end());
                    result.vec_points.push_back(layer_point);
                }
        electronics_groups[result.input_file].push_back(vec_results.size());
        angle_groups[result.electronics_key].push_back(vec_results.size());
        sampling_groups[result.input_file + Form("|dt=%g", result.sample_dt)].push_back(vec_results.size());
        // 固定另一投影角；六位小数仅用于将浮点舍入相同的角度归入同组。
        projected_x_groups[result.electronics_key + Form("|Y=%.6f", result.vec_projected_angle[1])].push_back(vec_results.size());
        projected_y_groups[result.electronics_key + Form("|X=%.6f", result.vec_projected_angle[0])].push_back(vec_results.size());
        vec_results.push_back(std::move(result));
        std::cout << "Read " << source_file << std::endl;
    }

    // ===== 3. 保存统一统计树，记录每个点的来源和物理条件 =====
    gSystem->mkdir(gSystem->DirName(destination.Data()), true);
    TFile file_out(destination.Data(), "RECREATE");
    if (file_out.IsZombie())
        throw std::runtime_error("Cannot create comparison output");
    TTree t_summary("summary", "Own validation samples; position um, angle deg");
    std::string source_file, input_file, electronics_label;
    double theta = 0., phi = 0., theta_x = 0., theta_y = 0., sample_dt = 0.;
    ComparisonPoint point;
    t_summary.Branch("source_file", &source_file);
    t_summary.Branch("input_file", &input_file);
    t_summary.Branch("electronics", &electronics_label);
    t_summary.Branch("theta_deg", &theta);
    t_summary.Branch("phi_deg", &phi);
    t_summary.Branch("theta_X_deg", &theta_x);
    t_summary.Branch("theta_Y_deg", &theta_y);
    t_summary.Branch("sample_dt_ns", &sample_dt);
    t_summary.Branch("direction", &point.direction);
    t_summary.Branch("method", &point.method);
    t_summary.Branch("fit", &point.fit);
    t_summary.Branch("layer", &point.layer);
    t_summary.Branch("quantity", &point.quantity);
    t_summary.Branch("events", &point.events);
    t_summary.Branch("bias", &point.bias);
    t_summary.Branch("std", &point.standard_deviation);
    t_summary.Branch("rmse", &point.rmse);
    t_summary.Branch("gaussian_mean", &point.gaussian_mean);
    t_summary.Branch("gaussian_mean_error", &point.gaussian_mean_error);
    t_summary.Branch("gaussian_sigma", &point.gaussian_sigma);
    t_summary.Branch("gaussian_sigma_error", &point.gaussian_sigma_error);
    t_summary.Branch("gaussian_status", &point.gaussian_status);
    for (const auto& result : vec_results) {
        source_file = result.source_file;
        input_file = result.input_file;
        electronics_label = result.electronics_label;
        theta = result.theta;
        phi = result.phi;
        theta_x = result.vec_projected_angle[0];
        theta_y = result.vec_projected_angle[1];
        sample_dt = result.sample_dt;
        for (const auto& saved : result.vec_points) {
            point = saved;
            t_summary.Fill();
        }
    }

    // ===== 4. 保留总比较，增加独立采样间隔和投影角画布 =====
    const char* method_labels[]{"GLS signed", "GLS clipped", "NNLS", "Avalanche centroid"};
    const char* fit_labels[]{"GLS", "L/Q"};
    const char* group_names[]{"GLS_signed", "nonnegative"};
    const int colors[]{kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 2};
    const char* directory_names[]{"electronics_comparison", "angle_comparison", "electronics_by_sampling",
                                 "angle_X_comparison", "angle_Y_comparison"};
    const std::map<std::string, std::vector<int>>* comparison_groups[]{
        &electronics_groups, &angle_groups, &sampling_groups, &projected_x_groups, &projected_y_groups};
    for (int i_mode = 0; i_mode < 5; ++i_mode) {
        const bool is_projected = i_mode >= 3;
        const bool is_numerical = is_projected || i_mode == 2;
        const bool is_angles = i_mode == 1 || is_projected;
        const int axis = i_mode == 4 ? 1 : 0;
        auto* comparison_dir = file_out.mkdir(directory_names[i_mode]);
        for (const auto& group_entry : *comparison_groups[i_mode]) {
            const std::vector<int>& vec_group = group_entry.second;
            // 单点的投影角组留在原总比较中；扫描画布至少需要两个不同入射条件。
            if (is_projected && vec_group.size() < 2)
                continue;
            auto vec_cases = vec_group;
            if (is_angles || i_mode == 2)
                std::sort(vec_cases.begin(), vec_cases.end(), [&](int a, int b) {
                    if (i_mode == 2)
                        return vec_results[a].tau < vec_results[b].tau;
                    if (is_projected)
                        return vec_results[a].vec_projected_angle[axis] < vec_results[b].vec_projected_angle[axis];
                    return vec_results[a].theta != vec_results[b].theta ? vec_results[a].theta < vec_results[b].theta
                                                               : vec_results[a].phi < vec_results[b].phi;
                });
            const auto& first_result = vec_results[vec_cases.front()];
            TDirectory* dir_parent = comparison_dir;
            if (i_mode >= 2) {
                const std::string sampling_name = Form("sample%gns", first_result.sample_dt);
                dir_parent = comparison_dir->GetDirectory(sampling_name.c_str());
                if (!dir_parent)
                    dir_parent = comparison_dir->mkdir(sampling_name.c_str());
            }
            if (is_projected) {
                const std::string fixed_angle = Form("fixed_%c%gdeg", axis ? 'X' : 'Y', first_result.vec_projected_angle[1 - axis]);
                auto* fixed_dir = dir_parent->GetDirectory(fixed_angle.c_str());
                if (!fixed_dir)
                    fixed_dir = dir_parent->mkdir(fixed_angle.c_str());
                dir_parent = fixed_dir;
            }
            TString directory_name(gSystem->BaseName(first_result.source_file.c_str()));
            const int directory_extension = directory_name.Last('.');
            if (directory_extension > 0)
                directory_name.Remove(directory_extension);
            auto* dir_condition = dir_parent->mkdir(directory_name.Data());
            dir_condition->cd();
            TNamed("condition", is_angles ? first_result.electronics_label.c_str() : first_result.input_file.c_str()).Write();
            if (i_mode >= 2)
                TParameter<double>("sample_dt_ns", first_result.sample_dt).Write();
            if (is_projected)
                TParameter<double>(axis ? "fixed_theta_X_deg" : "fixed_theta_Y_deg", first_result.vec_projected_angle[1 - axis]).Write();
            for (int i_group = 0; i_group < 2; ++i_group)
                for (int i_plot = 0; i_plot < (is_projected ? 2 : 4); ++i_plot) {
                    const bool is_layers = i_plot >= 2;
                    const char* metric = is_layers ? (i_plot == 2 ? "layers_X" : "layers_Y")
                                                : (i_plot == 0 ? "gaussian_mean" : "gaussian_sigma");
                    const std::string title = is_projected
                        ? Form("theta_%c scan, theta_%c=%g deg, sample %g ns", axis ? 'Y' : 'X', axis ? 'X' : 'Y',
                               first_result.vec_projected_angle[1 - axis], first_result.sample_dt)
                        : (i_mode == 2 ? Form("Electronics comparison, sample %g ns", first_result.sample_dt) : metric);
                    TCanvas c_scan(Form("%s_%s", group_names[i_group], metric), title.c_str(), 1600, 1200);
                    c_scan.Divide(is_layers ? 3 : 2, 2);
                    for (int i_pad = 0; i_pad < (is_layers ? 6 : 4); ++i_pad) {
                        const bool is_track = !is_layers || i_pad == 5;
                        const int i_dir = is_layers ? i_plot - 2 : i_pad % 2;
                        const int i_quantity = is_layers ? 0 : i_pad / 2;
                        const int i_layer = is_track ? -1 : i_pad;
                        const bool is_mean = !is_layers && i_plot == 0;
                        c_scan.cd(i_pad + 1);
                        gPad->SetBottomMargin(.22);
                        gPad->SetLeftMargin(.15);
                        TGraphErrors g_scan[4][2];
                        double low = std::numeric_limits<double>::infinity();
                        double high = -std::numeric_limits<double>::infinity();
                        for (int i_case = 0; i_case < int(vec_cases.size()); ++i_case) {
                            for (const auto& saved : vec_results[vec_cases[i_case]].vec_points) {
                                if (saved.direction != i_dir || saved.quantity != i_quantity || saved.layer != i_layer ||
                                    (i_group == 0 ? saved.method != 0 : saved.method == 0) ||
                                    (is_track && saved.gaussian_status != 0 && saved.gaussian_status != -3))
                                    continue;
                                const double value = is_track ? (is_mean ? saved.gaussian_mean : saved.gaussian_sigma)
                                                           : saved.standard_deviation;
                                const double error = is_track ? (is_mean ? saved.gaussian_mean_error : saved.gaussian_sigma_error) : 0.;
                                if (!std::isfinite(value) || !std::isfinite(error))
                                    continue;
                                auto& g_curve = g_scan[saved.method][is_track ? saved.fit : 0];
                                const int n = g_curve.GetN();
                                const auto& result = vec_results[vec_cases[i_case]];
                                const double x = is_projected ? result.vec_projected_angle[axis] : (i_mode == 2 ? result.tau : i_case);
                                g_curve.SetPoint(n, x, value);
                                g_curve.SetPointError(n, 0., error);
                                low = std::min(low, value - error);
                                high = std::max(high, value + error);
                            }
                        }
                        // 投影扫描使用实际角度，并且只连接另一投影角固定的同组点。
                        // 固定采样间隔时按实际 tau 排列；原总比较仍逐项标出完整条件。
                        const bool is_populated = std::isfinite(low) && std::isfinite(high);
                        const double span = is_populated ? std::max(high - low, std::max(std::abs(high) * .2, .01)) : 1.;
                        const char* y_title = !is_track ? "Layer residual SD [#mum]"
                                                   : (is_mean ? (i_quantity ? "Gaussian mean [deg]" : "Gaussian mean [#mum]")
                                                           : (i_quantity ? "Gaussian #sigma [deg]" : "Gaussian #sigma [#mum]"));
                        const double x_low = is_projected ? vec_results[vec_cases.front()].vec_projected_angle[axis] - 1.
                                                      : (i_mode == 2 ? vec_results[vec_cases.front()].tau - 1. : -.5);
                        const double x_high = is_projected ? vec_results[vec_cases.back()].vec_projected_angle[axis] + 1.
                                                       : (i_mode == 2 ? vec_results[vec_cases.back()].tau + 1. : vec_cases.size() - .5);
                        const std::string x_title = is_projected ? Form("Projected incidence angle #theta_{%c} [deg]", axis ? 'Y' : 'X')
                                                             : (i_mode == 2 ? "Shaping time #tau [ns]" : (is_angles ? "Incidence condition" : "Electronics setting"));
                        std::string pad_title = Form("%c %s", 'X' + i_dir,
                                                    is_track ? (i_quantity ? "angle" : "microTPC position") : Form("layer %d", i_layer));
                        if (i_mode >= 2)
                            pad_title += Form(", #Deltat=%g ns", first_result.sample_dt);
                        if (is_projected)
                            pad_title += Form(", #theta_{%c}=%g deg", axis ? 'X' : 'Y', first_result.vec_projected_angle[1 - axis]);
                        TH1D h_frame(Form("frame_%d", i_pad), Form("%s;%s;%s", pad_title.c_str(), x_title.c_str(), y_title),
                                   vec_cases.size(), x_low, x_high);
                        h_frame.SetDirectory(nullptr);
                        h_frame.SetStats(false);
                        h_frame.SetMinimum(is_populated ? (is_mean ? low - .2 * span : std::max(0., low - .2 * span)) : 0.);
                        h_frame.SetMaximum(is_populated ? high + span : 1.);
                        h_frame.GetXaxis()->SetLabelSize(.025);
                        h_frame.GetYaxis()->SetTitleOffset(1.5);
                        if (is_numerical)
                            h_frame.GetXaxis()->SetNdivisions(i_mode == 2 ? 510 : 505);
                        else
                            for (int i_case = 0; i_case < int(vec_cases.size()); ++i_case) {
                                const auto& result = vec_results[vec_cases[i_case]];
                                h_frame.GetXaxis()->SetBinLabel(i_case + 1, is_angles ? Form("#splitline{#theta=%g deg}{#phi=%g deg}", result.theta, result.phi)
                                                                              : result.electronics_label.c_str());
                            }
                        h_frame.DrawCopy("AXIS");
                        TLegend legend(.16, .61, .89, .88);
                        legend.SetNColumns(is_track ? 2 : 1);
                        legend.SetTextFont(42);
                        legend.SetTextSize(.025);
                        legend.SetBorderSize(0);
                        legend.SetFillStyle(0);
                        legend.SetMargin(.12);
                        for (int i_method = i_group ? 1 : 0; i_method < (i_group ? 4 : 1); ++i_method)
                            for (int i_fit = 0; i_fit < (is_track ? 2 : 1); ++i_fit) {
                                auto& g_curve = g_scan[i_method][i_fit];
                                if (g_curve.GetN() == 0)
                                    continue;
                                g_curve.SetName(Form("d%d_q%d_m%d_f%d_layer%d", i_dir, i_quantity, i_method, i_fit, i_layer));
                                g_curve.SetLineColor(colors[i_method]);
                                g_curve.SetMarkerColor(colors[i_method]);
                                g_curve.SetMarkerStyle(i_fit ? 24 : 20);
                                g_curve.SetMarkerSize(1.1);
                                g_curve.SetLineWidth(2);
                                auto* curve_drawn = g_curve.DrawClone(is_numerical ? "LP SAME" : "P SAME");
                                legend.AddEntry(curve_drawn, is_track ? Form("%s / %s", method_labels[i_method], fit_labels[i_fit]) : method_labels[i_method], "p");
                            }
                        if (is_populated)
                            legend.DrawClone();
                        else {
                            TLatex text;
                            text.SetNDC();
                            text.SetTextSize(.035);
                            text.DrawLatex(.18, .5, is_track ? "No successful Gaussian fits" : "No valid layer statistics");
                        }
                    }
                    dir_condition->cd();
                    c_scan.Write();
                }
        }
    }
    // ===== 5. 保存统计树 =====
    file_out.cd();
    t_summary.Write();
    TNamed("gaussian_status_definition", "0=successful Gaussian fit; -3=method 3 zero-layer-RMS direction skipped, mean/sigma=0 placeholders included in graphs; other statuses omitted from Gaussian graphs").Write();
    file_out.Close();
    std::cout << "Saved " << destination << std::endl;
}
