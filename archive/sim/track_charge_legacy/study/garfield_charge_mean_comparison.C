#include "../../../../analysis/sim/public/RootPlotUtils.h"
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TMultiGraph.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TString.h>
#include <map>
#include <nlohmann/json.hpp>
#include <sys/stat.h>

namespace {
struct ChargeMeanPoint {
    int direction = 0, method = 0, layer = 0, quantity = 0, events = 0, gaussian_status = -1;
    double bias = 0., sd = 0., rmse = 0., gaussian_mean = 0., gaussian_sigma = 0.;
    double gaussian_mean_error = 0., gaussian_sigma_error = 0., correlation = 0.;
};
struct ChargeMeanCondition {
    std::string condition_name, input_file;
    double sample_dt = 0., tau = 0.;
    std::vector<ChargeMeanPoint> points[2]; // 扣均值前、扣均值后；只比较绝对电荷残差。
};

// 相对当前目录展开 "."、".." 和重复分隔符，等价于绝对路径的词法规范化。
TString normalized_absolute_path(const char* path_entry) {
    TString full_path(path_entry);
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
    TString result_path;
    for (std::size_t i_char = 0; i_char < vec_parts.size(); ++i_char)
        result_path += TString::Format("/%s", vec_parts[i_char].Data());
    return result_path.Length() > 0 ? result_path : TString("/");
}

void split_absolute_path(const TString& path_entry, std::vector<TString>& vec_parts) {
    TString current_part;
    for (int i_char = 0; i_char <= path_entry.Length(); ++i_char) {
        const char ch = i_char < path_entry.Length() ? path_entry[i_char] : '/';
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

TString relative_path(const TString& base_path, const TString& target_path) {
    std::vector<TString> vec_base_parts, vec_target_parts;
    split_absolute_path(normalized_absolute_path(base_path.Data()), vec_base_parts);
    split_absolute_path(normalized_absolute_path(target_path.Data()), vec_target_parts);
    std::size_t n_common = 0;
    while (n_common < vec_base_parts.size() && n_common < vec_target_parts.size() && vec_base_parts[n_common] == vec_target_parts[n_common])
        ++n_common;
    std::vector<TString> vec_relative_parts;
    for (std::size_t i_char = n_common; i_char < vec_base_parts.size(); ++i_char)
        vec_relative_parts.push_back("..");
    for (std::size_t i_char = n_common; i_char < vec_target_parts.size(); ++i_char)
        vec_relative_parts.push_back(vec_target_parts[i_char]);
    if (vec_relative_parts.empty())
        return TString(".");
    TString result_path;
    for (std::size_t i_char = 0; i_char < vec_relative_parts.size(); ++i_char)
        result_path += TString::Format("%s%s", i_char ? "/" : "", vec_relative_parts[i_char].Data());
    return result_path;
}

void collect_original_files(const TString& directory_path, std::vector<TString>& vec_files) {
    void* dir_handle = gSystem->OpenDirectory(directory_path.Data());
    if (!dir_handle)
        return;
    const char* entry_name = nullptr;
    while ((entry_name = gSystem->GetDirEntry(dir_handle))) {
        const TString condition_name(entry_name);
        if (condition_name == "." || condition_name == "..")
            continue;
        const TString path_entry = TString::Format("%s/%s", directory_path.Data(), entry_name);
        FileStat_t file_info;
        if (gSystem->GetPathInfo(path_entry.Data(), file_info) != 0)
            continue;
        if (S_ISDIR(file_info.fMode)) {
            collect_original_files(path_entry, vec_files);
            continue;
        }
        if (!S_ISREG(file_info.fMode))
            continue;
        const TString base_path(gSystem->BaseName(path_entry.Data()));
        const int dot_index = base_path.Last('.');
        const TString extension = dot_index >= 0 ? TString(base_path.Data() + dot_index) : TString("");
        const TString stem(base_path.Data(), dot_index >= 0 ? dot_index : base_path.Length());
        if (extension != ".root" || stem == "comparison" || stem.Index("_draw") != kNPOS)
            continue;
        vec_files.push_back(path_entry);
    }
    gSystem->FreeDirectory(dir_handle);
}
} // namespace

// 要求：两个目录同名文件成对，输入事件、训练/验证划分、噪声种子与电子学相同。
// 仅 subtractWaveResidualMean 不同；每个分析文件均有对应 _draw.root，delta输运设置一致。
// 使用独立验证样本已保存的统计与Gaussian参数，不重新重建或拟合。
void garfield_charge_mean_comparison(const char* original_directory, const char* corrected_directory,
                                     const char* output_file) {
    // ===== 1. 读取同条件扣除前后的绝对残差统计 =====
    const char* methods[]{"GLS_signed", "GLS_clipped", "NNLS"};
    int delta_electron = 0;
    std::vector<TString> vec_sources;
    collect_original_files(original_directory, vec_sources);
    std::sort(vec_sources.begin(), vec_sources.end());
    std::vector<ChargeMeanCondition> vec_conditions;
    std::map<std::string, std::vector<int>> groups_by_key;
    for (const TString& source_path : vec_sources) {
        ChargeMeanCondition condition_item;
        const TString source_base(gSystem->BaseName(source_path.Data()));
        const int source_dot = source_base.Last('.');
        condition_item.condition_name = TString(source_base.Data(), source_dot >= 0 ? source_dot : source_base.Length()).Data();
        for (int i_correction = 0; i_correction < 2; ++i_correction) {
            const TString path_entry = i_correction
                ? TString::Format("%s/%s", corrected_directory, relative_path(original_directory, source_path.Data()).Data())
                : source_path;
            TFile file_analysis(path_entry.Data(), "READ");
            auto* named_configuration = file_analysis.Get<TNamed>("configuration");
            if (file_analysis.IsZombie() || !named_configuration) throw std::runtime_error("Cannot read paired charge analysis");
            delta_electron = file_analysis.Get<TParameter<int>>("delta_electron_transport")->GetVal();
            const auto config = nlohmann::json::parse(named_configuration->GetTitle());
            condition_item.input_file = config.at("inputFile").get<std::string>();
            condition_item.sample_dt = config.at("electronics").at("sampleInterval").get<double>();
            condition_item.tau = config.at("electronics").at("components").at(0).at("tau").get<double>();
            const TString path_base(gSystem->BaseName(path_entry.Data()));
            const int path_dot = path_base.Last('.');
            const TString path_stem(path_base.Data(), path_dot >= 0 ? path_dot : path_base.Length());
            const TString draw_path = TString::Format("%s/%s_draw.root", gSystem->DirName(path_entry.Data()), path_stem.Data());
            TFile file_drawing(draw_path.Data(), "READ");
            auto* t_summary = file_drawing.Get<TTree>("summary");
            if (file_drawing.IsZombie() || !t_summary) throw std::runtime_error("Cannot read paired charge statistics");
            ChargeMeanPoint mean_point;
            t_summary->SetBranchAddress("direction", &mean_point.direction);
            t_summary->SetBranchAddress("method", &mean_point.method);
            t_summary->SetBranchAddress("layer", &mean_point.layer);
            t_summary->SetBranchAddress("quantity", &mean_point.quantity);
            t_summary->SetBranchAddress("events", &mean_point.events);
            t_summary->SetBranchAddress("bias", &mean_point.bias);
            t_summary->SetBranchAddress("std", &mean_point.sd);
            t_summary->SetBranchAddress("rmse", &mean_point.rmse);
            t_summary->SetBranchAddress("gaussian_mean", &mean_point.gaussian_mean);
            t_summary->SetBranchAddress("gaussian_sigma", &mean_point.gaussian_sigma);
            t_summary->SetBranchAddress("gaussian_mean_error", &mean_point.gaussian_mean_error);
            t_summary->SetBranchAddress("gaussian_sigma_error", &mean_point.gaussian_sigma_error);
            t_summary->SetBranchAddress("gaussian_status", &mean_point.gaussian_status);
            double mat_correlations[2][3]{};
            for (int i_axis = 0; i_axis < 2; ++i_axis)
                for (int i_method = 0; i_method < 3; ++i_method)
                    mat_correlations[i_axis][i_method] = SimAnalysis::CorrelationMetrics(
                        *file_analysis.Get<TMatrixD>(Form("VchargeRes_%c_%s", 'X' + i_axis, methods[i_method]))).mean;
            for (Long64_t i_row = 0; i_row < t_summary->GetEntries(); ++i_row) {
                t_summary->GetEntry(i_row);
                if (mean_point.quantity != 0) continue;
                mean_point.correlation = mat_correlations[mean_point.direction][mean_point.method];
                condition_item.points[i_correction].push_back(mean_point);
            }
            t_summary->ResetBranchAddresses();
        }
        groups_by_key[condition_item.input_file + Form("|tau%g", condition_item.tau)].push_back(vec_conditions.size());
        vec_conditions.push_back(std::move(condition_item));
    }

    // ===== 2. 保存逐条件成对统计；电荷、残差均为雪崩电子数 =====
    TFile file_output(output_file, "RECREATE");
    if (file_output.IsZombie()) throw std::runtime_error("Cannot create mean comparison output");
    TTree t_summary("summary", "Independent validation: correction 0 original, 1 training waveform mean subtracted");
    std::string condition_name, input_file;
    int i_correction = 0;
    double sample_dt = 0., tau = 0.;
    ChargeMeanPoint mean_point;
    t_summary.Branch("condition", &condition_name); t_summary.Branch("input_file", &input_file);
    t_summary.Branch("correction", &i_correction); t_summary.Branch("sample_dt_ns", &sample_dt); t_summary.Branch("tau_ns", &tau);
    t_summary.Branch("direction", &mean_point.direction); t_summary.Branch("method", &mean_point.method); t_summary.Branch("layer", &mean_point.layer);
    t_summary.Branch("events", &mean_point.events); t_summary.Branch("bias_ne", &mean_point.bias);
    t_summary.Branch("std_ne", &mean_point.sd); t_summary.Branch("rmse_ne", &mean_point.rmse);
    t_summary.Branch("gaussian_mean_ne", &mean_point.gaussian_mean); t_summary.Branch("gaussian_sigma_ne", &mean_point.gaussian_sigma);
    t_summary.Branch("gaussian_mean_error_ne", &mean_point.gaussian_mean_error); t_summary.Branch("gaussian_sigma_error_ne", &mean_point.gaussian_sigma_error);
    t_summary.Branch("gaussian_status", &mean_point.gaussian_status); t_summary.Branch("mean_abs_res_correlation", &mean_point.correlation);
    for (const auto& condition_item : vec_conditions) {
        condition_name = condition_item.condition_name; input_file = condition_item.input_file; sample_dt = condition_item.sample_dt; tau = condition_item.tau;
        for (i_correction = 0; i_correction < 2; ++i_correction)
            for (const auto& saved_point : condition_item.points[i_correction]) { mean_point = saved_point; t_summary.Fill(); }
    }
    t_summary.Write();

    // ===== 3. 固定入射和成形时间，比较采样间隔及扣除前后 =====
    const char* metrics[]{"bias", "std", "rmse", "gaussian_mean", "gaussian_sigma"};
    const int colors[]{kGray + 2, kBlue + 1, kOrange + 7};
    for (auto& group_entry : groups_by_key) {
        auto& vec_indices = group_entry.second;
        std::sort(vec_indices.begin(), vec_indices.end(), [&](int index_a, int index_b) { return vec_conditions[index_a].sample_dt < vec_conditions[index_b].sample_dt; });
        const auto& first_condition = vec_conditions[vec_indices.front()];
        const TString input_path(first_condition.input_file.c_str());
        const int input_slash = input_path.Last('/');
        const TString input_parent = input_slash >= 0 ? TString(input_path.Data(), input_slash) : TString("");
        const TString input_parent_base = input_parent.Length() > 0 ? TString(gSystem->BaseName(input_parent.Data())) : TString("");
        const std::string case_label = input_parent_base.Data();
        auto* dir_case = file_output.GetDirectory(case_label.c_str());
        if (!dir_case) dir_case = file_output.mkdir(case_label.c_str());
        auto* directory_path = dir_case->mkdir(Form("tau%gns", first_condition.tau));
        directory_path->cd();
        for (int i_axis = 0; i_axis < 2; ++i_axis)
            for (int i_metric = 0; i_metric < 5; ++i_metric) {
                TCanvas c_plot(Form("%s_%c", metrics[i_metric], 'X' + i_axis),
                               Form("%s, tau=%g ns; dashed original, solid mean subtracted", case_label.c_str(), first_condition.tau), 1500, 850);
                c_plot.Divide(3, 2);
                for (int i_panel = 0; i_panel < 6; ++i_panel) {
                    c_plot.cd(i_panel + 1);
                    auto* g_multi = new TMultiGraph;
                    auto* legend_curves = new TLegend(.43, .61, .89, .89);
                    legend_curves->SetBorderSize(0); legend_curves->SetFillStyle(0); legend_curves->SetTextSize(.027);
                    for (int i_method = 0; i_method < 3; ++i_method)
                        for (int i_corrected = 0; i_corrected < 2; ++i_corrected) {
                            auto* g_curve = new TGraphErrors;
                            g_curve->SetLineColor(colors[i_method]); g_curve->SetMarkerColor(colors[i_method]);
                            g_curve->SetLineStyle(i_corrected ? 1 : 2); g_curve->SetMarkerStyle(i_corrected ? 20 : 24);
                            for (int i_condition : vec_indices)
                                for (const auto& mean_value : vec_conditions[i_condition].points[i_corrected]) {
                                    if (mean_value.direction != i_axis || mean_value.method != i_method || mean_value.layer != (i_panel == 5 ? -1 : i_panel)) continue;
                                    if (i_metric >= 3 && mean_value.gaussian_status != 0) continue;
                                    const double metric_values[]{mean_value.bias, mean_value.sd, mean_value.rmse, mean_value.gaussian_mean, mean_value.gaussian_sigma};
                                    const double metric_errors[]{0., 0., 0., mean_value.gaussian_mean_error, mean_value.gaussian_sigma_error};
                                    if (!std::isfinite(metric_values[i_metric])) continue;
                                    const int i_point = g_curve->GetN();
                                    g_curve->SetPoint(i_point, vec_conditions[i_condition].sample_dt, metric_values[i_metric]);
                                    g_curve->SetPointError(i_point, 0., metric_errors[i_metric]);
                                }
                            if (!g_curve->GetN()) { delete g_curve; continue; }
                            g_multi->Add(g_curve, "LP");
                            legend_curves->AddEntry(g_curve, Form("%s %s", methods[i_method], i_corrected ? "corrected" : "original"), "lp");
                        }
                    const std::string layer_label = i_panel == 5 ? "total" : "layer " + std::to_string(i_panel);
                    g_multi->SetTitle(Form("%c %s: %s;Sampling interval [ns];%s [electrons]", 'X' + i_axis,
                                         layer_label.c_str(), metrics[i_metric], metrics[i_metric]));
                    if (g_multi->GetListOfGraphs() && g_multi->GetListOfGraphs()->GetSize()) { g_multi->Draw("A"); legend_curves->Draw(); }
                    else { delete g_multi; delete legend_curves; }
                }
                c_plot.Write();
            }
    }
    file_output.cd();
    TParameter<int>("delta_electron_transport", delta_electron).Write();
    TNamed("correction_definition", "Training input-waveform residual mean subtracted before all solvers; same independent validation events and noise seeds; exact template/input/mean definitions in source analysis; event sum of separate strips can change signed covariance when strip counts vary").Write();
    file_output.Close();
}
