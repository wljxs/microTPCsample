#include "../../../analysis/sim/public/RootPlotUtils.h"
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TLegendEntry.h>
#include <TMultiGraph.h>
#include <TLatex.h>
#include <TMath.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TString.h>
#include <map>
#include <nlohmann/json.hpp>
#include <sys/stat.h>

namespace {
struct ChargeComparisonPoint {
    int direction = 0, method = 0, layer = 0, quantity = 0, events = 0, gaussian_status = -1; // layer=-1为总电荷。
    double bias = 0., standard_deviation = 0., rmse = 0.;
    double gaussian_mean = 0., gaussian_mean_error = 0., gaussian_sigma = 0., gaussian_sigma_error = 0.;
    double mean_abs_correlation = 0.; // 五层电荷残差相关矩阵上三角非对角元的绝对值均值。
};
struct ChargeComparisonResult {
    std::string source_file, source_events, electronics_key;
    double param_theta = 0., param_phi = 0., sample_dt = 0., tau = 0., weight = 0.;
    int order = 0;
    double projected_angle[2]{};
    std::vector<ChargeComparisonPoint> vec_points;
};

// 相对当前目录展开 "."、".." 和重复分隔符，等价于绝对路径的词法规范化。
TString normalized_absolute_path(const char* path_entry) {
    TString full(path_entry);
    if (!full.BeginsWith("/"))
        full = TString::Format("%s/%s", gSystem->WorkingDirectory(), full.Data());
    std::vector<TString> vec_parts;
    TString path_part;
    for (int i_row = 0; i_row <= full.Length(); ++i_row) {
        const char ch = i_row < full.Length() ? full[i_row] : '/';
        if (ch != '/') {
            path_part += ch;
            continue;
        }
        if (path_part.Length() == 0 || path_part == ".")
            path_part.Clear();
        else if (path_part == "..") {
            if (!vec_parts.empty()) vec_parts.pop_back();
            path_part.Clear();
        } else {
            vec_parts.push_back(path_part);
            path_part.Clear();
        }
    }
    TString path_result;
    for (std::size_t i_row = 0; i_row < vec_parts.size(); ++i_row)
        path_result += TString::Format("/%s", vec_parts[i_row].Data());
    return path_result.Length() > 0 ? path_result : TString("/");
}

void collect_charge_files(const TString& path_directory, const TString& path_destination, std::vector<TString>& vec_files) {
    void* dir_handle = gSystem->OpenDirectory(path_directory.Data());
    if (!dir_handle)
        return;
    const char* dir_entry = nullptr;
    while ((dir_entry = gSystem->GetDirEntry(dir_handle))) {
        const TString entry_name(dir_entry);
        if (entry_name == "." || entry_name == "..")
            continue;
        const TString path_entry = TString::Format("%s/%s", path_directory.Data(), dir_entry);
        FileStat_t file_info;
        if (gSystem->GetPathInfo(path_entry.Data(), file_info) != 0)
            continue;
        if (S_ISDIR(file_info.fMode)) {
            collect_charge_files(path_entry, path_destination, vec_files);
            continue;
        }
        if (!S_ISREG(file_info.fMode))
            continue;
        const TString file_base(gSystem->BaseName(path_entry.Data()));
        const int dot_index = file_base.Last('.');
        const TString file_extension = dot_index >= 0 ? TString(file_base.Data() + dot_index) : TString("");
        const TString file_stem(file_base.Data(), dot_index >= 0 ? dot_index : file_base.Length());
        if (file_extension != ".root" || file_stem == "comparison" ||
            (file_stem.Length() >= 5 && TString(file_stem.Data() + file_stem.Length() - 5) == "_draw") ||
            normalized_absolute_path(path_entry.Data()) == path_destination)
            continue;
        vec_files.push_back(path_entry);
    }
    gSystem->FreeDirectory(dir_handle);
}
} // namespace

// 研究目的：沿电子学或投影角扫描，比较已保存的独立验证电荷统计。
// 要求：目录内为单组charge分析文件及对应_draw.root；电子学比较要求单分量核。
// 同组保持输入、噪声、幅度缩放及其他电子学参数一致；角度比较保持电子学和正交投影角一致。
// 使用各条件自身有效验证样本和已保存Gaussian参数，不重建电荷、不重新拟合。
void garfield_comparison(const char* analysis_directory = "result/sim/microtpc/charge/track",
                         const char* output_file = nullptr) {
    // ===== 1. 读取单组分析条件及绘图统计 =====
    const TString path_destination = output_file ? TString(output_file) : TString::Format("%s/comparison.root", analysis_directory);
    std::vector<TString> vec_sources;
    collect_charge_files(analysis_directory, normalized_absolute_path(path_destination.Data()), vec_sources);
    std::sort(vec_sources.begin(), vec_sources.end());
    if (vec_sources.empty())
        throw std::runtime_error("No charge analysis files");
    std::vector<ChargeComparisonResult> vec_results;
    std::map<std::string, std::vector<int>> groups_by_scan[3]; // 成形时间、X投影角、Y投影角。
    for (const TString& source : vec_sources) {
        TFile file_analysis(source.Data(), "READ");
        auto* named_configuration = file_analysis.Get<TNamed>("configuration");
        auto* param_theta = file_analysis.Get<TParameter<double>>("theta_deg");
        auto* param_phi = file_analysis.Get<TParameter<double>>("phi_deg");
        if (file_analysis.IsZombie() || !file_analysis.Get<TTree>("charges") || !named_configuration || !param_theta || !param_phi)
            throw std::runtime_error("Missing charge comparison input: " + std::string(source.Data()));
        const auto json_config = nlohmann::json::parse(named_configuration->GetTitle());
        ChargeComparisonResult result_item;
        result_item.source_file = source.Data();
        result_item.source_events = json_config.at("inputFile").get<std::string>();
        result_item.param_theta = param_theta->GetVal();
        result_item.param_phi = param_phi->GetVal();
        result_item.sample_dt = json_config.at("electronics").at("sampleInterval").get<double>();
        result_item.tau = json_config.at("electronics").at("components").at(0).at("tau").get<double>();
        result_item.order = json_config.at("electronics").at("components").at(0).at("n").get<int>();
        result_item.weight = json_config.at("electronics").at("components").at(0).at("weight").get<double>();
        result_item.electronics_key = json_config.at("electronics").dump();
        result_item.projected_angle[0] = std::atan(std::tan(result_item.param_theta * TMath::DegToRad()) * std::cos(result_item.param_phi * TMath::DegToRad())) * TMath::RadToDeg();
        result_item.projected_angle[1] = std::atan(std::tan(result_item.param_theta * TMath::DegToRad()) * std::sin(result_item.param_phi * TMath::DegToRad())) * TMath::RadToDeg();
        for (double& angle : result_item.projected_angle)
            if (std::abs(angle) < 1.e-10)
                angle = 0.;
        TString path_stem(gSystem->BaseName(source.Data()));
        const int stem_extension = path_stem.Last('.');
        if (stem_extension > 0)
            path_stem.Remove(stem_extension);
        const TString path_drawing = TString::Format("%s/%s_draw.root", gSystem->DirName(source.Data()), path_stem.Data());
        TFile file_drawing(path_drawing.Data(), "READ");
        auto* t_summary = file_drawing.Get<TTree>("summary");
        if (file_drawing.IsZombie() || !t_summary)
            throw std::runtime_error("Missing charge drawing summary: " + std::string(path_drawing.Data()));
        ChargeComparisonPoint point;
        t_summary->SetBranchAddress("direction", &point.direction);
        t_summary->SetBranchAddress("method", &point.method);
        t_summary->SetBranchAddress("layer", &point.layer);
        t_summary->SetBranchAddress("quantity", &point.quantity);
        t_summary->SetBranchAddress("events", &point.events);
        t_summary->SetBranchAddress("bias", &point.bias);
        t_summary->SetBranchAddress("std", &point.standard_deviation);
        t_summary->SetBranchAddress("rmse", &point.rmse);
        t_summary->SetBranchAddress("gaussian_mean", &point.gaussian_mean);
        t_summary->SetBranchAddress("gaussian_mean_error", &point.gaussian_mean_error);
        t_summary->SetBranchAddress("gaussian_sigma", &point.gaussian_sigma);
        t_summary->SetBranchAddress("gaussian_sigma_error", &point.gaussian_sigma_error);
        t_summary->SetBranchAddress("gaussian_status", &point.gaussian_status);
        const char* method_names[]{"GLS_signed", "GLS_clipped", "NNLS"};
        double mat_correlations[2][3]{};
        for (int i_dir = 0; i_dir < 2; ++i_dir)
            for (int i_method = 0; i_method < 3; ++i_method) {
                auto* mat_covariance = file_analysis.Get<TMatrixD>(Form("VchargeRes_%c_%s", 'X' + i_dir, method_names[i_method]));
                if (!mat_covariance)
                    throw std::runtime_error("Missing charge residual covariance");
                mat_correlations[i_dir][i_method] = SimAnalysis::CorrelationMetrics(*mat_covariance).mean;
            }
        for (Long64_t i_row = 0; i_row < t_summary->GetEntries(); ++i_row) {
            if (t_summary->GetEntry(i_row) <= 0)
                throw std::runtime_error("Cannot read charge comparison statistics");
            point.mean_abs_correlation = mat_correlations[point.direction][point.method];
            result_item.vec_points.push_back(point);
        }
        t_summary->ResetBranchAddresses();
        const int i_result = vec_results.size();
        auto json_electronics_no_tau = json_config.at("electronics");
        json_electronics_no_tau["components"][0].erase("tau");
        groups_by_scan[0][result_item.source_events + "|" + json_electronics_no_tau.dump()].push_back(i_result);
        groups_by_scan[1][result_item.electronics_key + Form("|Y%.6f", result_item.projected_angle[1])].push_back(i_result);
        groups_by_scan[2][result_item.electronics_key + Form("|X%.6f", result_item.projected_angle[0])].push_back(i_result);
        vec_results.push_back(std::move(result_item));
    }

    // ===== 2. 保存逐条件统计，保留原单位和Gaussian状态 =====
    TFile file_output(path_destination.Data(), "RECREATE");
    if (file_output.IsZombie())
        throw std::runtime_error("Cannot create charge comparison output");
    TTree t_summary("summary", "Charge comparisons: quantity 0 electrons, 1 dimensionless relative residual");
    std::string source_file, source_events;
    double theta_x = 0., theta_y = 0., sample_dt = 0., tau = 0.;
    ChargeComparisonPoint point;
    t_summary.Branch("source_file", &source_file);
    t_summary.Branch("input_file", &source_events);
    t_summary.Branch("theta_X_deg", &theta_x);
    t_summary.Branch("theta_Y_deg", &theta_y);
    t_summary.Branch("sample_dt_ns", &sample_dt);
    t_summary.Branch("tau_ns", &tau);
    t_summary.Branch("direction", &point.direction);
    t_summary.Branch("method", &point.method);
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
    t_summary.Branch("mean_abs_res_correlation", &point.mean_abs_correlation);
    for (const auto& result_item : vec_results) {
        source_file = result_item.source_file;
        source_events = result_item.source_events;
        theta_x = result_item.projected_angle[0];
        theta_y = result_item.projected_angle[1];
        sample_dt = result_item.sample_dt;
        tau = result_item.tau;
        for (const auto& point_value : result_item.vec_points) {
            point = point_value;
            t_summary.Fill();
        }
    }
    t_summary.Write();

    // 各方向、方法和物理层分别取源统计；layer=-1 的总电荷来自源文件逐事件求和结果。
    // ===== 3. 分采样间隔的成形时间扫描、固定正交角的X/Y投影扫描 =====
    const char* method_names[]{"GLS_signed", "GLS_clipped", "NNLS"};
    const int colors[]{kGray + 2, kBlue + 1, kOrange + 7};
    const char* group_names[]{"electronics_by_sampling", "angle_X_comparison", "angle_Y_comparison"};
    const char* metric_names[]{"gaussian_mean", "gaussian_sigma", "std"};
    for (int i_scan = 0; i_scan < 3; ++i_scan)
        for (const auto& scan_group : groups_by_scan[i_scan]) {
            auto vec_indices = scan_group.second;
            if (i_scan && vec_indices.size() < 2)
                continue;
            std::sort(vec_indices.begin(), vec_indices.end(), [&](int i_result_a, int i_result_b) {
                return i_scan ? vec_results[i_result_a].projected_angle[i_scan - 1] < vec_results[i_result_b].projected_angle[i_scan - 1] : vec_results[i_result_a].tau < vec_results[i_result_b].tau;
            });
            const auto& result_first = vec_results[vec_indices.front()];
            auto* dir_scan_root = file_output.GetDirectory(group_names[i_scan]);
            if (!dir_scan_root)
                dir_scan_root = file_output.mkdir(group_names[i_scan]);
            const std::string sampling_name = Form("sample%gns", result_first.sample_dt);
            auto* dir_sampling = dir_scan_root->GetDirectory(sampling_name.c_str());
            if (!dir_sampling)
                dir_sampling = dir_scan_root->mkdir(sampling_name.c_str());
            std::string label_name = i_scan ? Form("n%d_tau%g_w%g_fixed_%c%gdeg", result_first.order, result_first.tau, result_first.weight, i_scan == 1 ? 'Y' : 'X', result_first.projected_angle[i_scan == 1 ? 1 : 0])
                                     : Form("thetaX%g_thetaY%g_n%d_w%g", result_first.projected_angle[0], result_first.projected_angle[1], result_first.order, result_first.weight);
            auto* path_directory = dir_sampling->mkdir(label_name.c_str());
            const char* x_title = i_scan == 0 ? "Shaping #tau [ns]" : (i_scan == 1 ? "Incident #theta_{X} [deg]" : "Incident #theta_{Y} [deg]");
            for (int i_dir = 0; i_dir < 2; ++i_dir)
                for (int quantity = 0; quantity < 2; ++quantity)
                    for (int i_metric = 0; i_metric < 3; ++i_metric)
                        for (int i_method_group = 0; i_method_group < 2; ++i_method_group) {
                            TCanvas c_scan(Form("%c_%s_%s_%s", 'X' + i_dir, quantity ? "relative" : "charge", metric_names[i_metric], i_method_group ? "clipped_NNLS" : "signed"), "Five layers and total charge comparison", 1500, 1000);
                            c_scan.Divide(3, 2);
                            for (int i_panel = 0; i_panel < 6; ++i_panel) {
                                c_scan.cd(i_panel + 1);
                                TMultiGraph g_multi;
                                for (int i_method = i_method_group ? 1 : 0; i_method < (i_method_group ? 3 : 1); ++i_method) {
                                    auto* g_curve = new TGraphErrors();
                                    g_curve->SetName(method_names[i_method]);
                                    g_curve->SetLineColor(colors[i_method]);
                                    g_curve->SetMarkerColor(colors[i_method]);
                                    g_curve->SetMarkerStyle(20 + i_method);
                                    for (int i_result : vec_indices)
                                        for (const auto& point_value : vec_results[i_result].vec_points) {
                                            if (point_value.direction != i_dir || point_value.method != i_method || point_value.layer != (i_panel == 5 ? -1 : i_panel) || point_value.quantity != quantity)
                                                continue;
                                            if (i_metric < 2 && point_value.gaussian_status != 0)
                                                continue;
                                            const double value_y = i_metric == 0 ? point_value.gaussian_mean : (i_metric == 1 ? point_value.gaussian_sigma : point_value.standard_deviation);
                                            const double value_error = i_metric == 0 ? point_value.gaussian_mean_error : (i_metric == 1 ? point_value.gaussian_sigma_error : 0.);
                                            if (!std::isfinite(value_y))
                                                continue;
                                            const int i_point = g_curve->GetN();
                                            g_curve->SetPoint(i_point, i_scan ? vec_results[i_result].projected_angle[i_scan - 1] : vec_results[i_result].tau, value_y * (quantity ? 100. : 1.));
                                            g_curve->SetPointError(i_point, 0., value_error * (quantity ? 100. : 1.));
                                        }
                                    if (g_curve->GetN())
                                        g_multi.Add(g_curve);
                                    else
                                        delete g_curve;
                                }
                                if (g_multi.GetListOfGraphs() && g_multi.GetListOfGraphs()->GetSize()) {
                                    const std::string charge_label = i_panel == 5 ? Form("%c total charge", 'X' + i_dir) : Form("%c layer %d", 'X' + i_dir, i_panel);
                                    g_multi.SetTitle(Form("%s;%s;%s [%s]", charge_label.c_str(), x_title, metric_names[i_metric], quantity ? "%" : "electrons"));
                                    auto* g_drawn = static_cast<TMultiGraph*>(g_multi.DrawClone("ALP"));
                                    TLegend legend_curves(.12, .72, .5, .9);
                                    legend_curves.SetBorderSize(0);
                                    legend_curves.SetFillStyle(0);
                                    legend_curves.SetTextSize(.03);
                                    for (auto* g_curve : *g_drawn->GetListOfGraphs())
                                        legend_curves.AddEntry(g_curve, g_curve->GetName(), "lp");
                                    legend_curves.DrawClone();
                                } else {
                                    TLatex tex_note;
                                    tex_note.SetNDC();
                                    tex_note.DrawLatex(.12, .5, "No successful Gaussian fits");
                                }
                            }
                            path_directory->cd();
                            c_scan.Write();
                        }
            // 全层关联用一张总图，避免在五个层pad中重复绘制同一个统计量。
            TCanvas c_correlation("residual_correlations", "Mean absolute off-diagonal residual correlation", 1200, 500);
            c_correlation.Divide(2, 1);
            for (int i_dir = 0; i_dir < 2; ++i_dir) {
                c_correlation.cd(i_dir + 1);
                TMultiGraph g_multi;
                for (int i_method = 0; i_method < 3; ++i_method) {
                    auto* g_curve = new TGraph();
                    g_curve->SetName(method_names[i_method]);
                    g_curve->SetLineColor(colors[i_method]);
                    g_curve->SetMarkerColor(colors[i_method]);
                    g_curve->SetMarkerStyle(20 + i_method);
                    for (int i_result : vec_indices)
                        for (const auto& point_value : vec_results[i_result].vec_points)
                            if (point_value.direction == i_dir && point_value.method == i_method && point_value.layer == 0 && point_value.quantity == 0)
                                g_curve->SetPoint(g_curve->GetN(), i_scan ? vec_results[i_result].projected_angle[i_scan - 1] : vec_results[i_result].tau, point_value.mean_abs_correlation);
                    g_multi.Add(g_curve);
                }
                g_multi.SetTitle(Form("%c residual correlation;%s;Mean |#rho_{ij}|, i<j", 'X' + i_dir, x_title));
                auto* g_drawn = static_cast<TMultiGraph*>(g_multi.DrawClone("ALP"));
                TLegend legend_curves(.12, .69, .48, .89);
                legend_curves.SetBorderSize(0);
                legend_curves.SetFillStyle(0);
                for (int i_method = 0; i_method < 3; ++i_method)
                    legend_curves.AddEntry(g_drawn->GetListOfGraphs()->At(i_method), method_names[i_method], "lp");
                legend_curves.DrawClone();
            }
            path_directory->cd();
            c_correlation.Write();
        }
    file_output.Close();
}
