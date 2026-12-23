#include "../../../public/ChargeComparisonFits_AIinit.h"
#include <TNamed.h>
#include <TParameter.h>
#include <numeric>
#include <set>
#include <TSystem.h>
#include <cstdlib>
#include <limits.h>


// 输入为同一逐条准备文件派生的两个或更多独立方法结果。
// layer=-1 为逐事例五层合计；总量和逐层分别取参与方法的共同成功验证事例。
void garfield_strip_charge_methods_comparison_AIinit(const std::vector<std::string>& result_files,
                                                     const char* output_file) {
    using namespace Track1ChargeComparison;
    if (result_files.size() < 2)
        throw std::runtime_error("At least two method results are required");

    // ===== 1. 建立验证事例与 MC 真值索引 =====
    std::string prepared_path;
    std::map<int, ValidationEvent> validation;
    {
        TFile first(result_files.front().c_str(), "READ");
        if (first.IsZombie())
            throw std::runtime_error("Cannot open method result: " + result_files.front());
        const char* first_prepared = first.Get<TNamed>("prepared_file")->GetTitle();
        char prepared_path_buffer[PATH_MAX];
        if (!realpath(first_prepared, prepared_path_buffer))
            throw std::runtime_error(std::string("Cannot resolve prepared sample: ") + first_prepared);
        prepared_path = prepared_path_buffer;
        TFile prepared(prepared_path.c_str(), "READ");
        if (prepared.IsZombie() || std::string(prepared.Get<TNamed>("prepare_status")->GetTitle()) != "success")
            throw std::runtime_error("Invalid prepared observation file: " + prepared_path);
        auto* tree = prepared.Get<TTree>("observations");
        if (!tree || !tree->GetBranch("types") || !tree->GetBranch("strip_ids") || !tree->GetBranch("observed"))
            throw std::runtime_error("Expected a prepared strip observation file: " + prepared_path);
        const auto* analyzed_events = prepared.Get<TParameter<int>>("analyzed_events");
        const int analyzed = analyzed_events->GetVal();
        const auto* training_events = prepared.Get<TParameter<int>>("training_events");
        const int training = training_events->GetVal();
        if (tree->GetEntries() != analyzed || training < 0 || training >= analyzed)
            throw std::runtime_error("Invalid prepared event counts");
        int event = 0;
        bool is_calibration = false;
        double truth[kLayers]{};
        tree->SetBranchStatus("*", 0);
        for (const char* branch : {"event", "calibration", "truth_ne"})
            tree->SetBranchStatus(branch, 1);
        if (tree->SetBranchAddress("event", &event) < 0 || tree->SetBranchAddress("calibration", &is_calibration) < 0 ||
            tree->SetBranchAddress("truth_ne", truth) < 0)
            throw std::runtime_error("Missing prepared event, calibration or truth branch");
        for (Long64_t entry = training; entry < analyzed; ++entry) {
            if (tree->GetEntry(entry) <= 0 || is_calibration ||
                !std::all_of(truth, truth + kLayers, [](double q) { return std::isfinite(q); }))
                throw std::runtime_error("Invalid prepared validation event at row " + std::to_string(entry));
            ValidationEvent values;
            std::copy(truth, truth + kLayers, values.truth.begin());
            values.truth[kTotal] = std::accumulate(truth, truth + kLayers, 0.);
            if (!std::isfinite(values.truth[kTotal]) || !validation.emplace(event, values).second)
                throw std::runtime_error("Invalid total truth or duplicate prepared event: " + std::to_string(event));
        }
        tree->ResetBranchAddresses();
    }

    // ===== 2. 读独立方法结果，按 event 和 direction 配对 =====
    const std::set<std::string> layered_names{"GLS_signed", "GLS_clipped", "NNLS", "GLSNNLS"};
    std::set<std::string> seen_methods;
    std::vector<MethodResult> methods;
    for (const auto& path : result_files) {
        TFile result(path.c_str(), "READ");
        if (result.IsZombie() || std::string(result.Get<TNamed>("solve_status")->GetTitle()) != "success")
            throw std::runtime_error("Invalid method result: " + path);
        char method_prepared_path[PATH_MAX];
        if (!realpath(result.Get<TNamed>("prepared_file")->GetTitle(), method_prepared_path) ||
            prepared_path != method_prepared_path)
            throw std::runtime_error("Method uses a different prepared sample: " + path);
        MethodResult method;
        method.name = result.Get<TNamed>("method")->GetTitle();
        char source_path[PATH_MAX];
        method.source = realpath(path.c_str(), source_path) ? source_path : path;
        method.is_layered = layered_names.count(method.name);
        if (!method.is_layered && method.name != "Integral" && method.name != "Peak")
            throw std::runtime_error("Unknown charge method in " + path + ": " + method.name);
        if (!seen_methods.insert(method.name).second)
            throw std::runtime_error("Repeated charge method: " + method.name);

        auto* tree = result.Get<TTree>("charges");
        if (!tree)
            throw std::runtime_error("Missing charges tree in " + path);
        int event = 0, i_dir = 0;
        bool is_calibration = false, is_success = true;
        double charge[kLayers]{}, truth[kLayers]{};
        const int columns = method.is_layered ? kLayers : 1;
        for (const char* branch : {"charge_ne", "truth_ne"}) {
            const auto* leaf = tree->GetLeaf(branch);
            if (!leaf || leaf->GetLeafCount() || leaf->GetLenStatic() != columns)
                throw std::runtime_error(path + ": invalid charge or truth shape");
        }
        if (tree->SetBranchAddress("event", &event) < 0 || tree->SetBranchAddress("direction", &i_dir) < 0 ||
            tree->SetBranchAddress("charge_ne", charge) < 0 || tree->SetBranchAddress("truth_ne", truth) < 0 ||
            (method.is_layered && (tree->SetBranchAddress("calibration", &is_calibration) < 0 ||
                                tree->SetBranchAddress("success", &is_success) < 0)))
            throw std::runtime_error(path + ": missing or incompatible charge branches");
        for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry) {
            if (tree->GetEntry(entry) <= 0)
                throw std::runtime_error("Cannot read charge row in " + path);
            if (is_calibration)
                continue;
            auto reference = validation.find(event);
            if (i_dir < 0 || i_dir > 1 || reference == validation.end())
                throw std::runtime_error(path + ": unknown direction or validation event " + std::to_string(event));
            const auto& expected = reference->second.truth;
            for (int i = 0; i < columns; ++i)
                if (truth[i] != expected[method.is_layered ? i : kTotal])
                    throw std::runtime_error(path + ": inconsistent truth for event " + std::to_string(event));
            MethodEvent row;
            row.is_success = is_success;
            if (row.is_success) {
                if (method.is_layered)
                    std::copy(charge, charge + kLayers, row.charge.begin());
                row.charge[kTotal] = std::accumulate(charge, charge + columns, 0.);
                if (!std::all_of(charge, charge + columns, [](double q) { return std::isfinite(q); }) ||
                    !std::isfinite(row.charge[kTotal]))
                    throw std::runtime_error(path + ": non-finite charge marked successful for event " + std::to_string(event));
            }
            if (!method.rows[i_dir].emplace(event, row).second)
                throw std::runtime_error(path + ": duplicate validation event and direction");
        }
        tree->ResetBranchAddresses();
        methods.push_back(std::move(method));
    }

    std::vector<int> paired_total[2], paired_layers[2];
    bool has_layers = false;
    for (const auto& method : methods)
        if (method.is_layered) {
            has_layers = true;
            break;
        }
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        for (const auto& reference : validation) {
            bool is_all_succeeded = true, is_layered_succeeded = true;
            for (const auto& method : methods) {
                const auto row = method.rows[i_dir].find(reference.first);
                const bool is_succeeded = row != method.rows[i_dir].end() && row->second.is_success;
                is_all_succeeded &= is_succeeded;
                if (method.is_layered)
                    is_layered_succeeded &= is_succeeded;
            }
            if (is_all_succeeded)
                paired_total[i_dir].push_back(reference.first);
            if (has_layers && is_layered_succeeded)
                paired_layers[i_dir].push_back(reference.first);
        }
    }

    // ===== 3. 保存配对样本、覆盖率和拟合数值 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "NEW");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create comparison output: " + std::string(output_file));
    TNamed("prepared_file", prepared_path.c_str()).Write();
    TNamed("definition", "Each direction is paired by event. Total uses the intersection of all supplied methods; layers use the intersection of supplied layered methods. Residual=reconstructed-MC; charge in avalanche electrons. Relative residual uses positive MC truth.").Write();
    TNamed("gaussian_definition", "Core fit: 180 bins on median +/- 5*scale; fit median +/- 2*scale, scale=(q84-q16)/2. Fewer than 30 events or zero scale gives status -1; invalid fit covariance or sigma gives -2.").Write();
    TNamed("line_fit_definition", "Unweighted OLS over all paired events: residual=a+b*Q. Axis 0=MC, 1=reconstructed. Status -1 for fewer than three points or zero spread.").Write();

    int method_id = 0, i_dir = 0, layer = 0, event = 0, i_quantity = 0;
    int validation_count = validation.size(), available = 0, is_succeeded = 0, n_paired_total = 0, n_paired_layers = -1;
    double truth = 0., charge = 0., residual = 0.;
    std::string method_name, source;
    bool is_layered = false;
    TTree sources("methods", "Selected method results");
    sources.Branch("method", &method_id);
    sources.Branch("name", &method_name);
    sources.Branch("source_file", &source);
    sources.Branch("layered", &is_layered);
    TTree coverage("coverage", "Per-method validation coverage; paired_layers=-1 for total-only methods");
    coverage.Branch("method", &method_id);
    coverage.Branch("direction", &i_dir);
    coverage.Branch("validation_events", &validation_count);
    coverage.Branch("available_events", &available);
    coverage.Branch("successful_events", &is_succeeded);
    coverage.Branch("paired_total_events", &n_paired_total);
    coverage.Branch("paired_layer_events", &n_paired_layers);
    TTree pairs("paired_charges", "Charge and MC truth for the selected common validation subsets");
    pairs.Branch("method", &method_id);
    pairs.Branch("direction", &i_dir);
    pairs.Branch("layer", &layer);
    pairs.Branch("event", &event);
    pairs.Branch("truth_ne", &truth);
    pairs.Branch("charge_ne", &charge);
    pairs.Branch("residual_ne", &residual);
    TTree summary("summary", "Paired validation statistics; quantity 0=electrons, 1=relative");
    ChargeResolution resolution;
    summary.Branch("method", &method_id);
    summary.Branch("direction", &i_dir);
    summary.Branch("layer", &layer);
    summary.Branch("quantity", &i_quantity);
    summary.Branch("events", &resolution.events);
    summary.Branch("bias", &resolution.bias);
    summary.Branch("std", &resolution.standard_deviation);
    summary.Branch("rmse", &resolution.rmse);
    summary.Branch("gaussian_status", &resolution.gaussian_status);
    summary.Branch("gaussian_amplitude", &resolution.gaussian_amplitude);
    summary.Branch("gaussian_amplitude_error", &resolution.gaussian_amplitude_error);
    summary.Branch("gaussian_mean", &resolution.gaussian_mean);
    summary.Branch("gaussian_mean_error", &resolution.gaussian_mean_error);
    summary.Branch("gaussian_sigma", &resolution.gaussian_sigma);
    summary.Branch("gaussian_sigma_error", &resolution.gaussian_sigma_error);
    summary.Branch("gaussian_chi2", &resolution.gaussian_chi2);
    summary.Branch("gaussian_ndf", &resolution.gaussian_ndf);
    summary.Branch("gaussian_low", &resolution.fit_low);
    summary.Branch("gaussian_high", &resolution.fit_high);
    TTree lines("residual_lines", "Linear fits of absolute residuals; axis 0=MC, 1=reconstructed");
    int i_axis = 0;
    ResidualLineFit line_fit;
    lines.Branch("method", &method_id);
    lines.Branch("direction", &i_dir);
    lines.Branch("layer", &layer);
    lines.Branch("axis", &i_axis);
    lines.Branch("status", &line_fit.status);
    lines.Branch("events", &line_fit.events);
    lines.Branch("intercept_ne", &line_fit.intercept);
    lines.Branch("intercept_error_ne", &line_fit.intercept_error);
    lines.Branch("slope", &line_fit.slope);
    lines.Branch("slope_error", &line_fit.slope_error);
    lines.Branch("chi2", &line_fit.chi2);
    lines.Branch("ndf", &line_fit.ndf);
    lines.Branch("low_ne", &line_fit.low);
    lines.Branch("high_ne", &line_fit.high);

    for (const auto& method : methods) {
        method_name = method.name;
        source = method.source;
        is_layered = method.is_layered;
        sources.Fill();
        for (i_dir = 0; i_dir < 2; ++i_dir) {
            available = method.rows[i_dir].size();
            is_succeeded = std::count_if(method.rows[i_dir].begin(), method.rows[i_dir].end(),
                                      [](const auto& entry) { return entry.second.is_success; });
            n_paired_total = paired_total[i_dir].size();
            n_paired_layers = is_layered ? int(paired_layers[i_dir].size()) : -1;
            coverage.Fill();
            for (int i_group = is_layered ? 0 : kTotal; i_group <= kTotal; ++i_group) {
                layer = i_group == kTotal ? -1 : i_group;
                const auto& selected = i_group == kTotal ? paired_total[i_dir] : paired_layers[i_dir];
                std::vector<double> residuals[2];
                TGraph g_graphs[2];
                for (int i_event : selected) {
                    event = i_event;
                    truth = validation.at(event).truth[i_group];
                    charge = method.rows[i_dir].at(event).charge[i_group];
                    residual = charge - truth;
                    pairs.Fill();
                    residuals[0].push_back(residual);
                    if (truth > 0.)
                        residuals[1].push_back(residual / truth);
                    g_graphs[0].SetPoint(g_graphs[0].GetN(), truth, residual);
                    g_graphs[1].SetPoint(g_graphs[1].GetN(), charge, residual);
                }
                for (i_quantity = 0; i_quantity < 2; ++i_quantity) {
                    TF1 f_gaussian("charge_core", "gaus");
                    resolution = fit_charge_residual(residuals[i_quantity], "charge_core_histogram", f_gaussian);
                    summary.Fill();
                }
                for (i_axis = 0; i_axis < 2; ++i_axis) {
                    line_fit = fit_residual_line(g_graphs[i_axis]);
                    lines.Fill();
                }
            }
        }
        ++method_id;
    }
    sources.Write();
    coverage.Write();
    pairs.Write();
    summary.Write();
    lines.Write();
    TNamed("comparison_status", "success").Write();
    output.Close();
}
