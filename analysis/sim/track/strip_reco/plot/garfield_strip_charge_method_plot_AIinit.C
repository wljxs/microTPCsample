#include "../../../public/GarfieldChargeDrawing_AIinit.h"
#include <TMemFile.h>
#include <iostream>
#include <numeric>
#include <TSystem.h>
#include <cstdlib>
#include <limits.h>

// 输入为一个独立方法的 ROOT。可用同批汇总图的分箱绘制电荷谱和绝对残差谱。
void garfield_strip_charge_method_plot_AIinit(const char* result_file, const char* output_file,
                                             const char* summary_plot_file = nullptr) {
    TFile result(result_file, "READ");
    const auto* source = result.Get<TNamed>("prepared_file");
    const auto* status = result.Get<TNamed>("solve_status");
    const auto* method = result.Get<TNamed>("method");
    if (result.IsZombie() || !source || !status || !method || std::string(status->GetTitle()) != "success")
        throw std::runtime_error(std::string("Invalid method result: ") + result_file);
    const std::string method_name = method->GetTitle();
    const bool is_integral = method_name == "Integral";
    const bool is_peak = method_name == "Peak";
    const bool is_layered = !is_integral && !is_peak;
    TFile prepared(source->GetTitle(), "READ");
    const auto* configuration = prepared.Get<TNamed>("configuration");
    auto* observations = prepared.Get<TTree>("observations");
    if (prepared.IsZombie() || !configuration || !observations)
        throw std::runtime_error("Cannot read prepared validation events");

    // 径迹中点 Y 由模拟树给出，单位 mm。按事例号与电荷结果匹配。
    const auto config = nlohmann::json::parse(configuration->GetTitle());
    std::map<int, double> track_y;
    {
        const auto input_path = config.at("inputFile").get<std::string>();
        TFile simulation(input_path.c_str(), "READ");
        auto* events = simulation.Get<TTree>("tree");
        if (simulation.IsZombie() || !events || !events->GetBranch("track_mid_y")) {
            std::cerr << "Cannot draw charge residual vs Y: no track_mid_y in " << input_path << '\n';
        } else {
            int event_id = 0;
            double mid_y = 0.;
            events->SetBranchStatus("*", 0);
            events->SetBranchStatus("event", 1);
            events->SetBranchStatus("track_mid_y", 1);
            if (events->SetBranchAddress("event", &event_id) < 0 ||
                events->SetBranchAddress("track_mid_y", &mid_y) < 0)
                throw std::runtime_error("Cannot bind simulated event and track_mid_y");
            for (Long64_t i_entry = 0; i_entry < events->GetEntries(); ++i_entry) {
                if (events->GetEntry(i_entry) <= 0 || !std::isfinite(mid_y) || !track_y.emplace(event_id, mid_y).second)
                    throw std::runtime_error("Invalid simulated Y position at row " + std::to_string(i_entry));
            }
            events->ResetBranchAddresses();
        }
    }
    constexpr int kLayers = 5;
    TGraph g_residual_vs_y[2][kLayers + 1];

    SimAnalysis::GarfieldChargeAxes common_axes;
    if (summary_plot_file) {
        TFile summary(summary_plot_file, "READ");
        const auto* comparison_source = summary.Get<TNamed>("comparison_file");
        if (summary.IsZombie() || !comparison_source)
            throw std::runtime_error("Cannot read summary plot binning");
        TFile comparison(comparison_source->GetTitle(), "READ");
        const auto* reference = comparison.Get<TNamed>("prepared_file");
        char reference_path[PATH_MAX], source_path[PATH_MAX];
        if (comparison.IsZombie() || !reference ||
            !realpath(reference->GetTitle(), reference_path) || !realpath(source->GetTitle(), source_path) ||
            std::string(reference_path) != source_path)
            throw std::runtime_error("The summary plots use a different prepared sample");

        char summary_plot_path[PATH_MAX];
        common_axes.source = realpath(summary_plot_file, summary_plot_path) ? summary_plot_path : summary_plot_file;
        const char* spectra[]{"charge_reconstruction", "charge_residuals"};
        for (int i_dir = 0; i_dir < 2; ++i_dir)
            for (int i_plot = 0; i_plot < 2; ++i_plot) {
                auto* c_canvas = summary.Get<TCanvas>(Form("%s_%c", spectra[i_plot], 'X' + i_dir));
                if (!c_canvas)
                    throw std::runtime_error("Missing charge canvas in summary plot");
                for (int i_layer = is_layered ? 0 : kLayers; i_layer <= kLayers; ++i_layer) {
                    auto* pad = c_canvas->GetPad(i_layer + 1);
                    const TH1D* h_histogram = nullptr;
                    if (pad)
                        for (auto* object : *pad->GetListOfPrimitives()) {
                            h_histogram = dynamic_cast<const TH1D*>(object);
                            if (h_histogram)
                                break;
                        }
                    if (!h_histogram || h_histogram->GetXaxis()->GetXbins()->GetSize() != 0)
                        throw std::runtime_error("Missing uniform histogram binning in summary plot");
                    common_axes.ranges[i_dir][i_plot][i_layer] = {h_histogram->GetNbinsX(), h_histogram->GetXaxis()->GetXmin(),
                                                     h_histogram->GetXaxis()->GetXmax()};
                }
            }
    }

    // 提供旧绘图公共代码所需的树。准备真值和结果中的电荷都直接读取。
    TMemFile plot_input("single_charge_plot_input.root", "RECREATE");
    TNamed("configuration", configuration->GetTitle()).Write();
    if (const auto* delta = prepared.Get<TParameter<int>>("delta_electron_transport"))
        plot_input.WriteObject(delta, "delta_electron_transport");
    int event = 0, i_dir = 0, method_index = 0;
    bool is_calibration = false, is_success = false;
    double truth[kLayers]{}, charge[kLayers]{}, residual[kLayers]{}, relative[kLayers]{};
    TTree waveforms("waveforms", "Prepared event truth by direction");
    waveforms.Branch("event", &event);
    waveforms.Branch("direction", &i_dir);
    waveforms.Branch("calibration", &is_calibration);
    waveforms.Branch("truth_ne", truth, "truth_ne[5]/D");
    observations->SetBranchStatus("*", 0);
    for (const char* branch : {"event", "calibration", "truth_ne"})
        observations->SetBranchStatus(branch, 1);
    if (observations->SetBranchAddress("event", &event) < 0 ||
        observations->SetBranchAddress("calibration", &is_calibration) < 0 ||
        observations->SetBranchAddress("truth_ne", truth) < 0)
        throw std::runtime_error("Cannot bind prepared validation truth");
    for (Long64_t i = 0; i < observations->GetEntries(); ++i) {
        if (observations->GetEntry(i) <= 0)
            throw std::runtime_error("Cannot read prepared validation truth");
        if (is_calibration)
            continue;
        for (i_dir = 0; i_dir < 2; ++i_dir)
            waveforms.Fill();
    }
    observations->ResetBranchAddresses();
    waveforms.Write();

    TTree charges("charges", "Independent five-layer reconstruction");
    if (is_layered) {
        charges.Branch("event", &event);
        charges.Branch("direction", &i_dir);
        charges.Branch("method", &method_index);
        charges.Branch("calibration", &is_calibration);
        charges.Branch("success", &is_success);
        charges.Branch("charge_ne", charge, "charge_ne[5]/D");
        charges.Branch("residual_ne", residual, "residual_ne[5]/D");
        charges.Branch("relative_residual", relative, "relative_residual[5]/D");
        auto* rows = result.Get<TTree>("charges");
        if (!rows || rows->SetBranchAddress("event", &event) < 0 ||
            rows->SetBranchAddress("direction", &i_dir) < 0 ||
            rows->SetBranchAddress("calibration", &is_calibration) < 0 ||
            rows->SetBranchAddress("success", &is_success) < 0 ||
            rows->SetBranchAddress("charge_ne", charge) < 0 ||
            rows->SetBranchAddress("residual_ne", residual) < 0 ||
            rows->SetBranchAddress("relative_residual", relative) < 0)
            throw std::runtime_error("Cannot bind independent method charges");
        if (!track_y.empty() && rows->SetBranchAddress("truth_ne", truth) < 0)
            throw std::runtime_error("Cannot bind layered charge truth");
        for (Long64_t i = 0; i < rows->GetEntries(); ++i) {
            if (rows->GetEntry(i) <= 0 || i_dir < 0 || i_dir > 1)
                throw std::runtime_error("Cannot read independent method charge");
            if (is_calibration)
                continue;
            charges.Fill();
            if (is_success && !track_y.empty()) {
                const double y = track_y.at(event);
                auto& points = g_residual_vs_y[i_dir];
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    points[i_layer].SetPoint(points[i_layer].GetN(), y, residual[i_layer]);
                const double total_residual = std::accumulate(charge, charge + kLayers, 0.) -
                                             std::accumulate(truth, truth + kLayers, 0.);
                points[kLayers].SetPoint(points[kLayers].GetN(), y, total_residual);
            }
        }
        rows->ResetBranchAddresses();
        for (int i_dir = 0; i_dir < 2; ++i_dir)
            for (const char* matrix : {"VchargeRes", "RchargeRes"}) {
                const std::string key = Form("%s_%c", matrix, 'X' + i_dir);
                const auto* values = result.Get<TMatrixD>(key.c_str());
                if (!values)
                    throw std::runtime_error("Missing independent method matrix: " + key);
                plot_input.WriteObject(values, (key + "_" + method_name).c_str());
            }
    } else if (!track_y.empty()) {
        // 积分和峰值结果树只保存成功的验证事例，残差是事件总电荷残差。
        auto* rows = result.Get<TTree>("charges");
        double total_residual = 0.;
        if (!rows || rows->SetBranchAddress("event", &event) < 0 ||
            rows->SetBranchAddress("direction", &i_dir) < 0 ||
            rows->SetBranchAddress("residual_ne", &total_residual) < 0)
            throw std::runtime_error("Cannot bind total charge residuals");
        for (Long64_t i = 0; i < rows->GetEntries(); ++i) {
            if (rows->GetEntry(i) <= 0 || i_dir < 0 || i_dir > 1)
                throw std::runtime_error("Cannot read total charge residual");
            auto& points = g_residual_vs_y[i_dir][kLayers];
            points.SetPoint(points.GetN(), track_y.at(event), total_residual);
        }
        rows->ResetBranchAddresses();
    }
    plot_input.cd();
    charges.Write();

    gSystem->mkdir(gSystem->DirName(output_file), true);
    SimAnalysis::DrawGarfieldCharge(plot_input, result_file, output_file, "NEW",
                                   {is_integral ? &result : nullptr, is_peak ? &result : nullptr}, method_name.c_str(),
                                   summary_plot_file ? &common_axes : nullptr);
    if (!track_y.empty()) {
        TFile output(output_file, "UPDATE");
        if (output.IsZombie())
            throw std::runtime_error("Cannot append residual vs Y plots");
        TNamed("residual_vs_track_y_definition",
               "x=tree.track_mid_y [mm], joined by event; y=Qreco-QMC [avalanche electrons]; successful validation events by direction; total is the difference of the event layer sums.").Write();
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            TCanvas c_canvas(Form("charge_residual_vs_track_y_%c", 'X' + i_dir),
                           "Charge residual vs track midpoint Y", is_layered ? 1500 : 800, is_layered ? 1000 : 600);
            if (is_layered)
                c_canvas.Divide(3, 2);
            for (int i_layer = is_layered ? 0 : kLayers; i_layer <= kLayers; ++i_layer) {
                c_canvas.cd(is_layered ? i_layer + 1 : 0);
                auto& points = g_residual_vs_y[i_dir][i_layer];
                points.SetName(Form("residual_vs_track_y_d%d_k%d", i_dir, i_layer));
                const std::string panel = i_layer == kLayers ? "total charge" : "layer " + std::to_string(i_layer);
                points.SetTitle(Form("%c %s;Track midpoint y [mm];Q_{reco}-Q_{MC} [electrons]", 'X' + i_dir, panel.c_str()));
                points.SetMarkerStyle(7);
                points.SetMarkerColor(kBlue + 1);
                points.DrawClone("AP");
                if (points.GetN() > 0) {
                    const auto bounds = std::minmax_element(points.GetX(), points.GetX() + points.GetN());
                    TLine zero(*bounds.first, 0., *bounds.second, 0.);
                    zero.SetLineStyle(2);
                    zero.DrawClone();
                }
            }
            c_canvas.Write();
        }
        output.Close();
    }
}
