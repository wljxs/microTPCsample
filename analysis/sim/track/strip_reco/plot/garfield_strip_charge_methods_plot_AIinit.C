#include "../../../public/GarfieldChargeDrawing_AIinit.h"
#include <TSystem.h>
#include <cstdlib>
#include <limits.h>

namespace {
constexpr int kSummaryLayers = 5;
constexpr int kChargePanels = kSummaryLayers + 1;
constexpr int kSummaryBins = 150;

struct SavedCoreFit {
    int status = -1;
    double amplitude = 0., mean = 0., sigma = 0., low = 0., high = 0.;
};

struct ChargeSpectra {
    std::string name;
    std::vector<double> values[2][kChargePanels][2]; // 电荷、绝对残差。
    SavedCoreFit fit[2][kChargePanels]; // 绝对残差的已保存核心拟合。
};

int summary_color(const std::string& name) {
    if (name == "GLS_signed") return kGray + 2;
    if (name == "GLS_clipped") return kBlue + 1;
    if (name == "NNLS") return kOrange + 7;
    if (name == "GLSNNLS") return kCyan + 2;
    if (name == "Integral") return kGreen + 2;
    return kMagenta + 1;
}

template <typename T>
void bind_summary_branch(TTree& tree, const char* branch, T* address) {
    if (tree.SetBranchAddress(branch, address) < 0)
        throw std::runtime_error(std::string(tree.GetName()) + ": missing or incompatible branch " + branch);
}
} // namespace

// 输入为单一条件的比较结果。五层和总电荷分格，在每格叠加参加比较的方法。
void garfield_strip_charge_methods_plot_AIinit(const char* comparison_file, const char* output_file) {
    TFile input(comparison_file, "READ");
    auto* methods = input.Get<TTree>("methods");
    auto* pairs = input.Get<TTree>("paired_charges");
    auto* summary = input.Get<TTree>("summary");
    if (input.IsZombie() || !methods || !pairs || !summary ||
        std::string(input.Get<TNamed>("comparison_status")->GetTitle()) != "success")
        throw std::runtime_error(std::string("Invalid comparison result: ") + comparison_file);

    int method = 0, i_dir = 0, layer = 0, event = 0, quantity = 0;
    double truth = 0., charge = 0., residual = 0.;
    std::string* name = nullptr;
    std::map<int, ChargeSpectra> spectra;
    bind_summary_branch(*methods, "method", &method);
    bind_summary_branch(*methods, "name", &name);
    for (Long64_t i = 0; i < methods->GetEntries(); ++i) {
        if (methods->GetEntry(i) <= 0 || !name || spectra.count(method))
            throw std::runtime_error("Invalid comparison method row");
        spectra[method].name = *name;
    }
    methods->ResetBranchAddresses();
    delete name;
    if (spectra.empty())
        throw std::runtime_error("No comparison methods to plot");

    // 每格只保留一份配对样本的 MC 分布。
    std::vector<double> mc_values[2][kChargePanels];
    std::set<int> truth_events[2][kChargePanels];
    bind_summary_branch(*pairs, "method", &method);
    bind_summary_branch(*pairs, "direction", &i_dir);
    bind_summary_branch(*pairs, "layer", &layer);
    bind_summary_branch(*pairs, "event", &event);
    bind_summary_branch(*pairs, "truth_ne", &truth);
    bind_summary_branch(*pairs, "charge_ne", &charge);
    bind_summary_branch(*pairs, "residual_ne", &residual);
    for (Long64_t i = 0; i < pairs->GetEntries(); ++i) {
        if (pairs->GetEntry(i) <= 0 || !spectra.count(method) || i_dir < 0 || i_dir > 1 ||
            layer < -1 || layer >= kSummaryLayers)
            throw std::runtime_error("Invalid paired charge row");
        const int i_layer = layer < 0 ? kSummaryLayers : layer;
        auto& values = spectra.at(method).values[i_dir][i_layer];
        values[0].push_back(charge);
        values[1].push_back(residual);
        if (truth_events[i_dir][i_layer].insert(event).second)
            mc_values[i_dir][i_layer].push_back(truth);
    }
    pairs->ResetBranchAddresses();

    SavedCoreFit fit;
    bind_summary_branch(*summary, "method", &method);
    bind_summary_branch(*summary, "direction", &i_dir);
    bind_summary_branch(*summary, "layer", &layer);
    bind_summary_branch(*summary, "quantity", &quantity);
    bind_summary_branch(*summary, "gaussian_status", &fit.status);
    bind_summary_branch(*summary, "gaussian_amplitude", &fit.amplitude);
    bind_summary_branch(*summary, "gaussian_mean", &fit.mean);
    bind_summary_branch(*summary, "gaussian_sigma", &fit.sigma);
    bind_summary_branch(*summary, "gaussian_low", &fit.low);
    bind_summary_branch(*summary, "gaussian_high", &fit.high);
    for (Long64_t i = 0; i < summary->GetEntries(); ++i) {
        if (summary->GetEntry(i) <= 0 || !spectra.count(method) || i_dir < 0 || i_dir > 1 ||
            layer < -1 || layer >= kSummaryLayers || quantity < 0 || quantity > 1)
            throw std::runtime_error("Invalid comparison fit row");
        if (quantity == 0)
            spectra.at(method).fit[i_dir][layer < 0 ? kSummaryLayers : layer] = fit;
    }
    summary->ResetBranchAddresses();

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "NEW");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create comparison plots: " + std::string(output_file));
    char comparison_path[PATH_MAX];
    TNamed("comparison_file", realpath(comparison_file, comparison_path) ? comparison_path : comparison_file).Write();

    const char* canvas_names[]{"charge_reconstruction", "charge_residuals"};
    const char* x_labels[]{"Charge [avalanche electrons]", "Q_{reco}-Q_{MC} [electrons]"};
    for (i_dir = 0; i_dir < 2; ++i_dir) {
        for (int i_plot = 0; i_plot < 2; ++i_plot) {
            const bool is_spectrum = i_plot == 0;
            TCanvas c_canvas(Form("%s_%c", canvas_names[i_plot], 'X' + i_dir), canvas_names[i_plot], 1500, 1000);
            c_canvas.Divide(3, 2);
            double low[kChargePanels]{}, high[kChargePanels]{}, peaks[2]{};
            for (int i_layer = 0; i_layer < kChargePanels; ++i_layer) {
                for (const auto& item : spectra) {
                    const auto& series = item.second;
                    SimAnalysis::IncludeGarfieldChargeBounds(series.values[i_dir][i_layer][i_plot], is_spectrum, 1., low[i_layer], high[i_layer]);
                }
                if (is_spectrum)
                    SimAnalysis::IncludeGarfieldChargeBounds(mc_values[i_dir][i_layer], true, 1., low[i_layer], high[i_layer]);
                SimAnalysis::RoundGarfieldChargeBounds(low[i_layer], high[i_layer]);
            }
            const double layer_low = *std::min_element(low, low + kSummaryLayers);
            const double layer_high = *std::max_element(high, high + kSummaryLayers);
            for (int i_layer = 0; i_layer < kSummaryLayers; ++i_layer) {
                low[i_layer] = layer_low;
                high[i_layer] = layer_high;
            }

            std::vector<TH1D> vec_histograms[kChargePanels];
            std::vector<const ChargeSpectra*> vec_drawn_methods[kChargePanels];
            for (int i_layer = 0; i_layer < kChargePanels; ++i_layer) {
                const std::string title = i_layer == kSummaryLayers ? Form("%c total charge", 'X' + i_dir)
                                                             : Form("%c layer %d", 'X' + i_dir, i_layer);
                std::vector<const ChargeSpectra*> vec_input_series;
                std::vector<const std::vector<double>*> vec_input_values;
                if (is_spectrum) {
                    vec_input_series.push_back(nullptr);
                    vec_input_values.push_back(&mc_values[i_dir][i_layer]);
                }
                for (const auto& item : spectra) {
                    vec_input_series.push_back(&item.second);
                    vec_input_values.push_back(&item.second.values[i_dir][i_layer][i_plot]);
                }
                for (size_t i_input = 0; i_input < vec_input_series.size(); ++i_input) {
                    const ChargeSpectra* series = vec_input_series[i_input];
                    const std::vector<double>& values = *vec_input_values[i_input];
                    if (values.empty())
                        continue;
                    auto& h_hist = vec_histograms[i_layer].emplace_back();
                    h_hist.SetName(Form("summary_%d_d%d_k%d_c%zu", i_plot, i_dir, i_layer, vec_drawn_methods[i_layer].size()));
                    h_hist.SetTitle(Form("%s;%s;Events", title.c_str(), x_labels[i_plot]));
                    h_hist.SetBins(kSummaryBins, low[i_layer], high[i_layer]);
                    h_hist.SetDirectory(nullptr);
                    h_hist.SetStats(false);
                    h_hist.SetLineWidth(series ? 2 : 3);
                    h_hist.SetLineStyle(series ? 1 : 2);
                    h_hist.SetLineColor(series ? summary_color(series->name) : kBlack);
                    h_hist.SetMinimum(0.);
                    for (double value : values)
                        h_hist.Fill(value);
                    peaks[i_layer == kSummaryLayers] = std::max(peaks[i_layer == kSummaryLayers], h_hist.GetMaximum());
                    vec_drawn_methods[i_layer].push_back(series);
                }
            }

            for (int i_layer = 0; i_layer < kChargePanels; ++i_layer) {
                c_canvas.cd(i_layer + 1);
                TLegend legend(.51, .56, .97, .91);
                legend.SetBorderSize(0);
                legend.SetFillStyle(0);
                legend.SetTextSize(.027);
                for (size_t i_hist = 0; i_hist < vec_histograms[i_layer].size(); ++i_hist) {
                    auto& h_hist = vec_histograms[i_layer][i_hist];
                    const auto* series = vec_drawn_methods[i_layer][i_hist];
                    h_hist.SetMaximum(std::max(1., peaks[i_layer == kSummaryLayers] * (is_spectrum ? 1.2 : 1.15)));
                    auto* drawn = h_hist.DrawCopy(i_hist == 0 ? "HIST" : "HIST SAME");
                    const int outside = h_hist.GetBinContent(0) + h_hist.GetBinContent(h_hist.GetNbinsX() + 1);
                    if (!series || is_spectrum) {
                        legend.AddEntry(drawn, Form("%s (outside %d)", series ? series->name.c_str() : "MC truth", outside), "l");
                        continue;
                    }
                    const auto& saved = series->fit[i_dir][i_layer];
                    if (saved.status == 0 && saved.high > saved.low && saved.sigma > 0.) {
                        TF1 f_curve("summary_gaussian", "gaus", saved.low, saved.high);
                        const double fit_bin_width = (saved.high - saved.low) * 2.5 / 180.;
                        f_curve.SetParameters(saved.amplitude * h_hist.GetBinWidth(1) / fit_bin_width,
                                            saved.mean, saved.sigma);
                        f_curve.SetLineColor(h_hist.GetLineColor());
                        f_curve.SetLineStyle(2);
                        f_curve.DrawCopy("SAME");
                        legend.AddEntry(drawn, Form("%s: #mu=%.2g, #sigma=%.2g (%d out)", series->name.c_str(),
                                                    saved.mean, saved.sigma, outside), "l");
                    } else {
                        legend.AddEntry(drawn, Form("%s: fit status %d (%d out)", series->name.c_str(), saved.status, outside), "l");
                    }
                }
                if (legend.GetListOfPrimitives()->GetSize())
                    legend.DrawClone();
            }
            c_canvas.Write();
        }
    }
    output.Close();
}
