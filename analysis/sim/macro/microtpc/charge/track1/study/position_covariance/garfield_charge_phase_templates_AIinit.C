#include "../../../../../../pubilc/SimulationResponse.h"
#include <TNamed.h>
#include <TParameter.h>
#include <optional>
#include <TSystem.h>

// 输入为十档正式 tier0 全条平均模板。传入其余四层的目录时，直接使用各层模拟响应。
// A(g) 的行是 25 ns ADC 时刻，列是五个漂移层，单位为 ADC/雪崩电子。
void garfield_charge_phase_templates_AIinit(const char* template_dir, const char* output_file,
                                            const char* independent_dir = nullptr) {
    constexpr int kLayers = SimWaveform::nLayers;
    constexpr int kBins = 10;
    constexpr double kSampleDtNs = 25., kLayerDelayNs = 25.;
    constexpr double kWaveformScale = SimWaveform::waveformScale;
    constexpr double kEdgeToleranceMm = 1e-12;
    const auto sampling = SimWaveform::BuildShapedSampling(kSampleDtNs);
    const int n_samples = sampling.GetNrows();
    const int layer_delay_samples = std::lround(kLayerDelayNs / kSampleDtNs);
    TVectorD time_ns(n_samples), delays_ns(kLayers), y_edges_mm(kBins + 1);
    for (int i_sample = 0; i_sample < n_samples; ++i_sample)
        time_ns[i_sample] = i_sample * kSampleDtNs;
    for (int i_layer = 0; i_layer < kLayers; ++i_layer)
        delays_ns[i_layer] = i_layer * kLayerDelayNs;

    TMatrixD response[kBins][2];
    for (int i_bin = 0; i_bin < kBins; ++i_bin) {
        const std::string directory = std::string(template_dir) + "/y0_bin" + std::to_string(i_bin);
        TFile events((directory + "/tier0.root").c_str(), "READ");
        const auto* group = events.Get<TParameter<int>>("injection_y0_bin");
        const auto* low = events.Get<TParameter<double>>("injection_y0_low_mm");
        const auto* high = events.Get<TParameter<double>>("injection_y0_high_mm");
        if (!group || !low || !high || group->GetVal() != i_bin ||
            !std::isfinite(low->GetVal()) || !std::isfinite(high->GetVal()) ||
            low->GetVal() >= high->GetVal() ||
            (i_bin > 0 && std::abs(y_edges_mm[i_bin] - low->GetVal()) > kEdgeToleranceMm))
            throw std::runtime_error("Missing or invalid injection Y bin edges: " + directory);
        if (i_bin == 0)
            y_edges_mm[0] = low->GetVal();
        y_edges_mm[i_bin + 1] = high->GetVal();

        const auto source = SimAnalysis::ReadMeanTemplates(directory, 1, true, kWaveformScale, true);
        if (source.time.size() != SimWaveform::nRawPoints)
            throw std::runtime_error("Invalid unit template time grid: " + directory);
        for (int i_sample = 0; i_sample < SimWaveform::nRawPoints; ++i_sample)
            if (source.time[i_sample] != i_sample * SimWaveform::rawDt)
                throw std::runtime_error("Invalid unit template sample time: " + directory);
        std::optional<SimAnalysis::TemplateData> independent;
        if (independent_dir) {
            const auto layer_dir = std::string(independent_dir) + "/y0_bin" + std::to_string(i_bin);
            auto* metadata = events.Get<TTree>("simulation_metadata");
            std::vector<double>* vec_tier_center = nullptr;
            if (!metadata || metadata->SetBranchAddress("tierCenter", &vec_tier_center) < 0 ||
                metadata->GetEntry(0) <= 0 || !vec_tier_center || vec_tier_center->size() != kLayers)
                throw std::runtime_error("Missing reference tier centers: " + directory);
            for (int i_layer = 1; i_layer < kLayers; ++i_layer) {
                const auto path = layer_dir + "/tier" + std::to_string(i_layer) + ".root";
                TFile layer_events(path.c_str(), "READ");
                const auto* layer_bin = layer_events.Get<TParameter<int>>("injection_y0_bin");
                const auto* layer_low = layer_events.Get<TParameter<double>>("injection_y0_low_mm");
                const auto* layer_high = layer_events.Get<TParameter<double>>("injection_y0_high_mm");
                const auto* depth = layer_events.Get<TParameter<double>>("templateZ");
                if (!layer_bin || layer_bin->GetVal() != i_bin || !layer_low || !layer_high || !depth ||
                    layer_low->GetVal() != low->GetVal() || layer_high->GetVal() != high->GetVal() ||
                    depth->GetVal() != vec_tier_center->at(i_layer))
                    throw std::runtime_error("Incompatible layer depth or Y phase: " + path);
            }
            independent.emplace(SimAnalysis::ReadMeanTemplates(layer_dir, kLayers - 1, true,
                                                                kWaveformScale, true, 1));
            if (independent->time != source.time)
                throw std::runtime_error("Independent templates must share the tier0 time grid");
        }
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            const TMatrixD tier0 = sampling * source.AunitConv[i_dir];
            if (!SimAnalysis::Finite(TMatrixDColumn_const(tier0, 0)))
                throw std::runtime_error("Nonfinite ADC template: " + directory);
            auto& A = response[i_bin][i_dir];
            A.ResizeTo(n_samples, kLayers);
            A.Zero();
            if (independent) {
                const TMatrixD sampled = sampling * independent->AunitConv[i_dir];
                for (int i_layer = 1; i_layer < kLayers; ++i_layer)
                    if (!SimAnalysis::Finite(TMatrixDColumn_const(sampled, i_layer - 1)))
                        throw std::runtime_error("Nonfinite ADC template for independent layer");
                A.SetSub(0, 0, tier0);
                A.SetSub(0, 1, sampled);
            } else {
                // A(k, layer) = tier0(k - layer * delay)，窗口左侧补零，右侧自然截掉。
                for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                    const int shift = i_layer * layer_delay_samples;
                    for (int i_sample = shift; i_sample < n_samples; ++i_sample)
                        A(i_sample, i_layer) = tier0(i_sample - shift, 0);
                }
            }
        }
    }
    const double pitch_mm = y_edges_mm[kBins] - y_edges_mm[0];
    for (int i_bin = 1; i_bin < kBins; ++i_bin)
        if (std::abs(y_edges_mm[i_bin] - y_edges_mm[0] - i_bin * pitch_mm / kBins) > kEdgeToleranceMm)
            throw std::runtime_error("Injection Y bins must have equal width");

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "NEW");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create phase response templates");
    TNamed("template_directory", template_dir).Write();
    if (independent_dir)
        TNamed("independent_template_directory", independent_dir).Write();
    TNamed("definition", independent_dir
        ? "A_X_g and A_Y_g: ADC per avalanche electron. Each column uses its own layer's total response for bin g."
        : "A_X_g and A_Y_g: ADC per avalanche electron. Later columns use the tier0 response delayed with leading zeros.").Write();
    TParameter<double>("sample_interval_ns", kSampleDtNs).Write();
    TParameter<double>("phase_origin_mm", y_edges_mm[0]).Write();
    TParameter<double>("pitch_mm", pitch_mm).Write();
    TParameter<double>("waveform_scale", kWaveformScale).Write();
    TParameter<int>("flip_y", 1).Write();
    time_ns.Write("sample_times_ns");
    if (!independent_dir)
        delays_ns.Write("layer_delays_ns");
    y_edges_mm.Write("injection_y_edges_mm");
    for (int i_bin = 0; i_bin < kBins; ++i_bin)
        for (int i_dir = 0; i_dir < 2; ++i_dir)
            response[i_bin][i_dir].Write(Form("A_%c_%d", 'X' + i_dir, i_bin));
    TNamed("template_status", "success").Write();
}
