#include "../../../../../analysis/sim/public/SimulationResponse.h"
#include <TCanvas.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TNamed.h>
#include <TMultiGraph.h>
#include <TRandom3.h>
#include <TSystem.h>
#include <array>

// 输入：tier0~4的tree包含ne、140点sigx1~3/sigy1~3，中心条为2，时间步长5 ns。
// 使用各文件前半训练中心条单位电子响应，后半最多500个ne>0样本做机理诊断。
// 固定tau=50 ns、dt=25 ns、700 ns窗口、幅度缩放4200、Y反号，层中心近似沿用现有研究。
// Vwave取已有分析结果，只用于固定权重对照；不把它视为实测单条协方差。
void garfield_strip_response_diagnostic(const char* template_directory, const char* weight_file,
                                        const char* output_file) {
    using namespace SimAnalysis;
    constexpr int kLayers = 5, kRawPoints = 140, kMethods = 4, kLimit = 500;
    const char* method_names[]{"GLS", "clipped GLS", "NNLS", "GLS NNLS"};
    const char* input_labels[]{"exact central model", "actual central strip", "separate strips", "summed waveform", "summed / full-strip template"};
    const int colors[]{kGray + 2, kBlue + 1, kOrange + 7, kMagenta + 1};
    TMatrixD mat_unit[2][3], mat_a[2], mat_vwave[2], mat_m[2], mat_w[2], mat_a_white[2], mat_a_full[2], mat_m_full[2], mat_a_full_white[2];
    std::vector<std::array<TVectorD, 3>> vec_validation[2][kLayers];
    std::vector<double> vec_truth[kLayers];
    for (int i_axis = 0; i_axis < 2; ++i_axis)
        for (int i_strip = 0; i_strip < 3; ++i_strip) mat_unit[i_axis][i_strip].ResizeTo(kRawPoints, kLayers);

    // ===== 1. 分层样本：前半构建响应，后半保留同一次雪崩的三条波形 =====
    for (int i_layer_index = 0; i_layer_index < kLayers; ++i_layer_index) {
        TFile file_tier(Form("%s/tiers/tier%d.root", template_directory, i_layer_index), "READ");
        auto* t_tree = file_tier.Get<TTree>("tree");
        if (file_tier.IsZombie() || !t_tree) throw std::runtime_error("Missing tier sample");
        int ne = 0;
        std::vector<double>* vec_signal[2][3]{};
        t_tree->SetBranchStatus("*", 0); t_tree->SetBranchStatus("ne", 1); t_tree->SetBranchAddress("ne", &ne);
        for (int i_axis = 0; i_axis < 2; ++i_axis)
            for (int i_strip = 0; i_strip < 3; ++i_strip) {
                const TString branch_name = Form("sig%c%d", 'x' + i_axis, i_strip + 1);
                t_tree->SetBranchStatus(branch_name, 1); t_tree->SetBranchAddress(branch_name, &vec_signal[i_axis][i_strip]);
            }
        const Long64_t n_training = t_tree->GetEntries() / 2;
        double total_ne = 0.;
        for (Long64_t i_entry = 0; i_entry < t_tree->GetEntries(); ++i_entry) {
            if (t_tree->GetEntry(i_entry) <= 0) throw std::runtime_error("Cannot read tier sample");
            if (i_entry < n_training) {
                total_ne += ne;
                for (int i_axis = 0; i_axis < 2; ++i_axis)
                    for (int i_strip = 0; i_strip < 3; ++i_strip)
                        for (int i_sample = 0; i_sample < kRawPoints; ++i_sample)
                            mat_unit[i_axis][i_strip](i_sample, i_layer_index) += vec_signal[i_axis][i_strip]->at(i_sample) * 4200. * (i_axis ? -1. : 1.);
            } else if (ne > 0 && vec_truth[i_layer_index].size() < kLimit) {
                vec_truth[i_layer_index].push_back(ne);
                for (int i_axis = 0; i_axis < 2; ++i_axis) {
                    std::array<TVectorD, 3> vec_waves{TVectorD(kRawPoints), TVectorD(kRawPoints), TVectorD(kRawPoints)};
                    for (int i_strip = 0; i_strip < 3; ++i_strip)
                        for (int i_sample = 0; i_sample < kRawPoints; ++i_sample)
                            vec_waves[i_strip](i_sample) = vec_signal[i_axis][i_strip]->at(i_sample) * 4200. * (i_axis ? -1. : 1.);
                    vec_validation[i_axis][i_layer_index].push_back(vec_waves);
                }
            }
        }
        for (int i_axis = 0; i_axis < 2; ++i_axis)
            for (int i_strip = 0; i_strip < 3; ++i_strip)
                for (int i_sample = 0; i_sample < kRawPoints; ++i_sample) mat_unit[i_axis][i_strip](i_sample, i_layer_index) /= total_ne;
        t_tree->ResetBranchAddresses();
        for (auto& signal_direction : vec_signal) for (auto* signal_wave : signal_direction) delete signal_wave;
    }

    // ===== 2. 相同电子学与协方差：只改变输入和非负求解方式 =====
    SimAnalysis::TemplateData central;
    central.A[0].ResizeTo(mat_unit[0][1]); central.A[0] = mat_unit[0][1];
    central.A[1].ResizeTo(mat_unit[1][1]); central.A[1] = mat_unit[1][1];
    SimWaveform::ShapingSetting setting{25., {{1, 50., 1.}}, "tau50_dt25"};
    auto response = SimWaveform::BuildResponse(setting, central);
    TFile file_weights(weight_file, "READ");
    if (file_weights.IsZombie()) throw std::runtime_error("Cannot read waveform weights");
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        auto* mat_weight_cov = file_weights.Get<TMatrixD>(Form("Vwave_%c", 'X' + i_axis));
        if (!mat_weight_cov) throw std::runtime_error("Missing Vwave");
        mat_a[i_axis].ResizeTo(response.A[i_axis]); mat_a[i_axis] = response.A[i_axis];
        mat_vwave[i_axis].ResizeTo(*mat_weight_cov); mat_vwave[i_axis] = *mat_weight_cov;
        auto gls_fit = StableWhiten(mat_a[i_axis], mat_vwave[i_axis]); mat_m[i_axis].ResizeTo(gls_fit.M); mat_m[i_axis] = gls_fit.M;
        TMatrixD mat_scale(TMatrixD::kUnit, mat_vwave[i_axis]);
        for (int i_sample = 0; i_sample < mat_scale.GetNrows(); ++i_sample) mat_scale(i_sample, i_sample) = 1. / std::sqrt(mat_vwave[i_axis](i_sample, i_sample));
        TDecompChol chol_solve(mat_scale * mat_vwave[i_axis] * mat_scale);
        if (!chol_solve.Decompose()) throw std::runtime_error("Diagnostic covariance decomposition failed");
        TMatrixD mat_l_chol(TMatrixD::kTransposed, chol_solve.GetU());
        mat_w[i_axis].ResizeTo(mat_scale); mat_w[i_axis] = TriangularSolve(mat_l_chol, mat_scale, true);
        mat_a_white[i_axis].ResizeTo(mat_a[i_axis]); mat_a_white[i_axis] = mat_w[i_axis] * mat_a[i_axis];
        mat_a_full[i_axis].ResizeTo(mat_a[i_axis]); mat_a_full[i_axis] = response.H * (mat_unit[i_axis][0] + mat_unit[i_axis][1] + mat_unit[i_axis][2]);
        auto gls_full = StableWhiten(mat_a_full[i_axis], mat_vwave[i_axis]); mat_m_full[i_axis].ResizeTo(gls_full.M); mat_m_full[i_axis] = gls_full.M;
        mat_a_full_white[i_axis].ResizeTo(mat_a[i_axis]); mat_a_full_white[i_axis] = mat_w[i_axis] * mat_a_full[i_axis];
    }
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_output(output_file, "RECREATE");
    if (file_output.IsZombie()) throw std::runtime_error("Cannot create diagnostic output");

    // ===== 3. 中心条与邻条：单位雪崩电子均值、整形后波形、最佳幅度匹配后的差值 =====
    double amplitude_gain[2][kLayers][3]{}, shape_mismatch[2][kLayers][3]{};
    for (int i_axis = 0; i_axis < 2; ++i_axis)
        for (int i_plot = 0; i_plot < 3; ++i_plot) {
            TCanvas c_canvas(Form("mean_response_%c_%d", 'X' + i_axis, i_plot), "Central and neighbour response", 1500, 950);
            c_canvas.Divide(3, 2);
            for (int i_layer_index = 0; i_layer_index < kLayers; ++i_layer_index) {
                c_canvas.cd(i_layer_index + 1);
                TVectorD vec_center = TVectorD(TMatrixDColumn_const(mat_unit[i_axis][1], i_layer_index));
                if (i_plot) { TVectorD vec_shaped = response.H * vec_center; vec_center.ResizeTo(vec_shaped); vec_center = vec_shaped; }
                double peak_value = 0.; for (int i_sample = 0; i_sample < vec_center.GetNrows(); ++i_sample) peak_value = std::max(peak_value, std::abs(vec_center(i_sample)));
                TMultiGraph g_graph;
                TLegend legend_curves(.46, .68, .94, .91); legend_curves.SetBorderSize(0); legend_curves.SetTextSize(.027);
                std::array<TGraph, 3> vec_curves;
                for (int i_strip = 0; i_strip < 3; ++i_strip) {
                    TVectorD vec_wave = TVectorD(TMatrixDColumn_const(mat_unit[i_axis][i_strip], i_layer_index));
                    if (i_plot) { TVectorD vec_shaped = response.H * vec_wave; vec_wave.ResizeTo(vec_shaped); vec_wave = vec_shaped; }
                    double strip_gain = (vec_center * vec_wave) / vec_center.Norm2Sqr();
                    TVectorD vec_residual = vec_wave - strip_gain * vec_center;
                    if (i_plot == 1) {
                        amplitude_gain[i_axis][i_layer_index][i_strip] = strip_gain;
                        shape_mismatch[i_axis][i_layer_index][i_strip] = vec_wave.Norm2Sqr() > 0. ? std::sqrt(vec_residual.Norm2Sqr() / vec_wave.Norm2Sqr()) : 0.;
                    }
                    for (int i_sample = 0; i_sample < vec_wave.GetNrows(); ++i_sample)
                        vec_curves[i_strip].SetPoint(i_sample, i_sample * (i_plot ? 25. : 5.), (i_plot == 2 ? vec_residual(i_sample) : vec_wave(i_sample)) / peak_value);
                    vec_curves[i_strip].SetLineColor(colors[i_strip]); vec_curves[i_strip].SetLineWidth(2); g_graph.Add(&vec_curves[i_strip], "L");
                }
                g_graph.SetTitle(Form("%c layer %d: %s;Time [ns];%s / central peak", 'X' + i_axis, i_layer_index,
                                    i_plot == 0 ? "raw mean" : (i_plot == 1 ? "shaped mean" : "shape mismatch"), i_plot == 2 ? "wave - gain*center" : "Amplitude"));
                auto* graph_drawn = static_cast<TMultiGraph*>(g_graph.DrawClone("A"));
                legend_curves.Clear();
                for (int i_strip = 0; i_strip < 3; ++i_strip) {
                    TVectorD vec_wave = TVectorD(TMatrixDColumn_const(mat_unit[i_axis][i_strip], i_layer_index));
                    if (i_plot) { TVectorD vec_shaped = response.H * vec_wave; vec_wave.ResizeTo(vec_shaped); vec_wave = vec_shaped; }
                    double strip_gain = (vec_center * vec_wave) / vec_center.Norm2Sqr();
                    legend_curves.AddEntry(graph_drawn->GetListOfGraphs()->At(i_strip), Form("relative strip %+d: gain=%.3g", i_strip - 1, strip_gain), "l");
                }
                legend_curves.DrawClone();
                // TMultiGraph持有曲线指针，此处曲线是局部对象，清除引用后由其自身析构。
                g_graph.GetListOfGraphs()->Clear("nodelete");
            }
            c_canvas.cd(6); TLatex tex_label; tex_label.SetNDC(); tex_label.SetTextSize(.04);
            tex_label.DrawLatex(.08, .8, "Training half only; same avalanche samples");
            tex_label.DrawLatex(.08, .7, "Mean per electron = sum(wave) / sum(ne)");
            tex_label.DrawLatex(.08, .6, "gain = center^{T}wave / center^{T}center");
            c_canvas.Write();
        }
    TCanvas c_mismatch("response_shape_metrics", "Amplitude and shape mismatch", 1200, 850); c_mismatch.Divide(2, 2);
    for (int i_axis = 0; i_axis < 2; ++i_axis)
        for (int i_metric = 0; i_metric < 2; ++i_metric) {
            c_mismatch.cd(2 * i_axis + i_metric + 1);
            TH2D h_histogram("response_metric", Form("%c %s;Layer;Relative strip", 'X' + i_axis, i_metric ? "shape residual / wave norm" : "best amplitude gain"), 5, -.5, 4.5, 3, -1.5, 1.5);
            h_histogram.SetDirectory(nullptr); h_histogram.SetStats(false);
            for (int i_layer_index = 0; i_layer_index < kLayers; ++i_layer_index)
                for (int i_strip = 0; i_strip < 3; ++i_strip) h_histogram.SetBinContent(i_layer_index + 1, i_strip + 1, i_metric ? shape_mismatch[i_axis][i_layer_index][i_strip] : amplitude_gain[i_axis][i_layer_index][i_strip]);
            h_histogram.DrawCopy("COLZ TEXT");
        }
    c_mismatch.Write();

    // 平均波形无噪声对照：同一批雪崩的邻条信号也有幅度，中心条单位响应并非全条响应。
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        TCanvas c_canvas(Form("mean_charge_gain_%c", 'X' + i_axis), "Charge gain from mean strip responses", 1500, 950);
        c_canvas.Divide(3, 2);
        for (int i_layer_index = 0; i_layer_index < kLayers; ++i_layer_index) {
            c_canvas.cd(i_layer_index + 1);
            TH2D h_charge_gain("mean_charge_gain", Form("%c layer %d: Qreco per source avalanche electron;Input;Method", 'X' + i_axis, i_layer_index), 5, -.5, 4.5, 4, -.5, 3.5);
            h_charge_gain.SetDirectory(nullptr); h_charge_gain.SetStats(false);
            const char* strip_names[]{"left", "center", "right", "separate sum", "waveform sum"};
            double sum_by_strip[kMethods]{};
            TVectorD vec_sum_wave(mat_a[i_axis].GetNrows());
            for (int i_strip = 0; i_strip < 5; ++i_strip) {
                h_charge_gain.GetXaxis()->SetBinLabel(i_strip + 1, strip_names[i_strip]);
                if (i_strip == 3) {
                    for (int i_method = 0; i_method < kMethods; ++i_method) h_charge_gain.SetBinContent(i_strip + 1, i_method + 1, sum_by_strip[i_method]);
                    continue;
                }
                TVectorD vec_raw = TVectorD(TMatrixDColumn_const(mat_unit[i_axis][i_strip < 3 ? i_strip : 1], i_layer_index));
                TVectorD vec_measured = response.H * vec_raw;
                if (i_strip == 4) vec_measured = vec_sum_wave;
                else vec_sum_wave += vec_measured;
                for (int i_method = 0; i_method < kMethods; ++i_method) {
                    TVectorD vec_q = mat_m[i_axis] * vec_measured;
                    if (i_method == 1) for (int i_layer_inner = 0; i_layer_inner < kLayers; ++i_layer_inner) vec_q(i_layer_inner) = std::max(0., vec_q(i_layer_inner));
                    if (i_method >= 2) vec_q = i_method == 2 ? SolveNNLSLawHanson(vec_measured, mat_a[i_axis]).first : SolveNNLSLawHanson(mat_w[i_axis] * vec_measured, mat_a_white[i_axis]).first;
                    double summed_charge = 0.; for (int i_layer_inner = 0; i_layer_inner < kLayers; ++i_layer_inner) summed_charge += vec_q(i_layer_inner);
                    h_charge_gain.SetBinContent(i_strip + 1, i_method + 1, summed_charge);
                    h_charge_gain.GetYaxis()->SetBinLabel(i_method + 1, method_names[i_method]);
                    if (i_strip < 3) sum_by_strip[i_method] += summed_charge;
                }
            }
            h_charge_gain.DrawCopy("COLZ TEXT");
        }
        c_canvas.cd(6); TLatex tex_label; tex_label.SetNDC(); tex_label.SetTextSize(.04);
        tex_label.DrawLatex(.06, .8, "Training mean responses; no ADC noise");
        tex_label.DrawLatex(.06, .7, "One source avalanche electron, shared by strips");
        tex_label.DrawLatex(.06, .6, "Total gain should be 1, not 1 per strip");
        c_canvas.Write();
    }

    // ===== 4. 配对对照：精确模型、真实中心条、逐条求解后相加、先求和再求解 =====
    int i_axis = 0, i_layer = 0, i_input = 0, i_noise = 0, i_method = 0, n_events = 0, n_failures = 0;
    double bias = 0., sd = 0., rmse = 0., charge_bias = 0., bias_ne = 0., rmse_ne = 0.;
    double bias_summary[2][2][5][kLayers][kMethods]{};
    TTree t_summary("summary", "Relative total avalanche charge error; single-layer input, all five reconstructed layers summed");
    t_summary.Branch("direction", &i_axis); t_summary.Branch("layer", &i_layer); t_summary.Branch("input", &i_input);
    t_summary.Branch("noise", &i_noise); t_summary.Branch("method", &i_method); t_summary.Branch("events", &n_events);
    t_summary.Branch("failures", &n_failures); t_summary.Branch("bias", &bias); t_summary.Branch("std", &sd); t_summary.Branch("rmse", &rmse);
    t_summary.Branch("charge_bias", &charge_bias); t_summary.Branch("bias_ne", &bias_ne); t_summary.Branch("rmse_ne", &rmse_ne);
    for (i_axis = 0; i_axis < 2; ++i_axis)
        for (i_noise = 0; i_noise < 2; ++i_noise) {
            std::vector<double> vec_errors[5][kLayers][kMethods], vec_sample_ne[5][kLayers][kMethods];
            int failed_counts[5][kLayers][kMethods]{};
            for (i_layer = 0; i_layer < kLayers; ++i_layer) {
                TRandom3 random_engine(20261026 + i_axis * 100 + i_layer);
                for (size_t i_event = 0; i_event < vec_truth[i_layer].size(); ++i_event) {
                    const double ne = vec_truth[i_layer][i_event];
                    TVectorD vec_ideal = TVectorD(TMatrixDColumn_const(mat_a[i_axis], i_layer)); vec_ideal *= ne;
                    std::array<TVectorD, 3> vec_waves;
                    for (int i_strip = 0; i_strip < 3; ++i_strip) {
                        vec_waves[i_strip].ResizeTo(response.H.GetNrows());
                        vec_waves[i_strip] = response.H * vec_validation[i_axis][i_layer][i_event][i_strip];
                    }
                    for (int i_sample = 0; i_sample < vec_ideal.GetNrows(); ++i_sample) {
                        double noise_draws[3]; for (int i_strip = 0; i_strip < 3; ++i_strip) noise_draws[i_strip] = i_noise ? random_engine.Gaus(0., 5.) : 0.;
                        vec_ideal(i_sample) += noise_draws[1];
                        for (int i_strip = 0; i_strip < 3; ++i_strip)
                            if (vec_validation[i_axis][i_layer][i_event][i_strip].Norm2Sqr() > 0.) vec_waves[i_strip](i_sample) += noise_draws[i_strip];
                    }
                    TVectorD vec_summed = vec_waves[0] + vec_waves[1] + vec_waves[2];
                    for (i_input = 0; i_input < 5; ++i_input) {
                        double total_charge[kMethods]{}; bool is_success[kMethods]{true, true, true, true};
                        for (int i_input_strip = 0; i_input_strip < (i_input == 2 ? 3 : 1); ++i_input_strip) {
                            if (i_input == 2 && vec_validation[i_axis][i_layer][i_event][i_input_strip].Norm2Sqr() == 0.) continue;
                            const TVectorD& vec_measured = i_input == 0 ? vec_ideal : (i_input == 1 ? vec_waves[1] : (i_input == 2 ? vec_waves[i_input_strip] : vec_summed));
                            TVectorD vec_q = (i_input == 4 ? mat_m_full[i_axis] : mat_m[i_axis]) * vec_measured;
                            for (int i_layer_index = 0; i_layer_index < kLayers; ++i_layer_index) { total_charge[0] += vec_q(i_layer_index); total_charge[1] += std::max(0., vec_q(i_layer_index)); }
                            for (i_method = 2; i_method < kMethods; ++i_method) {
                                try {
                                    auto nnls_result = i_method == 2 ? SolveNNLSLawHanson(vec_measured, i_input == 4 ? mat_a_full[i_axis] : mat_a[i_axis])
                                        : SolveNNLSLawHanson(mat_w[i_axis] * vec_measured, i_input == 4 ? mat_a_full_white[i_axis] : mat_a_white[i_axis]);
                                    for (int i_layer_index = 0; i_layer_index < kLayers; ++i_layer_index) total_charge[i_method] += nnls_result.first(i_layer_index);
                                } catch (const std::runtime_error&) { is_success[i_method] = false; }
                            }
                        }
                        for (i_method = 0; i_method < kMethods; ++i_method) {
                            if (is_success[i_method] && std::isfinite(total_charge[i_method])) {
                                vec_errors[i_input][i_layer][i_method].push_back(total_charge[i_method] / ne - 1.);
                                vec_sample_ne[i_input][i_layer][i_method].push_back(ne);
                            }
                            else ++failed_counts[i_input][i_layer][i_method];
                        }
                    }
                }
            }
            for (i_input = 0; i_input < 5; ++i_input) {
                TCanvas c_canvas(Form("charge_bias_%c_input%d_noise%d", 'X' + i_axis, i_input, i_noise), input_labels[i_input], 1500, 950); c_canvas.Divide(3, 2);
                for (i_layer = 0; i_layer < kLayers; ++i_layer) {
                    c_canvas.cd(i_layer + 1);
                    TLegend legend_curves(.32, .58, .95, .92); legend_curves.SetBorderSize(0); legend_curves.SetTextSize(.026);
                    std::array<TH1D, kMethods> h_histograms;
                    std::array<std::string, kMethods> labels, counts;
                    double peak_value = 0.;
                    for (i_method = 0; i_method < kMethods; ++i_method) {
                        auto& h_histogram = h_histograms[i_method]; h_histogram.SetName(Form("diagnostic_%d_%d_%d_%d_%d", i_axis, i_input, i_noise, i_layer, i_method));
                        h_histogram.SetTitle(Form("%c layer %d: %s, ADC #sigma=%d;(#Sigma_{layers}Q_{reco}-ne)/ne;Samples", 'X' + i_axis, i_layer, input_labels[i_input], i_noise * 5));
                        h_histogram.SetBins(150, -2., 3.); h_histogram.SetDirectory(nullptr); h_histogram.SetStats(false); h_histogram.SetLineColor(colors[i_method]); h_histogram.SetLineWidth(2);
                        const auto& vec_values = vec_errors[i_input][i_layer][i_method]; n_events = vec_values.size(); n_failures = failed_counts[i_input][i_layer][i_method];
                        bias = 0.; rmse = 0.; for (double sample_value : vec_values) { bias += sample_value; rmse += sample_value * sample_value; h_histogram.Fill(sample_value); }
                        if (n_events) { bias /= n_events; rmse = std::sqrt(rmse / n_events); }
                        sd = 0.; for (double sample_value : vec_values) sd += (sample_value - bias) * (sample_value - bias);
                        sd = n_events > 1 ? std::sqrt(sd / (n_events - 1)) : 0.;
                        double sum_ne = 0.; bias_ne = 0.; rmse_ne = 0.;
                        for (size_t i_sample = 0; i_sample < vec_values.size(); ++i_sample) {
                            double ne = vec_sample_ne[i_input][i_layer][i_method][i_sample], residual_charge = vec_values[i_sample] * ne;
                            sum_ne += ne; bias_ne += residual_charge; rmse_ne += residual_charge * residual_charge;
                        }
                        charge_bias = sum_ne > 0. ? bias_ne / sum_ne : 0.;
                        if (n_events) { bias_ne /= n_events; rmse_ne = std::sqrt(rmse_ne / n_events); }
                        t_summary.Fill();
                        bias_summary[i_axis][i_noise][i_input][i_layer][i_method] = charge_bias;
                        peak_value = std::max(peak_value, h_histogram.GetMaximum());
                        labels[i_method] = Form("%s: #Sigma res/#Sigma ne=%.3g", method_names[i_method], charge_bias);
                        counts[i_method] = Form("RMSE=%.1f e; N=%d; outside=%d", rmse_ne, n_events, int(h_histogram.GetBinContent(0) + h_histogram.GetBinContent(151)));
                    }
                    for (i_method = 0; i_method < kMethods; ++i_method) {
                        h_histograms[i_method].SetMaximum(peak_value * 1.45);
                        auto* graph_drawn = h_histograms[i_method].DrawCopy(i_method ? "HIST SAME" : "HIST");
                        legend_curves.AddEntry(graph_drawn, labels[i_method].c_str(), "l");
                        legend_curves.AddEntry(static_cast<TObject*>(nullptr), counts[i_method].c_str(), "");
                    }
                    legend_curves.DrawClone();
                }
                c_canvas.cd(6); TLatex tex_label; tex_label.SetNDC(); tex_label.SetTextSize(.04);
                tex_label.DrawLatex(.07, .8, "Held-out tier samples; ne>0, up to 500/layer");
                tex_label.DrawLatex(.07, .7, "Truth is avalanche ne, not charge per strip");
                tex_label.DrawLatex(.07, .6, "Relative strips -1, 0, +1; omit zero channels");
                tex_label.DrawLatex(.07, .5, "No waveform mean subtraction in this diagnostic");
                c_canvas.Write();
            }
        }
    // ===== 5. 总览：每层同一批验证样本，直接比较模板选择、逐条约束和噪声的影响 =====
    const int overview_colors[]{kGray + 2, kBlack, kBlue + 1, kOrange + 7, kGreen + 2};
    for (int i_overview_noise = 0; i_overview_noise < 2; ++i_overview_noise) {
        TCanvas c_canvas(Form("bias_overview_noise%d", i_overview_noise), "Origin of nonnegative charge bias", 1400, 950); c_canvas.Divide(2, 2);
        for (int i_axis = 0; i_axis < 2; ++i_axis)
            for (int i_method = 2; i_method < 4; ++i_method) {
                c_canvas.cd(2 * i_axis + i_method - 1);
                TMultiGraph g_graph; std::array<TGraph, 5> vec_curves;
                double value_high = 0., value_low = 0.;
                for (int i_input_label = 0; i_input_label < 5; ++i_input_label) {
                    for (int i_layer_index = 0; i_layer_index < kLayers; ++i_layer_index) {
                        double metric_value = bias_summary[i_axis][i_overview_noise][i_input_label][i_layer_index][i_method];
                        vec_curves[i_input_label].SetPoint(i_layer_index, i_layer_index, metric_value); value_high = std::max(value_high, metric_value); value_low = std::min(value_low, metric_value);
                    }
                    vec_curves[i_input_label].SetLineColor(overview_colors[i_input_label]); vec_curves[i_input_label].SetMarkerColor(overview_colors[i_input_label]);
                    vec_curves[i_input_label].SetLineWidth(2); vec_curves[i_input_label].SetMarkerStyle(20 + i_input_label); g_graph.Add(&vec_curves[i_input_label], "LP");
                }
                g_graph.SetTitle(Form("%c %s, ADC #sigma=%d;Injected layer;#Sigma(Qreco-ne)/#Sigma ne", 'X' + i_axis, method_names[i_method], i_overview_noise * 5));
                g_graph.SetMinimum(value_low - .05 * std::max(1., value_high - value_low)); g_graph.SetMaximum(value_high + .65 * std::max(.1, value_high - value_low));
                auto* graph_drawn = static_cast<TMultiGraph*>(g_graph.DrawClone("A"));
                TLegend legend_curves(.15, .65, .88, .9); legend_curves.SetBorderSize(0); legend_curves.SetFillStyle(0); legend_curves.SetTextSize(.028);
                for (int i_input_label = 0; i_input_label < 5; ++i_input_label) legend_curves.AddEntry(graph_drawn->GetListOfGraphs()->At(i_input_label), input_labels[i_input_label], "lp");
                legend_curves.DrawClone(); g_graph.GetListOfGraphs()->Clear("nodelete");
            }
        c_canvas.Write();
    }
    t_summary.Write();
    response.H.Write("H");
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        mat_a[i_axis].Write(Form("A_%c", 'X' + i_axis)); mat_a_full[i_axis].Write(Form("Afull_%c", 'X' + i_axis)); mat_m[i_axis].Write(Form("M_%c", 'X' + i_axis));
        mat_vwave[i_axis].Write(Form("Vwave_%c", 'X' + i_axis));
        for (int i_input_strip = 0; i_input_strip < 3; ++i_input_strip) mat_unit[i_axis][i_input_strip].Write(Form("unit_raw_%c_relative%d", 'X' + i_axis, i_input_strip - 1));
    }
    TNamed("definition", "Tier-center mechanistic diagnostic, not full-track validation. Train first half per tier; validate first 500 ne>0 in second half. Center A=sum_train(center wave)/sum_train(ne). Fixed tau50 dt25 scale4200 Y flipped; Vwave borrowed from existing normal analysis. Inputs 0 exact model,1 actual center,2 separate three strips,3 summed three strips with central A,4 same summed waveform with full-strip A; method0 GLS,1 clipped,2 NNLS,3 GLSNNLS. Noise0/1=ADC sigma0/5 per nonzero stored strip; zero channels omitted; shared draws within comparisons. Errors are sum of all five reconstructed charges / avalanche ne - 1; no per-strip ne truth assigned; all finite samples retained including plot overflow.").Write();
    TNamed("template_source", template_directory).Write(); TNamed("covariance_source", weight_file).Write();
    file_output.Close();
}
