#include "../../../../analysis/sim/public/RootPlotUtils.h"
#include <TFile.h>
#include <TTree.h>
#include <TSystem.h>
#include <TNamed.h>
#include <TCanvas.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TPaveText.h>
#include <array>
#include <vector>
#include <map>
#include <iostream>
#include <limits>
#include <cmath>

namespace {
struct ResidualReconstructionEvent {
    std::array<std::array<std::array<double, 5>, 3>, 3> charge_ne{};
    bool is_success[3][3]{{true, true, true}, {true, true, true}, {true, true, true}};
};
}

// 输入individual_strip_residual含互斥训练/验证事件树、source_file指向原完整逐条重建。
// 训练残差来自MC初始源条标签，不是拟合残差；含已重放的ADC噪声，不再额外加噪声方差。
// 三种方案：原模型；固定原A/均值、只改单条协方差；全条归一化A并重估每条均值和事件协方差。全部条保留。
// 验证真值为事件五层MC，逐条重建后相加；不将源条标签作为重建输入。
// method0 signed GLS，1每条逐层截零，2同一权重白化后NNLS；三个方案均使用相同求解方法。
void garfield_strip_residual_reconstruction_optimization_AIinit(const char* condition, const char* total_response_file,
                                                               int max_validation_events = 0,
                                                               const char* output_file = "")
{
    using namespace SimAnalysis;
    // ===== 1. 读取已有独立训练/验证条和完整重建模型，复用原噪声 =====
    const TString input_path = TString("result/sim/microtpc/charge/track/strip/study/residual_integral/") + condition + "/tau50ns/dt25ns/individual_strip_residual.root";
    TFile file_input(input_path, "READ");
    if (file_input.IsZombie()) return;
    auto* t_training = file_input.Get<TTree>("training_strip_residuals");
    auto* t_validation = file_input.Get<TTree>("strip_residuals");
    auto* named_source_file = file_input.Get<TNamed>("source_file");
    if (!t_training || !t_validation || !named_source_file) return;
    TFile file_source(named_source_file->GetTitle(), "READ");
    if (file_source.IsZombie()) return;
    TMatrixD* mat_a[2]{file_source.Get<TMatrixD>("A_X"), file_source.Get<TMatrixD>("A_Y")}; // 28x5。
    TVectorD* fixed_mean[2]{file_source.Get<TVectorD>("wave_residual_mean_X"), file_source.Get<TVectorD>("wave_residual_mean_Y")};
    TMatrixD mat_v_wave[2][3], mat_m[2][3], mat_w[2][3], mat_a_white[2][3], mat_a_used[2][3];
    TVectorD vec_mean_used[2][3];
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        auto* mat_covariance = file_source.Get<TMatrixD>(Form("Vwave_%c", 'X' + i_axis));
        auto* source_matrix = file_source.Get<TMatrixD>(Form("M_%c", 'X' + i_axis));
        if (!mat_a[i_axis] || !fixed_mean[i_axis] || !mat_covariance || !source_matrix) return;
        mat_v_wave[i_axis][0].ResizeTo(*mat_covariance);
        mat_v_wave[i_axis][0] = *mat_covariance;
        mat_m[i_axis][0].ResizeTo(*source_matrix);
        mat_m[i_axis][0] = *source_matrix;
    }
    TFile file_full_response(total_response_file, "READ");
    if (file_full_response.IsZombie()) return;
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        auto* mat_full_a = file_full_response.Get<TMatrixD>(Form("A_%c", 'X' + i_axis));
        if (!mat_full_a) return;
        for (int variant = 0; variant < 3; ++variant) {
            mat_a_used[i_axis][variant].ResizeTo(*mat_a[i_axis]);
            mat_a_used[i_axis][variant] = variant == 2 ? *mat_full_a : *mat_a[i_axis];
            vec_mean_used[i_axis][variant].ResizeTo(*fixed_mean[i_axis]);
            vec_mean_used[i_axis][variant] = *fixed_mean[i_axis];
        }
    }
    int event_id = 0, axis = 0;
    std::vector<double>* vec_residual = nullptr;
    t_training->SetBranchAddress("direction", &axis);
    t_training->SetBranchAddress("residual", &vec_residual);
    std::vector<std::vector<double>> vec_train[2];
    for (Long64_t i_entry = 0; i_entry < t_training->GetEntries(); ++i_entry) {
        if (t_training->GetEntry(i_entry) <= 0) return;
        vec_train[axis].push_back(*vec_residual);
    }
    t_training->ResetBranchAddresses();
    delete vec_residual;

    // 全条归一化模型仍逐条求解；仅从训练事件总观测和总MC求每条平均残差。
    // 不需要虚构每根读出条的收集电荷真值，完整事件里的条间相关性保留在Vwave中。
    auto* t_observations = file_source.Get<TTree>("waveforms");
    if (!t_observations) return;
    bool is_training = false;
    int strip_count = 0;
    double training_truth[5]{};
    std::vector<double>* vec_summed_samples = nullptr;
    t_observations->SetBranchAddress("direction", &axis);
    t_observations->SetBranchAddress("calibration", &is_training);
    t_observations->SetBranchAddress("truth_ne", training_truth);
    t_observations->SetBranchAddress("n_strips", &strip_count);
    t_observations->SetBranchAddress("observed", &vec_summed_samples);
    std::vector<TVectorD> vec_full_residuals[2];
    std::vector<int> vec_strip_counts[2];
    Long64_t total_strips[2]{};
    for (Long64_t i_entry = 0; i_entry < t_observations->GetEntries(); ++i_entry) {
        if (t_observations->GetEntry(i_entry) <= 0) return;
        if (!is_training) continue;
        TVectorD vec_q(5, training_truth);
        TVectorD vec_wave(vec_summed_samples->size(), vec_summed_samples->data());
        vec_wave -= mat_a_used[axis][2] * vec_q;
        vec_full_residuals[axis].push_back(vec_wave);
        vec_strip_counts[axis].push_back(strip_count);
        total_strips[axis] += strip_count;
    }
    t_observations->ResetBranchAddresses();
    delete vec_summed_samples;
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        vec_mean_used[i_axis][2].Zero();
        for (const auto& vec_row : vec_full_residuals[i_axis]) vec_mean_used[i_axis][2] += vec_row;
        vec_mean_used[i_axis][2] *= 1. / total_strips[i_axis];
        TMatrixD mat_rows(vec_full_residuals[i_axis].size(), mat_a[i_axis]->GetNrows());
        for (int i_row = 0; i_row < mat_rows.GetNrows(); ++i_row) {
            for (int i_sample = 0; i_sample < mat_rows.GetNcols(); ++i_sample) mat_rows(i_row, i_sample) = vec_full_residuals[i_axis][i_row](i_sample) - vec_strip_counts[i_axis][i_row] * vec_mean_used[i_axis][2](i_sample);
        }
        const TMatrixD mat_covariance = Covariance(mat_rows);
        mat_v_wave[i_axis][2].ResizeTo(mat_covariance);
        mat_v_wave[i_axis][2] = mat_covariance;
    }

    // ===== 2. 训练协方差并缓存三个方案的重建和白化矩阵 =====
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        TMatrixD mat_rows(vec_train[i_axis].size(), mat_a[i_axis]->GetNrows());
        for (int i_row = 0; i_row < mat_rows.GetNrows(); ++i_row) {
            for (int i_sample = 0; i_sample < mat_rows.GetNcols(); ++i_sample) mat_rows(i_row, i_sample) = vec_train[i_axis][i_row][i_sample];
        }
        const TMatrixD mat_covariance = Covariance(mat_rows);
        mat_v_wave[i_axis][1].ResizeTo(mat_covariance);
        mat_v_wave[i_axis][1] = mat_covariance;
        for (int variant = 1; variant < 3; ++variant) {
            const auto gls = StableWhiten(mat_a_used[i_axis][variant], mat_v_wave[i_axis][variant]);
            mat_m[i_axis][variant].ResizeTo(gls.M);
            mat_m[i_axis][variant] = gls.M;
        }
        for (int variant = 0; variant < 3; ++variant) {
            TMatrixD mat_scale(TMatrixD::kUnit, TMatrixD(mat_rows.GetNcols(), mat_rows.GetNcols()));
            for (int i_sample = 0; i_sample < mat_rows.GetNcols(); ++i_sample) mat_scale(i_sample, i_sample) = 1. / std::sqrt(mat_v_wave[i_axis][variant](i_sample, i_sample));
            TDecompChol chol(mat_scale * mat_v_wave[i_axis][variant] * mat_scale);
            if (!chol.Decompose()) {
                std::cerr << "Covariance Cholesky failed\n";
                return;
            }
            const TMatrixD mat_l_chol(TMatrixD::kTransposed, chol.GetU());
            const TMatrixD mat_whitening = TriangularSolve(mat_l_chol, mat_scale, true);
            mat_w[i_axis][variant].ResizeTo(mat_whitening);
            mat_w[i_axis][variant] = mat_whitening;
            mat_a_white[i_axis][variant].ResizeTo(*mat_a[i_axis]);
            mat_a_white[i_axis][variant] = mat_w[i_axis][variant] * mat_a_used[i_axis][variant];
        }
    }

    // ===== 3. 复用独立验证观测，逐条重建后与事件MC真值比较 =====
    bool is_calibration = false;
    double event_truth[5]{};
    t_observations->SetBranchAddress("event", &event_id);
    t_observations->SetBranchAddress("direction", &axis);
    t_observations->SetBranchAddress("calibration", &is_calibration);
    t_observations->SetBranchAddress("truth_ne", event_truth);
    std::map<std::pair<int, int>, std::array<double, 5>> truth_by_key;
    std::map<int, int> accepted_events;
    for (Long64_t i_entry = 0; i_entry < t_observations->GetEntries(); ++i_entry) {
        if (t_observations->GetEntry(i_entry) <= 0) return;
        if (is_calibration) continue;
        if (!accepted_events.count(event_id)) {
            if (max_validation_events > 0 && int(accepted_events.size()) >= max_validation_events) continue;
            accepted_events[event_id] = accepted_events.size();
        }
        std::copy(event_truth, event_truth + 5, truth_by_key[{event_id, axis}].begin());
    }
    t_observations->ResetBranchAddresses();
    std::vector<double>* vec_observed = nullptr;
    t_validation->SetBranchAddress("event", &event_id);
    t_validation->SetBranchAddress("direction", &axis);
    t_validation->SetBranchAddress("observed", &vec_observed);
    std::map<std::pair<int, int>, ResidualReconstructionEvent> results_by_key;
    for (Long64_t i_entry = 0; i_entry < t_validation->GetEntries(); ++i_entry) {
        if (t_validation->GetEntry(i_entry) <= 0) return;
        if (!accepted_events.count(event_id)) continue;
        const TVectorD vec_original_wave(vec_observed->size(), vec_observed->data());
        auto& result_entry = results_by_key[{event_id, axis}];
        for (int variant = 0; variant < 3; ++variant) {
            const TVectorD vec_wave = vec_original_wave - vec_mean_used[axis][variant];
            const TVectorD vec_q = mat_m[axis][variant] * vec_wave;
            for (int i_layer = 0; i_layer < 5; ++i_layer) {
                result_entry.charge_ne[variant][0][i_layer] += vec_q(i_layer);
                result_entry.charge_ne[variant][1][i_layer] += std::max(0., vec_q(i_layer));
            }
            try {
                const auto nnls_result = SolveNNLSLawHanson(mat_w[axis][variant] * vec_wave, mat_a_white[axis][variant]);
                if (!Finite(nnls_result.first)) result_entry.is_success[variant][2] = false;
                else {
                    for (int i_layer = 0; i_layer < 5; ++i_layer) result_entry.charge_ne[variant][2][i_layer] += nnls_result.first(i_layer);
                }
            } catch (const std::runtime_error&) {
                result_entry.is_success[variant][2] = false;
            }
        }
    }
    t_validation->ResetBranchAddresses();
    delete vec_observed;

    // ===== 4. 配对事件数值及六层/总电荷残差图，保留失败计数 =====
    const TString destination_path = *output_file ? TString(output_file) : TString("result/sim/microtpc/charge/track/strip/study/residual_reconstruction_optimization/") + condition + "/tau50ns/dt25ns/residual_reconstruction_optimization.root";
    gSystem->mkdir(gSystem->DirName(destination_path.Data()), true);
    TFile file_output(destination_path, "RECREATE");
    if (file_output.IsZombie()) return;
    int variant = 0, method_id = 0, layer_id = 0;
    bool is_success = false;
    double charge_ne[5]{}, residual_ne[6]{};
    TTree t_events("charges", "Same validation observations; layer5 total; all stored strips included");
    t_events.Branch("event", &event_id);
    t_events.Branch("direction", &axis);
    t_events.Branch("variant", &variant);
    t_events.Branch("method", &method_id);
    t_events.Branch("success", &is_success);
    t_events.Branch("charge_ne", charge_ne, "charge_ne[5]/D");
    t_events.Branch("residual_ne", residual_ne, "residual_ne[6]/D");
    std::vector<std::array<double, 6>> vec_errors[2][3][3];
    Long64_t failed_counts[2][3][3]{};
    for (const auto& map_entry : results_by_key) {
        event_id = map_entry.first.first;
        axis = map_entry.first.second;
        const auto& truth_value = truth_by_key.at(map_entry.first);
        for (variant = 0; variant < 3; ++variant) {
            for (method_id = 0; method_id < 3; ++method_id) {
                is_success = map_entry.second.is_success[variant][method_id];
                residual_ne[5] = 0.;
                for (int i_layer = 0; i_layer < 5; ++i_layer) {
                    charge_ne[i_layer] = is_success ? map_entry.second.charge_ne[variant][method_id][i_layer] : std::numeric_limits<double>::quiet_NaN();
                    residual_ne[i_layer] = charge_ne[i_layer] - truth_value[i_layer];
                    residual_ne[5] += residual_ne[i_layer];
                }
                t_events.Fill();
                if (!is_success) ++failed_counts[axis][variant][method_id];
                if (map_entry.second.is_success[0][method_id] && map_entry.second.is_success[1][method_id] && map_entry.second.is_success[2][method_id]) {
                    std::array<double, 6> vec_row;
                    std::copy(residual_ne, residual_ne + 6, vec_row.begin());
                    vec_errors[axis][variant][method_id].push_back(vec_row);
                }
            }
        }
    }
    Long64_t n_events = 0, failed_events = 0;
    double bias = 0., stddev = 0., rmse = 0.;
    TTree t_summary("summary", "Paired validation events for each method; layer5 total; ADC already in empirical strip covariance");
    t_summary.Branch("direction", &axis);
    t_summary.Branch("variant", &variant);
    t_summary.Branch("method", &method_id);
    t_summary.Branch("layer", &layer_id);
    t_summary.Branch("count", &n_events);
    t_summary.Branch("failed_events", &failed_events);
    t_summary.Branch("bias_ne", &bias);
    t_summary.Branch("std_ne", &stddev);
    t_summary.Branch("rmse_ne", &rmse);
    const char* method_labels[]{"Signed GLS", "Per-strip clipped GLS", "GLSNNLS"};
    const char* variant_labels[]{"Original center response and summed-residual covariance", "Center response with empirical strip covariance", "Full-signal normalized response with retrained per-strip mean and event covariance"};
    for (axis = 0; axis < 2; ++axis) {
        for (method_id = 0; method_id < 3; ++method_id) {
            TCanvas c_canvas(Form("%s_%c_method_%d_charge_residuals", condition, 'X' + axis, method_id), method_labels[method_id], 1800, 1000);
            c_canvas.Divide(3, 2);
            for (layer_id = 0; layer_id < 6; ++layer_id) {
                double vec_mean[3]{}, vec_sigma[3]{}, vec_rmse[3]{};
                for (variant = 0; variant < 3; ++variant) {
                    n_events = vec_errors[axis][variant][method_id].size();
                    double sum_value = 0., square_sum = 0.;
                    for (const auto& vec_row : vec_errors[axis][variant][method_id]) {
                        sum_value += vec_row[layer_id];
                        square_sum += vec_row[layer_id] * vec_row[layer_id];
                    }
                    bias = n_events ? sum_value / n_events : 0.;
                    stddev = n_events > 1 ? std::sqrt(std::max(0., (square_sum - n_events * bias * bias) / (n_events - 1))) : 0.;
                    rmse = n_events ? std::sqrt(square_sum / n_events) : 0.;
                    failed_events = failed_counts[axis][variant][method_id];
                    vec_mean[variant] = bias;
                    vec_sigma[variant] = stddev;
                    vec_rmse[variant] = rmse;
                    t_summary.Fill();
                    if (layer_id == 5) std::cout << condition << ' ' << char('X' + axis) << ' ' << method_labels[method_id] << " variant=" << variant << " N=" << n_events << " bias/std/RMSE=" << bias << '/' << stddev << '/' << rmse << '\n';
                }
                c_canvas.cd(layer_id + 1);
                gPad->SetTopMargin(.13);
                const double value_low = std::min({vec_mean[0] - 4. * vec_sigma[0], vec_mean[1] - 4. * vec_sigma[1], vec_mean[2] - 4. * vec_sigma[2]});
                const double value_high = std::max({vec_mean[0] + 4. * vec_sigma[0], vec_mean[1] + 4. * vec_sigma[1], vec_mean[2] + 4. * vec_sigma[2]});
                TH1D h_original(Form("original_d%d_m%d_k%d", axis, method_id, layer_id), Form("%c %s | %s;Reconstructed minus MC [electrons];Events", 'X' + axis, method_labels[method_id], layer_id == 5 ? "Total" : Form("Layer %d", layer_id)), 120, value_low, value_high);
                TH1D h_candidate(Form("candidate_d%d_m%d_k%d", axis, method_id, layer_id), "", 120, value_low, value_high);
                TH1D h_full(Form("full_d%d_m%d_k%d", axis, method_id, layer_id), "", 120, value_low, value_high);
                h_full.SetDirectory(nullptr);
                h_original.SetDirectory(nullptr);
                h_candidate.SetDirectory(nullptr);
                for (const auto& vec_row : vec_errors[axis][0][method_id]) h_original.Fill(vec_row[layer_id]);
                for (const auto& vec_row : vec_errors[axis][1][method_id]) h_candidate.Fill(vec_row[layer_id]);
                for (const auto& vec_row : vec_errors[axis][2][method_id]) h_full.Fill(vec_row[layer_id]);
                h_full.SetStats(false);
                h_full.SetLineColor(kGreen + 2);
                h_original.SetStats(false);
                h_candidate.SetStats(false);
                h_original.SetLineColor(kBlue);
                h_candidate.SetLineColor(kRed);
                h_original.SetMaximum(1.3 * std::max({h_original.GetMaximum(), h_candidate.GetMaximum(), h_full.GetMaximum()}));
                auto* h_old_drawn = h_original.DrawCopy("HIST");
                auto* h_new_drawn = h_candidate.DrawCopy("HIST SAME");
                auto* h_full_drawn = h_full.DrawCopy("HIST SAME");
                TLegend legend_curves(.49, .65, .93, .89);
                legend_curves.SetTextSize(.025);
                legend_curves.AddEntry(h_old_drawn, Form("Original: RMSE %.1f", vec_rmse[0]), "l");
                legend_curves.AddEntry(h_new_drawn, Form("Strip V: RMSE %.1f", vec_rmse[1]), "l");
                legend_curves.AddEntry(h_full_drawn, Form("Full A + event V: %.1f", vec_rmse[2]), "l");
                legend_curves.DrawClone();
            }
            c_canvas.Write();
        }
        for (variant = 0; variant < 3; ++variant) {
            mat_v_wave[axis][variant].Write(Form("Vwave_%c_variant%d", 'X' + axis, variant));
            mat_m[axis][variant].Write(Form("M_%c_variant%d", 'X' + axis, variant));
            mat_a_used[axis][variant].Write(Form("A_%c_variant%d", 'X' + axis, variant));
            vec_mean_used[axis][variant].Write(Form("residual_mean_%c_variant%d", 'X' + axis, variant));
            TNamed(Form("variant%d_definition", variant), variant_labels[variant]).Write(Form("variant%d_definition", variant), TObject::kOverwrite);
        }
    }
    t_events.Write();
    t_summary.Write();
    TNamed("full_response_file", file_full_response.GetName()).Write();
    TNamed("source_file", named_source_file->GetTitle()).Write();
    TNamed("input_file", input_path.Data()).Write();
    TNamed("definition", "Three fixed candidates, no validation tuning: 0 original center A/fixed per-strip mean/summed MC V plus one-strip ADC; 1 same A/mean, empirical noisy individual-strip training MC residual covariance; 2 full-signal normalized A read from total-analysis response only, retrained mean per stored strip and covariance of training summed noisy residual after Nstrip*mean subtraction. All noise reused, no extra ADC variance in empirical covariances. All candidates reconstruct each strip independently then sum, no total-waveform solve. Validation MC truth from original event five layers, all stored strips retained, no source labels used for reconstruction, no sampling-library 1% cut transferred to events. Methods0 signed GLS,1 per-strip component clipping,2 GLSNNLS with candidate covariance; not unweighted NNLS. Compare same successful events for all three candidates. Hist range union mean+-4 std, all tails retained in trees and metrics.").Write();
    std::cout << "Saved " << destination_path << '\n';
}
