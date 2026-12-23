#include <TFile.h>
#include <TTree.h>
#include <TMatrixD.h>
#include <TMatrixDUtils.h>
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>
#include <TVectorD.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TStyle.h>
#include <TSystem.h>
#include <array>
#include <vector>
#include <map>
#include <algorithm>
#include <cmath>
#include <iostream>

namespace {
struct LibraryPCAMoments {
    Long64_t count = 0;
    TVectorD sum{27}; // 27个非零时刻的训练残差和。
    TMatrixDSym square{27}; // 27×27的sum(r*r^T)，中心化后才是Vwave。
};
struct LibraryPCAFeatures {
    double integral = 0.;
    double peak = 0.;
};
} // namespace

// 输入140点/5 ns抽样库；沿用tau50ns、dt25ns、700ns及对应条等积分参考。
// 每条独立、ne>0、邻条有符号积分比>1%；不按ne分组，不标准化各时间点。
// 偶数source训练27x27残差协方差，奇数source验证；t0恒零，排除后保留25..675ns。
// 输入共享reference/correction ROOT；小样本由reference入口控制，原有修正、参考及筛选均不改变。
// PCA投影系数由待分析残差直接计算，仅检验可压缩程度，不能当可部署修正效果。
void garfield_sample_library_residual_pca_AIinit(const char* reference_file = "result/sim/microtpc/charge/study/sample_library_residual/tau50ns/dt25ns/cut_1percent/"
                                                                             "merged/reference_residual.root",
                                                 const char* correction_file = "result/sim/microtpc/charge/study/sample_library_residual/tau50ns/dt25ns/cut_1percent/"
                                                                              "merged/correction_validation.root",
                                                 const char* output_file = "") {
    // ===== 1. 读取共用整形观测及对应条参考，计算训练残差和验证特征 =====

    const TString destination_path =
        *output_file
            ? TString(output_file)
            : TString(
                  "result/sim/microtpc/charge/study/sample_library_residual/tau50ns/dt25ns/cut_1percent/merged/pca.root");
    const char* channel_titles[]{"X central",       "X left neighbor", "X right neighbor", "X between left",
                         "X between right", "Y central",       "Y left neighbor",  "Y right neighbor"};
    std::array<LibraryPCAMoments, 8> training_moments;
    std::map<std::pair<Long64_t, int>, LibraryPCAFeatures> feature_map;
    TFile file_reference(reference_file, "READ");
    TFile file_correction(correction_file, "READ");
    if (file_reference.IsZombie() || file_correction.IsZombie())
        return;
    auto* t_sampled = file_reference.Get<TTree>("sampled_library");
    if (!t_sampled)
        return;
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        auto* dir_own = file_reference.GetDirectory(Form("%c/equal_integral", 'X' + i_axis));
        if (!dir_own) {
            std::cerr << "Missing own-strip reference directory\n";
            return;
        }
        TDirectory& dir_reference = *dir_own;
        const auto* reference = dir_reference.Get<TMatrixD>("training_channel_mean_reference");
        if (!reference)
            return;
        const int n_channels = i_axis == 0 ? 5 : 3;
        double reference_integral[5]{};
        for (int i_channel_combined = 0; i_channel_combined < n_channels; ++i_channel_combined) {
            for (int i_sample = 0; i_sample < 28; ++i_sample)
                reference_integral[i_channel_combined] += 25. * (*reference)(i_channel_combined, i_sample);
        }
        Long64_t source = 0;
        int ne = 0;
        double shaped_raw[8][28]{};
        t_sampled->SetBranchAddress("source_entry", &source);
        t_sampled->SetBranchAddress("ne", &ne);
        t_sampled->SetBranchAddress("shaped", shaped_raw);
        for (Long64_t i_entry = 0; i_entry < t_sampled->GetEntries(); ++i_entry) {
            if (t_sampled->GetEntry(i_entry) <= 0)
                return;
            if (ne <= 0)
                continue;
            std::array<std::array<double, 28>, 5> shaped{};
            double integral[5]{}, peak[5]{};
            for (int i_channel_combined = 0; i_channel_combined < n_channels; ++i_channel_combined) {
                for (int i_sample = 0; i_sample < 28; ++i_sample) {
                    shaped[i_channel_combined][i_sample] = i_axis == 0 ? shaped_raw[i_channel_combined][i_sample] : -shaped_raw[5 + i_channel_combined][i_sample];
                    integral[i_channel_combined] += 25. * shaped[i_channel_combined][i_sample];
                    peak[i_channel_combined] = std::max(peak[i_channel_combined], shaped[i_channel_combined][i_sample]);
                }
            }
            for (int i_channel_combined = 0; i_channel_combined < n_channels; ++i_channel_combined) {
                if ((i_channel_combined == 1 || i_channel_combined == 2) && !(integral[0] != 0. && integral[i_channel_combined] / integral[0] > .01))
                    continue;
                const int i_channel_index = i_channel_combined + (i_axis == 0 ? 0 : 5);
                if (source % 2) {
                    feature_map[{source, i_channel_index}] = {integral[i_channel_combined], peak[i_channel_combined]};
                    continue;
                }
                TVectorD vec_residual(27);
                for (int i_sample = 0; i_sample < 27; ++i_sample)
                    vec_residual(i_sample) = shaped[i_channel_combined][i_sample + 1] - integral[i_channel_combined] / reference_integral[i_channel_combined] * (*reference)(i_channel_combined, i_sample + 1);
                ++training_moments[i_channel_index].count;
                training_moments[i_channel_index].sum += vec_residual;
                training_moments[i_channel_index].square.Rank1Update(vec_residual, 1.);
            }
        }
        t_sampled->ResetBranchAddresses();
    }

    // ===== 2. 训练答案：mu=sum(r)/N，Vwave=(sum(rr^T)-N*mu*mu^T)/(N-1) =====
    // 各条分别分解27×27训练残差协方差，符号按最大绝对分量为正固定，不混合X/Y。
    gSystem->mkdir(gSystem->DirName(destination_path.Data()), true);
    TFile file_output(destination_path.Data(), "RECREATE");
    if (file_output.IsZombie())
        return;
    std::array<TVectorD, 8> vec_means;
    std::array<TVectorD, 8> vec_eigenvalues;
    std::array<TMatrixD, 8> mat_modes; // 每条27×27，列为时间形状，行为25..675ns采样点。
    std::array<TMatrixD, 8> mat_modes_transpose; // 每条27×27，行用于计算主成分系数u_k^T*(r-mu)。
    for (int i_channel_combined = 0; i_channel_combined < 8; ++i_channel_combined) {
        if (training_moments[i_channel_combined].count < 28) {
            std::cerr << "Insufficient training events for " << channel_titles[i_channel_combined] << '\n';
            return;
        }
        vec_means[i_channel_combined].ResizeTo(27);
        vec_means[i_channel_combined] = training_moments[i_channel_combined].sum;
        vec_means[i_channel_combined] *= 1. / training_moments[i_channel_combined].count;
        TMatrixDSym mat_vwave(training_moments[i_channel_combined].square); // 27x27，逐事件残差的训练协方差。
        mat_vwave.Rank1Update(vec_means[i_channel_combined], -double(training_moments[i_channel_combined].count));
        mat_vwave *= 1. / (training_moments[i_channel_combined].count - 1);
        TMatrixDSymEigen eigen_decomposition(mat_vwave);
        vec_eigenvalues[i_channel_combined].ResizeTo(27);
        vec_eigenvalues[i_channel_combined] = eigen_decomposition.GetEigenValues();
        mat_modes[i_channel_combined].ResizeTo(27, 27);
        mat_modes[i_channel_combined] = eigen_decomposition.GetEigenVectors();
        for (int i_mode = 0; i_mode < 27; ++i_mode) {
            // component为只读列视图；可写列视图的*=操作只改变modes中的第k个形状的符号。
            const TMatrixDColumn_const column_component(mat_modes[i_channel_combined], i_mode);
            int pivot_index = 0;
            for (int i_sample = 1; i_sample < 27; ++i_sample) {
                if (std::abs(column_component(i_sample)) > std::abs(column_component(pivot_index)))
                    pivot_index = i_sample;
            }
            if (column_component(pivot_index) < 0.)
                TMatrixDColumn(mat_modes[i_channel_combined], i_mode) *= -1.;
        }
        // 显式转置为独立投影矩阵，源modes仍按列保存形状；每条只构造一次。
        mat_modes_transpose[i_channel_combined].ResizeTo(27, 27);
        mat_modes_transpose[i_channel_combined].Transpose(mat_modes[i_channel_combined]);
        file_output.cd();
        mat_vwave.Write(Form("Vwave_channel_%d", i_channel_combined));
        vec_means[i_channel_combined].Write(Form("training_mean_channel_%d", i_channel_combined));
        vec_eigenvalues[i_channel_combined].Write(Form("eigenvalues_channel_%d", i_channel_combined));
        mat_modes[i_channel_combined].Write(Form("modes_channel_%d", i_channel_combined));
    }

    // ===== 3. 独立验证投影、保留K个模式的描述能力及原有扣除后的变化 =====
    int i_channel_index = 0, i_version = 0, ne = 0, i_category = 0;
    Long64_t source = 0;
    double integral = 0., peak = 0., score[27]{}, centered_energy = 0.;
    TTree t_scores("validation_scores", "Odd source projections onto fixed even-source PCA; diagnostic only");
    t_scores.SetAutoSave(0);
    t_scores.Branch("index", &i_channel_index);
    t_scores.Branch("source_entry", &source);
    t_scores.Branch("version", &i_version);
    t_scores.Branch("ne", &ne);
    t_scores.Branch("category", &i_category);
    t_scores.Branch("integral", &integral);
    t_scores.Branch("peak", &peak);
    t_scores.Branch("score", score, "score[27]/D");
    t_scores.Branch("centered_energy", &centered_energy);
    double sum[8][2][27]{}, square[8][2][27]{}, score_sum[8][2][27]{}, score_square[8][2][27]{};
    Long64_t channel_counts[8][2]{};
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        auto* dir_corrected = file_correction.GetDirectory(Form("%c", 'X' + i_axis));
        if (!dir_corrected) {
            std::cerr << "Missing correction validation directory\n";
            return;
        }
        TDirectory& dir_corrected_ref = *dir_corrected;
        auto* t_tree = dir_corrected_ref.Get<TTree>("validation_corrections");
        if (!t_tree)
            return;
        int i_channel = 0;
        double before[28]{}, after[28]{};
        t_tree->SetBranchAddress("channel", &i_channel);
        t_tree->SetBranchAddress("source_entry", &source);
        t_tree->SetBranchAddress("ne", &ne);
        t_tree->SetBranchAddress("category", &i_category);
        t_tree->SetBranchAddress("before", before);
        t_tree->SetBranchAddress("after", after);
        for (Long64_t i_entry = 0; i_entry < t_tree->GetEntries(); ++i_entry) {
            if (t_tree->GetEntry(i_entry) <= 0)
                return;
            i_channel_index = i_channel + (i_axis == 0 ? 0 : 5);
            const auto feature = feature_map.find({source, i_channel_index});
            if (ne <= 0 || feature == feature_map.end())
                continue;
            integral = feature->second.integral;
            peak = feature->second.peak;
            // 同一验证事例逐版本处理：0为修正前，1为既有MC-ne修正后；均投影到同一训练模式。
            for (i_version = 0; i_version < 2; ++i_version) {
                const double* vec_residual = i_version == 0 ? before : after;
                ++channel_counts[i_channel_index][i_version];
                // 独立复制非零时刻的残差并中心化：a=U^T*(r-mu)，能量为sum_j(r_j-mu_j)^2。
                TVectorD centered_residual(27, vec_residual + 1);
                centered_residual -= vec_means[i_channel_index];
                const TVectorD vec_coefficients = mat_modes_transpose[i_channel_index] * centered_residual;
                centered_energy = centered_residual.Norm2Sqr();
                // score是ROOT树的导出缓冲区；复制投影系数，不修改原残差或投影矩阵。
                std::copy(vec_coefficients.GetMatrixArray(), vec_coefficients.GetMatrixArray() + 27, score);
                for (int i_sample = 0; i_sample < 27; ++i_sample) {
                    sum[i_channel_index][i_version][i_sample] += vec_residual[i_sample + 1];
                    square[i_channel_index][i_version][i_sample] += vec_residual[i_sample + 1] * vec_residual[i_sample + 1];
                }
                for (int i_mode = 0; i_mode < 27; ++i_mode) {
                    score_sum[i_channel_index][i_version][i_mode] += score[i_mode];
                    score_square[i_channel_index][i_version][i_mode] += score[i_mode] * score[i_mode];
                }
                t_scores.Fill();
            }
        }
    }
    file_output.cd();
    t_scores.Write("", TObject::kOverwrite);
    t_scores.ResetBranchAddresses();
    // ===== 4. 检验答案：独立验证方差、理想投影剩余RMS及总体B分别统计 =====
    double time_values[27], component_number[27], train_fraction[27], train_cumulative[27];
    double validation_fraction[2][27], validation_remaining[2][27], mean[2][27], sem[2][27];
    for (int i_sample = 0; i_sample < 27; ++i_sample) {
        time_values[i_sample] = 25. * (i_sample + 1);
        component_number[i_sample] = i_sample + 1;
    }
    Long64_t n_train = 0, n_valid = 0;
    double fraction_3 = 0., validation_3 = 0., b_before = 0., b_after = 0.;
    TTree t_summary("pca_summary", "Each strip separately; centered variance is not pooled mean bias B");
    t_summary.Branch("index", &i_channel_index);
    t_summary.Branch("training_count", &n_train);
    t_summary.Branch("validation_count", &n_valid);
    t_summary.Branch("training_fraction3", &fraction_3);
    t_summary.Branch("validation_fraction3", &validation_3);
    t_summary.Branch("B_before", &b_before);
    t_summary.Branch("B_after", &b_after);
    t_summary.Branch("training_fraction", train_fraction, "training_fraction[27]/D");
    t_summary.Branch("validation_fraction_before", validation_fraction[0], "validation_fraction_before[27]/D");
    t_summary.Branch("validation_fraction_after", validation_fraction[1], "validation_fraction_after[27]/D");
    t_summary.Branch("remaining_rms_before", validation_remaining[0], "remaining_rms_before[27]/D");
    t_summary.Branch("remaining_rms_after", validation_remaining[1], "remaining_rms_after[27]/D");
    gStyle->SetOptStat(0);
    for (i_channel_index = 0; i_channel_index < 8; ++i_channel_index) {
        n_train = training_moments[i_channel_index].count;
        n_valid = channel_counts[i_channel_index][0];
        if (n_valid < 2)
            return;
        const double variance_trace = vec_eigenvalues[i_channel_index].Sum();
        double cumulative_fraction = 0.;
        for (int i_mode = 0; i_mode < 27; ++i_mode) {
            train_fraction[i_mode] = std::max(0., vec_eigenvalues[i_channel_index](i_mode)) / variance_trace;
            cumulative_fraction += train_fraction[i_mode];
            train_cumulative[i_mode] = cumulative_fraction;
        }
        double B[2]{};
        for (int i_version_index = 0; i_version_index < 2; ++i_version_index) {
            double total_variance = 0., total_energy = 0.;
            for (int i_mode = 0; i_mode < 27; ++i_mode) {
                const double a = score_sum[i_channel_index][i_version_index][i_mode] / n_valid;
                validation_fraction[i_version_index][i_mode] = std::max(0., score_square[i_channel_index][i_version_index][i_mode] / n_valid - a * a);
                total_variance += validation_fraction[i_version_index][i_mode];
                total_energy += score_square[i_channel_index][i_version_index][i_mode] / n_valid;
                mean[i_version_index][i_mode] = sum[i_channel_index][i_version_index][i_mode] / n_valid;
                sem[i_version_index][i_mode] = std::sqrt(std::max(0., (square[i_channel_index][i_version_index][i_mode] / n_valid - mean[i_version_index][i_mode] * mean[i_version_index][i_mode]) / (n_valid - 1)));
                B[i_version_index] += mean[i_version_index][i_mode] * mean[i_version_index][i_mode] / 27.;
            }
            for (int i_mode = 0; i_mode < 27; ++i_mode) {
                validation_fraction[i_version_index][i_mode] /= total_variance;
                total_energy -= score_square[i_channel_index][i_version_index][i_mode] / n_valid;
                validation_remaining[i_version_index][i_mode] = std::sqrt(std::max(0., total_energy) / 27.);
            }
        }
        fraction_3 = train_cumulative[2];
        validation_3 = validation_fraction[0][0] + validation_fraction[0][1] + validation_fraction[0][2];
        b_before = std::sqrt(B[0]);
        b_after = std::sqrt(B[1]);
        t_summary.Fill();
        std::cout << channel_titles[i_channel_index] << " train=" << n_train << " valid=" << n_valid << " PC1=" << train_fraction[0] << " PC1..3=" << fraction_3
                  << " held-out=" << validation_3 << '\n';

        // 每条一张总画布：平均残差、前三模式、方差占比、理想投影剩余RMS。
        TCanvas c_canvas(Form("pca_channel_%d", i_channel_index), channel_titles[i_channel_index], 1400, 900);
        c_canvas.Divide(2, 2);
        c_canvas.cd(1);
        TGraphErrors g_before(27, time_values, mean[0], nullptr, sem[0]);
        g_before.SetTitle(Form("%s | pooled mean;Time [ns];Mean residual [signal units]", channel_titles[i_channel_index]));
        double value_low = 0., value_high = 0.;
        for (int i_version_index = 0; i_version_index < 2; ++i_version_index) {
            for (int i_sample = 0; i_sample < 27; ++i_sample) {
                value_low = std::min(value_low, mean[i_version_index][i_sample] - sem[i_version_index][i_sample]);
                value_high = std::max(value_high, mean[i_version_index][i_sample] + sem[i_version_index][i_sample]);
            }
        }
        g_before.SetMinimum(value_low - .1 * (value_high - value_low));
        g_before.SetMaximum(value_high + .25 * (value_high - value_low));
        g_before.SetLineColor(kBlue);
        g_before.SetMarkerColor(kBlue);
        g_before.DrawClone("ALP");
        TGraphErrors g_after(27, time_values, mean[1], nullptr, sem[1]);
        g_after.SetLineColor(kRed);
        g_after.SetMarkerColor(kRed);
        g_after.DrawClone("LP SAME");
        TLegend legend_mean(.5, .7, .89, .89);
        legend_mean.AddEntry(&g_before, "Before + SEM", "l");
        legend_mean.AddEntry(&g_after, "Existing correction + SEM", "l");
        legend_mean.DrawClone();
        TLine g_zero(25., 0., 675., 0.);
        g_zero.SetLineStyle(2);
        g_zero.DrawClone();
        c_canvas.cd(2);
        TLegend legend_mode(.62, .68, .89, .89);
        const int colors[]{kBlue, kRed, kGreen + 2};
        for (int i_mode = 0; i_mode < 3; ++i_mode) {
            // 图需要连续数组：从只读列视图复制出独立向量，保持modes原值。
            const TVectorD vec_mode(TMatrixDColumn_const(mat_modes[i_channel_index], i_mode));
            TGraph g_graph(27, time_values, vec_mode.GetMatrixArray());
            g_graph.SetTitle(Form("%s | train modes, unit L2;Time [ns];Mode component", channel_titles[i_channel_index]));
            g_graph.SetLineColor(colors[i_mode]);
            if (i_mode == 0) {
                g_graph.SetMinimum(-1.);
                g_graph.SetMaximum(1.);
            }
            auto* graph_drawn = g_graph.DrawClone(i_mode == 0 ? "AL" : "L SAME");
            legend_mode.AddEntry(graph_drawn, Form("PC%d (%.2f%%)", i_mode + 1, 100. * train_fraction[i_mode]), "l");
        }
        legend_mode.DrawClone();
        g_zero.DrawClone();
        c_canvas.cd(3);
        TGraph g_train(27, component_number, train_fraction);
        g_train.SetTitle("Per-mode centered variance;Component;Fraction");
        g_train.SetLineColor(kBlack);
        g_train.SetMinimum(0.);
        g_train.SetMaximum(1.);
        g_train.DrawClone("ALP");
        TLegend legend_variance(.48, .68, .89, .89);
        legend_variance.AddEntry(&g_train, "Training", "l");
        for (int i_version_index = 0; i_version_index < 2; ++i_version_index) {
            TGraph g_graph(27, component_number, validation_fraction[i_version_index]);
            g_graph.SetLineColor(i_version_index == 0 ? kBlue : kRed);
            auto* graph_drawn = g_graph.DrawClone("LP SAME");
            legend_variance.AddEntry(graph_drawn, i_version_index == 0 ? "Validation before" : "Validation existing correction", "l");
        }
        legend_variance.DrawClone();
        c_canvas.cd(4);
        TLegend legend_remaining(.4, .7, .89, .89);
        for (int i_version_index = 0; i_version_index < 2; ++i_version_index) {
            TGraph g_graph(27, component_number, validation_remaining[i_version_index]);
            g_graph.SetTitle("Ideal projection only (not deployable);Number of retained modes;Remaining waveform RMS");
            g_graph.SetLineColor(i_version_index == 0 ? kBlue : kRed);
            if (i_version_index == 0) {
                g_graph.SetMinimum(0.);
                g_graph.SetMaximum(1.15 * std::max(validation_remaining[0][0], validation_remaining[1][0]));
            }
            auto* graph_drawn = g_graph.DrawClone(i_version_index == 0 ? "ALP" : "LP SAME");
            legend_remaining.AddEntry(graph_drawn, i_version_index == 0 ? "Before" : "Existing correction", "l");
        }
        legend_remaining.DrawClone();
        c_canvas.Write();

        // 同一条PC1..3与ne、真实波形积分、正峰值的二维关系；全保留验证样本。
        TCanvas c_correlations(Form("pca_scores_channel_%d", i_channel_index), channel_titles[i_channel_index], 1700, 1100);
        c_correlations.Divide(3, 3);
        const char* variable_names[]{"ne", "integral", "peak"};
        const char* variable_labels[]{"Avalanche ne [electrons]", "Signal integral [signal units ns]", "Positive peak [signal units]"};
        for (int i_mode = 0; i_mode < 3; ++i_mode) {
            for (int feature = 0; feature < 3; ++feature) {
                c_correlations.cd(3 * i_mode + feature + 1);
                gPad->SetRightMargin(.16);
                gPad->SetLeftMargin(.15);
                gPad->SetLogz();
                const TString histogram_name = Form("score_relation_c%d_k%d_f%d", i_channel_index, i_mode, feature);
                t_scores.Draw(Form("score[%d]:%s>>%s(70,0,0,70,0,0)", i_mode, variable_names[feature], histogram_name.Data()),
                            Form("index==%d && version==0", i_channel_index), "goff");
                auto* h_histogram = dynamic_cast<TH2*>(gDirectory->Get(histogram_name));
                if (!h_histogram)
                    return;
                h_histogram->SetTitle(Form("%s | PC%d; %s;PC%d score [signal units]", channel_titles[i_channel_index], i_mode + 1, variable_labels[feature], i_mode + 1));
                h_histogram->DrawCopy("COLZ");
                delete h_histogram;
            }
        }
        c_correlations.Write();
    }
    t_summary.Write();
    TNamed("reference_file", reference_file).Write();
    TNamed("correction_file", correction_file).Write();
    TNamed(
        "definition",
        "Each strip independently; ne>0; signed neighbor/center integral >0.01. Same own-strip equal-integral reference and original H "
        "(tau50ns dt25ns). Even-source PCA training, odd-source held-out validation. 27 samples25..675ns; centered covariance, no per-time "
        "standardization. Descending unit-L2 eigenvectors, largest absolute entry positive. Actual signal integral and positive peak are "
        "recomputed from raw shaped waveform, not residual integral. Existing correction is unchanged saved MC-ne-template subtraction, "
        "includes untouched tails. Projection coefficients use residual itself and are descriptive, not predictive correction. PCA "
        "variance fractions describe event fluctuations, B separately measures ungrouped mean. Validation remaining RMS projects "
        "r-training_mean onto first K modes, not a deployed model; no train leakage in modes, original reference uses fixed even-source "
        "training. Sample scope inherited from reference_file; PCA train and validation use the same prepared scope.")
        .Write();
    file_output.Close();
    std::cout << "Saved " << destination_path << '\n';
}
