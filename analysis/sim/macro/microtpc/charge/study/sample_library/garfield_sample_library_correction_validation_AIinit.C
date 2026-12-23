#include <TFile.h>
#include <TTree.h>
#include <TMatrixD.h>
#include <TVectorD.h>
#include <TCanvas.h>
#include <TH1F.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPaveText.h>
#include <TNamed.h>
#include <array>
#include <vector>
#include <algorithm>
#include <cmath>
#include <iostream>
#include "../../../../../pubilc/RootPlotUtils.h"
#include <TParameter.h>
#include <TSystem.h>
#include <TRandom3.h>
#include <map>
#include <TDirectory.h>

namespace {
// 0..3是单事件的插值范围分类；4只用于全部正ne的合并评价，不是额外事件类别。
enum NeSelection { InterpolationRange = 0, LowerNeTail = 1, UpperNeTail = 2, ZeroNe = 3, AllPositiveNe = 4 };
struct ResidualTemplateRecord {
    Long64_t source = 0;
    int ne = 0, channel = 0, group = 0;
    std::array<double, 28> residual{};
};
struct ResidualTemplateMoments {
    Long64_t count = 0;
    double charge = 0.;
    std::array<double, 28> sum{}, square{};
};
// 【修正训练/独立验证】偶数来源按6个ne组估计平均残差；奇数来源只在训练均值节点之间插值。
// 同条积分匹配后的初始残差共用固定训练参考，范围外与ne0原样保留，不因修正表现改变样本。
void train_and_correct(TTree& t_sampled, TDirectory& dir_model, TDirectory& dir_reference, TDirectory& dir_output, int i_axis) {
    // ===== 1. 固定对应条参考，从共用采样树拆分训练与验证残差 =====
    const auto* mat_h = dir_model.Get<TMatrixD>("H");
    const auto* reference = dir_reference.Get<TMatrixD>("training_channel_mean_reference");
    const auto* edges = dir_model.Get<TVectorD>("training_charge_quantiles");
    if (!mat_h || !reference || !edges)
        return;
    const int n_channels = i_axis == 0 ? 5 : 3;
    double reference_integral[5]{};
    for (int i_channel_combined = 0; i_channel_combined < n_channels; ++i_channel_combined) {
        for (int i_sample = 0; i_sample < 28; ++i_sample)
            reference_integral[i_channel_combined] += 25. * (*reference)(i_channel_combined, i_sample);
        if (reference_integral[i_channel_combined] == 0. || !std::isfinite(reference_integral[i_channel_combined])) {
            std::cerr << "Zero or invalid mean-reference integral\n";
            return;
        }
    }
    const char* x_titles[]{"X central", "X left neighbor", "X right neighbor", "X between left", "X between right"};
    const char* y_titles[]{"Y central", "Y left neighbor", "Y right neighbor"};
    const auto* channel_titles = i_axis == 0 ? x_titles : y_titles;
    std::array<std::array<ResidualTemplateMoments, 6>, 5> training_moments;
    std::vector<ResidualTemplateRecord> validation_records;
    {
        Long64_t source = 0;
        int ne = 0;
        double shaped[8][28]{};
        t_sampled.SetBranchAddress("source_entry", &source);
        t_sampled.SetBranchAddress("ne", &ne);
        t_sampled.SetBranchAddress("shaped", shaped);
        for (Long64_t i_entry = 0; i_entry < t_sampled.GetEntries(); ++i_entry) {
            if (t_sampled.GetEntry(i_entry) <= 0)
                return;
            std::array<std::array<double, 28>, 5> observed{};
            double integral_values[5]{};
            for (int i_channel_combined = 0; i_channel_combined < n_channels; ++i_channel_combined) {
                for (int i_sample = 0; i_sample < 28; ++i_sample) {
                    observed[i_channel_combined][i_sample] = i_axis == 0 ? shaped[i_channel_combined][i_sample] : -shaped[5 + i_channel_combined][i_sample];
                    integral_values[i_channel_combined] += 25. * observed[i_channel_combined][i_sample];
                }
            }
            int group_bin = -1;
            if (ne != 0) {
                group_bin = 0;
                while (group_bin < 5 && !(ne < edges->GetMatrixArray()[1 + group_bin]))
                    ++group_bin;
            }
            for (int i_channel_combined = 0; i_channel_combined < n_channels; ++i_channel_combined) {
                if ((i_channel_combined == 1 || i_channel_combined == 2) && !(integral_values[0] != 0. && integral_values[i_channel_combined] / integral_values[0] > .01))
                    continue;
                ResidualTemplateRecord row;
                row.source = source;
                row.ne = ne;
                row.channel = i_channel_combined;
                row.group = group_bin;
                const double scale_factor = integral_values[i_channel_combined] / reference_integral[i_channel_combined];
                for (int i_sample = 0; i_sample < 28; ++i_sample)
                    row.residual[i_sample] = observed[i_channel_combined][i_sample] - scale_factor * (*reference)(i_channel_combined, i_sample);
                if (source % 2 == 0) {
                    if (ne == 0)
                        continue;
                    auto& sum = training_moments[i_channel_combined][group_bin];
                    ++sum.count;
                    sum.charge += ne;
                    for (int i_sample = 0; i_sample < 28; ++i_sample) {
                        sum.sum[i_sample] += row.residual[i_sample];
                        sum.square[i_sample] += row.residual[i_sample] * row.residual[i_sample];
                    }
                } else
                    validation_records.push_back(row);
            }
        }
        t_sampled.ResetBranchAddresses();
    }
    // ===== 2. 训练答案：6组平均残差与组平均ne节点，只使用偶数来源 =====
    dir_output.cd();
    std::array<std::array<double, 6>, 5> node_means{};
    std::array<std::array<std::array<double, 28>, 6>, 5> template_waveforms{};
    int i_channel = 0, i_group = 0, i_category = 0;
    Long64_t count = 0, source = 0;
    double mean_charge = 0.;
    std::array<double, 28> mean{}, sem{};
    double time_values[28];
    for (int i_sample = 0; i_sample < 28; ++i_sample)
        time_values[i_sample] = 25. * i_sample;
    const int colors[]{kBlue, kCyan + 2, kGreen + 2, kOrange + 1, kRed, kMagenta};
    TTree t_training("training_templates", "Even-source positive-ne group mean residual templates");
    t_training.Branch("channel", &i_channel);
    t_training.Branch("group", &i_group);
    t_training.Branch("count", &count);
    t_training.Branch("mean_ne", &mean_charge);
    t_training.Branch("mean", mean.data(), "mean[28]/D");
    t_training.Branch("sem", sem.data(), "sem[28]/D");
    TCanvas c_training("training_residual_templates", "Train-only group mean residuals", 1800, n_channels > 3 ? 1000 : 500);
    c_training.Divide(3, n_channels > 3 ? 2 : 1);
    for (i_channel = 0; i_channel < n_channels; ++i_channel) {
        c_training.cd(i_channel + 1);
        gPad->SetLeftMargin(.15);
        gPad->SetRightMargin(.05);
        TLegend legend_curves(.5, .59, .89, .89);
        legend_curves.SetTextSize(.025);
        for (i_group = 0; i_group < 6; ++i_group) {
            const auto& sum = training_moments[i_channel][i_group];
            if (sum.count < 2) {
                std::cerr << "Insufficient training group\n";
                return;
            }
            count = sum.count;
            mean_charge = sum.charge / count;
            node_means[i_channel][i_group] = mean_charge;
            for (int i_sample = 0; i_sample < 28; ++i_sample) {
                mean[i_sample] = sum.sum[i_sample] / count;
                sem[i_sample] = std::sqrt(std::max(0., (sum.square[i_sample] / count - mean[i_sample] * mean[i_sample]) / (count - 1)));
                template_waveforms[i_channel][i_group][i_sample] = mean[i_sample];
            }
            t_training.Fill();
        }
        double value_low = 0., value_high = 0.;
        for (int i_group_plot = 0; i_group_plot < 6; ++i_group_plot) {
            const auto& sum = training_moments[i_channel][i_group_plot];
            for (int i_sample = 0; i_sample < 28; ++i_sample) {
                const double m = template_waveforms[i_channel][i_group_plot][i_sample];
                const double e = std::sqrt(std::max(0., (sum.square[i_sample] / sum.count - m * m) / (sum.count - 1)));
                value_low = std::min(value_low, m - e);
                value_high = std::max(value_high, m + e);
            }
        }
        auto* frame_axis = gPad->DrawFrame(0., value_low - .1 * (value_high - value_low), 675., value_high + .2 * (value_high - value_low));
        frame_axis->SetTitle(Form("%s | train;Time [ns];Mean residual", channel_titles[i_channel]));
        for (int i_group_plot = 0; i_group_plot < 6; ++i_group_plot) {
            const auto& sum = training_moments[i_channel][i_group_plot];
            for (int i_sample = 0; i_sample < 28; ++i_sample)
                sem[i_sample] = std::sqrt(
                    std::max(0., (sum.square[i_sample] / sum.count - template_waveforms[i_channel][i_group_plot][i_sample] * template_waveforms[i_channel][i_group_plot][i_sample]) / (sum.count - 1)));
            TGraphErrors g_curve(28, time_values, template_waveforms[i_channel][i_group_plot].data(), nullptr, sem.data());
            g_curve.SetLineColor(colors[i_group_plot]);
            g_curve.SetMarkerColor(colors[i_group_plot]);
            g_curve.SetMarkerStyle(20);
            g_curve.SetMarkerSize(.3);
            legend_curves.AddEntry(g_curve.DrawClone("LP SAME"), Form("Q=%.1f, N=%lld", node_means[i_channel][i_group_plot], sum.count), "lp");
        }
        legend_curves.DrawClone();
    }

    // ===== 3. 独立验证：插值扣除整条残差波形，不外推，不更换验证样本 =====
    int ne = 0;
    std::array<double, 28> before{}, after{};
    double integral_before = 0., integral_after = 0.;
    TTree t_events("validation_corrections", "Odd-source validation; category0 interpolated,1 low,2 high,3 ne0 unchanged");
    t_events.SetAutoSave(0); // 最后集中写一次，避免大样本自动保存生成重复key。
    t_events.Branch("source_entry", &source);
    t_events.Branch("channel", &i_channel);
    t_events.Branch("ne", &ne);
    t_events.Branch("group", &i_group);
    t_events.Branch("category", &i_category);
    t_events.Branch("before", before.data(), "before[28]/D");
    t_events.Branch("after", after.data(), "after[28]/D");
    t_events.Branch("integral_before", &integral_before);
    t_events.Branch("integral_after", &integral_after);
    for (const auto& row : validation_records) {
        source = row.source;
        i_channel = row.channel;
        ne = row.ne;
        i_group = row.group;
        before = row.residual;
        after = before;
        i_category = ne == 0 ? ZeroNe : ne < node_means[i_channel][0] ? LowerNeTail : ne > node_means[i_channel][5] ? UpperNeTail : InterpolationRange;
        if (i_category == InterpolationRange) {
            int left_index = 0;
            while (left_index < static_cast<int>(node_means[i_channel].size()) && !(ne < node_means[i_channel][left_index]))
                ++left_index;
            --left_index;
            left_index = std::min(left_index, 4);
            const double interp_weight = (ne - node_means[i_channel][left_index]) / (node_means[i_channel][left_index + 1] - node_means[i_channel][left_index]);
            for (int i_sample = 0; i_sample < 28; ++i_sample)
                after[i_sample] -= (1. - interp_weight) * template_waveforms[i_channel][left_index][i_sample] + interp_weight * template_waveforms[i_channel][left_index + 1][i_sample];
        }
        integral_before = 0.;
        integral_after = 0.;
        for (int i_sample = 0; i_sample < 28; ++i_sample) {
            integral_before += 25. * before[i_sample];
            integral_after += 25. * after[i_sample];
        }
        t_events.Fill();
    }

    // ===== 4. 保存固定模型与同源前后记录，后续评价阶段统一计算验证统计 =====
    c_training.Write();
    t_training.Write();
    t_events.Write("", TObject::kOverwrite);
    reference->Write("fixed_channel_mean_reference");
    mat_h->Write("H");
    edges->Write("training_charge_quantiles");
    TNamed("definition",
           "Train even source positive-ne, validate odd. Fixed own-strip post-cut positive-ne training mean waveform, Y flipped. Initial "
           "residual=y-(I_y/I_mean)*mean, full 28-sample 25ns signed integral. Independent neighbor integral ratio>.01. Train six "
           "ne-conditional mean residual waveforms, pointwise interpolate versus train mean ne. No extrapolation outside first/last node; "
           "those validation events and ne0 unchanged, separately counted. Same validation events before/after. Both initial residual and "
           "learned mean templates have zero integral up to rounding. SEM excludes reference/template estimation uncertainty. MC ne is "
           "still used to select/interpolate correction template, but not initial reference scale. No new polynomial fitting or charge "
           "reconstruction changes.")
        .Write();
}
struct EvaluationMoments {
    Long64_t count = 0;
    double charge = 0.;
    double sum[2][28]{}, square[2][28]{};
};
struct BootstrapResidualPair {
    int source = 0, channel = 0;
    double before[27]{}, after[27]{};
};

// 同一条每个事件只计一次；二阶矩用于总体SEM及逐事件RMS。
void accumulate_residual_pair(EvaluationMoments& moments, int ne, const double* before, const double* after) {
    ++moments.count;
    moments.charge += ne;
    for (int i_sample = 0; i_sample < 28; ++i_sample) {
        moments.sum[0][i_sample] += before[i_sample];
        moments.sum[1][i_sample] += after[i_sample];
        moments.square[0][i_sample] += before[i_sample] * before[i_sample];
        moments.square[1][i_sample] += after[i_sample] * after[i_sample];
    }
}
// 【检验答案】从相同前后记录求全样本B、事件RMS及分组曲线；范围内对照单列。
// 配对bootstrap按source成组保留前后/时间/X-Y相关，误差只包含固定训练模型下的验证统计。
void evaluate_correction(TFile& file, TDirectory& dir_output, int n_bootstrap_replicates, UInt_t seed, bool is_all_positive) {
    using namespace SimAnalysis;
    // ===== 1. 读取同批修正前后记录，主样本与范围外样本分开 =====
    TString input_definitions[2];
    const int primary_category = is_all_positive ? AllPositiveNe : InterpolationRange;
    const char* channel_titles[]{"X central",       "X left neighbor", "X right neighbor", "X between left",
                         "X between right", "Y central",       "Y left neighbor",  "Y right neighbor"};
    EvaluationMoments scope_moments[8][5]; // category0范围内、1低端、2高端、3ne0、4全部正ne。
    EvaluationMoments group_moments[8][6];
    std::vector<BootstrapResidualPair> bootstrap_rows;
    std::map<Long64_t, int> source_index;
    std::vector<Long64_t> source_ids;
    for (int i_direction_index = 0; i_direction_index < 2; ++i_direction_index) {
        TDirectory& dir_input = *file.GetDirectory(Form("%c", 'X' + i_direction_index));
        if (const auto* named_definition = dir_input.Get<TNamed>("definition"))
            input_definitions[i_direction_index] = named_definition->GetTitle();
        auto* t_validation = dir_input.Get<TTree>("validation_corrections");
        if (!t_validation)
            return;
        Long64_t source = 0;
        int i_channel = 0, ne = 0, i_group = 0, i_category = 0;
        double before[28]{}, after[28]{};
        t_validation->SetBranchAddress("source_entry", &source);
        t_validation->SetBranchAddress("channel", &i_channel);
        t_validation->SetBranchAddress("ne", &ne);
        t_validation->SetBranchAddress("group", &i_group);
        t_validation->SetBranchAddress("category", &i_category);
        t_validation->SetBranchAddress("before", before);
        t_validation->SetBranchAddress("after", after);
        for (Long64_t i_entry = 0; i_entry < t_validation->GetEntries(); ++i_entry) {
            if (t_validation->GetEntry(i_entry) <= 0)
                return;

            const int i_channel_combined = i_direction_index == 0 ? i_channel : 5 + i_channel;
            accumulate_residual_pair(scope_moments[i_channel_combined][i_category], ne, before, after);
            if (ne > 0)
                accumulate_residual_pair(scope_moments[i_channel_combined][AllPositiveNe], ne, before, after);
            if (i_category != InterpolationRange && !(is_all_positive && ne > 0))
                continue;
            accumulate_residual_pair(group_moments[i_channel_combined][i_group], ne, before, after);
            auto found_source = source_index.find(source);
            if (found_source == source_index.end()) {
                const int i_channel_record = source_ids.size();
                found_source = source_index.emplace(source, i_channel_record).first;
                source_ids.push_back(source);
            }
            BootstrapResidualPair row;
            row.source = found_source->second;
            row.channel = i_channel_combined;
            for (int i_sample = 0; i_sample < 27; ++i_sample) {
                row.before[i_sample] = before[i_sample + 1];
                row.after[i_sample] = after[i_sample + 1];
            }
            bootstrap_rows.push_back(row);
        }
        t_validation->ResetBranchAddresses();
    }
    if (source_ids.empty()) {
        std::cerr << "No in-range evaluation events\n";
        return;
    }

    // ===== 2. 来源ID配对重抽样，保留时间相关、前后相关及同源条间相关 =====
    dir_output.cd();
    TRandom3 random_engine(seed);
    std::vector<int> vec_multiplicity(source_ids.size());
    // 仅在统计导出时并排放置前后指标；16列是8根条的B_before/B_after，不含真值或电荷求和值。
    TMatrixD mat_bootstrap_b(n_bootstrap_replicates, 16);
    int i_replicate = 0;
    Long64_t bootstrap_count[8]{};
    double b_before[8]{}, b_after[8]{}, delta_b[8]{};
    double mean_before[8][28]{}, mean_after[8][28]{};
    TTree t_bootstrap("paired_bootstrap", "Whole source event resampling; templates fixed; mean arrays retain time correlation");
    t_bootstrap.Branch("replicate", &i_replicate);
    t_bootstrap.Branch("count", bootstrap_count, "count[8]/L");
    t_bootstrap.Branch("B_before", b_before, "B_before[8]/D");
    t_bootstrap.Branch("B_after", b_after, "B_after[8]/D");
    t_bootstrap.Branch("delta_B", delta_b, "delta_B[8]/D");
    t_bootstrap.Branch("mean_before", mean_before, "mean_before[8][28]/D");
    t_bootstrap.Branch("mean_after", mean_after, "mean_after[8][28]/D");
    for (i_replicate = 0; i_replicate < n_bootstrap_replicates; ++i_replicate) {
        std::fill(vec_multiplicity.begin(), vec_multiplicity.end(), 0);
        for (size_t i_draw = 0; i_draw < source_ids.size(); ++i_draw)
            ++vec_multiplicity[random_engine.Integer(source_ids.size())];
        for (int i_channel_combined = 0; i_channel_combined < 8; ++i_channel_combined) {
            bootstrap_count[i_channel_combined] = 0;
            for (int i_sample = 0; i_sample < 28; ++i_sample) {
                mean_before[i_channel_combined][i_sample] = 0.;
                mean_after[i_channel_combined][i_sample] = 0.;
            }
        }
        for (const auto& row : bootstrap_rows) {
            const int sample_weight = vec_multiplicity[row.source];
            if (!sample_weight)
                continue;
            const int i_channel_combined = row.channel;
            bootstrap_count[i_channel_combined] += sample_weight;
            for (int i_sample = 0; i_sample < 27; ++i_sample) {
                mean_before[i_channel_combined][i_sample + 1] += sample_weight * row.before[i_sample];
                mean_after[i_channel_combined][i_sample + 1] += sample_weight * row.after[i_sample];
            }
        }
        for (int i_channel_combined = 0; i_channel_combined < 8; ++i_channel_combined) {
            if (!bootstrap_count[i_channel_combined]) {
                std::cerr << "Empty bootstrap channel; use more source events\n";
                return;
            }
            for (int i_sample = 1; i_sample < 28; ++i_sample) {
                mean_before[i_channel_combined][i_sample] /= bootstrap_count[i_channel_combined];
                mean_after[i_channel_combined][i_sample] /= bootstrap_count[i_channel_combined];
            }
            // 独立复制本轮前后27点均值；Norm2Sqr计算时间平方和，B不是逐事件RMS。
            const TVectorD vec_before_mean(27, mean_before[i_channel_combined] + 1);
            const TVectorD vec_after_mean(27, mean_after[i_channel_combined] + 1);
            b_before[i_channel_combined] = std::sqrt(vec_before_mean.Norm2Sqr() / 27.);
            b_after[i_channel_combined] = std::sqrt(vec_after_mean.Norm2Sqr() / 27.);
            delta_b[i_channel_combined] = b_before[i_channel_combined] - b_after[i_channel_combined];
            mat_bootstrap_b(i_replicate, 2 * i_channel_combined) = b_before[i_channel_combined];
            mat_bootstrap_b(i_replicate, 2 * i_channel_combined + 1) = b_after[i_channel_combined];
        }
        t_bootstrap.Fill();
        if ((i_replicate + 1) % 100 == 0)
            std::cout << "Bootstrap " << i_replicate + 1 << '/' << n_bootstrap_replicates << '\n';
    }
    const TMatrixD mat_v_bootstrap_b = Covariance(mat_bootstrap_b);
    const TVectorD vec_bootstrap_mean_b = Mean(mat_bootstrap_b);

    // ===== 3. 核心答案：B=各时刻事件均值的时间RMS，逐事件RMS另存 =====
    // 波形统计来自验证残差；VbootstrapB是指标估计量的协方差，不是波形Vwave。
    int i_channel_record = 0, i_axis = 0, i_channel = 0, i_category = 0, i_version = 0, i_group = -1;
    Long64_t count = 0;
    double mean_ne = 0., mean[28]{}, sem[28]{};
    double primary_before[8]{}, primary_after[8]{}, before_error[8]{}, after_error[8]{}, delta_error[8]{};
    double b_value_before = 0., b_value_after = 0., b_error_before = 0., b_error_after = 0., delta_b_metric = 0., delta_b_error_metric = 0.;
    double event_rms_before = 0., event_rms_after = 0., covariance_b = 0., bootstrap_delta_mean = 0.;
    TTree t_metrics("primary_metrics", "Ungrouped same-strip mean waveform B; errors=paired bootstrap sample SD, not SEM of replicates");
    t_metrics.Branch("index", &i_channel_record);
    t_metrics.Branch("direction", &i_axis);
    t_metrics.Branch("channel", &i_channel);
    t_metrics.Branch("count", &count);
    t_metrics.Branch("B_before", &b_value_before);
    t_metrics.Branch("B_after", &b_value_after);
    t_metrics.Branch("B_before_error", &b_error_before);
    t_metrics.Branch("B_after_error", &b_error_after);
    t_metrics.Branch("delta_B", &delta_b_metric);
    t_metrics.Branch("delta_B_error", &delta_b_error_metric);
    t_metrics.Branch("bootstrap_mean_delta_B", &bootstrap_delta_mean);
    t_metrics.Branch("bootstrap_cov_before_after", &covariance_b);
    t_metrics.Branch("event_rms_before", &event_rms_before);
    t_metrics.Branch("event_rms_after", &event_rms_after);
    for (i_channel_record = 0; i_channel_record < 8; ++i_channel_record) {
        i_axis = i_channel_record < 5 ? 0 : 1;
        i_channel = i_channel_record < 5 ? i_channel_record : i_channel_record - 5;
        const auto& sum = scope_moments[i_channel_record][primary_category];
        count = sum.count;
        double bias_square[2]{}, energy_values[2]{};
        for (int i_version = 0; i_version < 2; ++i_version) {
            for (int i_sample = 1; i_sample < 28; ++i_sample) {
                const double value = sum.sum[i_version][i_sample] / count;
                bias_square[i_version] += value * value;
                energy_values[i_version] += sum.square[i_version][i_sample];
            }
        }
        b_value_before = primary_before[i_channel_record] = std::sqrt(bias_square[0] / 27.);
        b_value_after = primary_after[i_channel_record] = std::sqrt(bias_square[1] / 27.);
        b_error_before = before_error[i_channel_record] = std::sqrt(std::max(0., mat_v_bootstrap_b(2 * i_channel_record, 2 * i_channel_record)));
        b_error_after = after_error[i_channel_record] = std::sqrt(std::max(0., mat_v_bootstrap_b(2 * i_channel_record + 1, 2 * i_channel_record + 1)));
        covariance_b = mat_v_bootstrap_b(2 * i_channel_record, 2 * i_channel_record + 1);
        delta_b_metric = b_value_before - b_value_after;
        delta_b_error_metric = delta_error[i_channel_record] = std::sqrt(std::max(0., b_error_before * b_error_before + b_error_after * b_error_after - 2. * covariance_b));
        bootstrap_delta_mean = vec_bootstrap_mean_b(2 * i_channel_record) - vec_bootstrap_mean_b(2 * i_channel_record + 1);
        event_rms_before = std::sqrt(energy_values[0] / (27. * count));
        event_rms_after = std::sqrt(energy_values[1] / (27. * count));
        t_metrics.Fill();
        std::cout << channel_titles[i_channel_record] << " N=" << count << " B=" << b_value_before << " -> " << b_value_after << "; delta=" << delta_b_metric << " +/- "
                  << delta_b_error_metric << '\n';
    }
    TTree t_selections("selection_summary",
                     "Category0 corrected range,1 low,2 high,3 ne0,4 all positive; no bootstrap errors outside primary scope");
    t_selections.Branch("index", &i_channel_record);
    t_selections.Branch("category", &i_category);
    t_selections.Branch("count", &count);
    t_selections.Branch("B_before", &b_value_before);
    t_selections.Branch("B_after", &b_value_after);
    t_selections.Branch("event_rms_before", &event_rms_before);
    t_selections.Branch("event_rms_after", &event_rms_after);
    for (i_channel_record = 0; i_channel_record < 8; ++i_channel_record) {
        for (i_category = 0; i_category < 5; ++i_category) {
            const auto& sum = scope_moments[i_channel_record][i_category];
            count = sum.count;
            double bias_square[2]{}, energy_values[2]{};
            for (int i_version = 0; i_version < 2; ++i_version) {
                for (int i_sample = 1; i_sample < 28 && count; ++i_sample) {
                    const double value = sum.sum[i_version][i_sample] / count;
                    bias_square[i_version] += value * value;
                    energy_values[i_version] += sum.square[i_version][i_sample];
                }
            }
            b_value_before = std::sqrt(bias_square[0] / 27.);
            b_value_after = std::sqrt(bias_square[1] / 27.);
            event_rms_before = count ? std::sqrt(energy_values[0] / (27. * count)) : 0.;
            event_rms_after = count ? std::sqrt(energy_values[1] / (27. * count)) : 0.;
            t_selections.Fill();
        }
    }

    // ===== 4. 总体与分电荷组前后曲线都画SEM和零线，不叠加置信带 =====
    TTree t_waveforms("mean_residual_waveforms", "group=-1 primary pooled mean,0..5 auxiliary ne groups; version0 before,1 after");
    t_waveforms.Branch("index", &i_channel_record);
    t_waveforms.Branch("group", &i_group);
    t_waveforms.Branch("version", &i_version);
    t_waveforms.Branch("count", &count);
    t_waveforms.Branch("mean_ne", &mean_ne);
    t_waveforms.Branch("mean", mean, "mean[28]/D");
    t_waveforms.Branch("sem", sem, "sem[28]/D");
    double time_values[28];
    for (int i_sample = 0; i_sample < 28; ++i_sample)
        time_values[i_sample] = 25. * i_sample;
    const int colors[]{kBlue, kCyan + 2, kGreen + 2, kOrange + 1, kRed, kMagenta};
    for (i_axis = 0; i_axis < 2; ++i_axis) {
        const int n_channels = i_axis == 0 ? 5 : 3;
        TCanvas c_pooled(Form("pooled_mean_residual_%c%s", 'X' + i_axis, is_all_positive ? "_all_positive" : ""),
                       "Ungrouped same-strip mean residual before and after", 1800, i_axis == 0 ? 1000 : 560);
        c_pooled.Divide(3, i_axis == 0 ? 2 : 1);
        for (i_channel = 0; i_channel < n_channels; ++i_channel) {
            i_channel_record = i_axis == 0 ? i_channel : i_channel + 5;
            const auto& sum = scope_moments[i_channel_record][primary_category];
            double value_low = 0., value_high = 0.;
            for (int i_version = 0; i_version < 2; ++i_version) {
                for (int i_sample = 0; i_sample < 28; ++i_sample) {
                    const double value = sum.sum[i_version][i_sample] / sum.count;
                    const double error = std::sqrt(std::max(0., (sum.square[i_version][i_sample] / sum.count - value * value) / (sum.count - 1)));
                    value_low = std::min(value_low, value - error);
                    value_high = std::max(value_high, value + error);
                }
            }
            c_pooled.cd(i_channel + 1);
            gPad->SetLeftMargin(.16);
            gPad->SetRightMargin(.04);
            auto* frame_axis = gPad->DrawFrame(0., value_low - .15 * (value_high - value_low), 675., value_high + .3 * (value_high - value_low));
            frame_axis->SetTitle(Form("%s | %s;Time [ns];Mean residual [signal units]", channel_titles[i_channel_record],
                                 is_all_positive ? "all retained positive ne" : "corrected range, all groups"));
            TLine g_zero(0., 0., 675., 0.);
            g_zero.SetLineStyle(2);
            g_zero.SetLineColor(kGray + 2);
            g_zero.DrawClone();
            TLegend legend_curves(.55, .72, .94, .89);
            legend_curves.SetFillStyle(0);
            legend_curves.SetBorderSize(0);
            legend_curves.SetTextSize(.028);
            i_group = -1;
            for (i_version = 0; i_version < 2; ++i_version) {
                count = sum.count;
                mean_ne = sum.charge / count;
                for (int i_sample = 0; i_sample < 28; ++i_sample) {
                    mean[i_sample] = sum.sum[i_version][i_sample] / count;
                    sem[i_sample] = std::sqrt(std::max(0., (sum.square[i_version][i_sample] / count - mean[i_sample] * mean[i_sample]) / (count - 1)));
                }
                t_waveforms.Fill();
                TGraphErrors g_curve(28, time_values, mean, nullptr, sem);
                g_curve.SetLineColor(i_version == 0 ? kBlue : kRed);
                g_curve.SetMarkerColor(i_version == 0 ? kBlue : kRed);
                g_curve.SetMarkerStyle(i_version == 0 ? 20 : 24);
                g_curve.SetMarkerSize(.4);
                legend_curves.AddEntry(g_curve.DrawClone("LP SAME"), i_version == 0 ? "Before + SEM" : "After + SEM", "lp");
            }
            legend_curves.DrawClone();
        }
        c_pooled.Write();
        for (i_channel = 0; i_channel < n_channels; ++i_channel) {
            i_channel_record = i_axis == 0 ? i_channel : i_channel + 5;
            TCanvas c_grouped(Form("%c_channel_%d_charge_groups%s", 'X' + i_axis, i_channel, is_all_positive ? "_all_positive" : ""),
                            channel_titles[i_channel_record], 1300, 560);
            c_grouped.Divide(2, 1);
            double value_low = 0., value_high = 0.;
            for (int i_version = 0; i_version < 2; ++i_version) {
                for (const auto& sum : group_moments[i_channel_record]) {
                    if (sum.count < 2)
                        continue;
                    for (int i_sample = 0; i_sample < 28; ++i_sample) {
                        const double value = sum.sum[i_version][i_sample] / sum.count;
                        const double error = std::sqrt(std::max(0., (sum.square[i_version][i_sample] / sum.count - value * value) / (sum.count - 1)));
                        value_low = std::min(value_low, value - error);
                        value_high = std::max(value_high, value + error);
                    }
                }
            }
            for (i_version = 0; i_version < 2; ++i_version) {
                c_grouped.cd(i_version + 1);
                gPad->SetLeftMargin(.15);
                gPad->SetRightMargin(.05);
                auto* frame_axis = gPad->DrawFrame(0., value_low - .1 * (value_high - value_low), 675., value_high + .2 * (value_high - value_low));
                frame_axis->SetTitle(Form("%s | %s;Time [ns];Mean residual [signal units]", channel_titles[i_channel_record], i_version == 0 ? "Before" : "After"));
                TLine g_zero(0., 0., 675., 0.);
                g_zero.SetLineStyle(2);
                g_zero.SetLineColor(kGray + 2);
                g_zero.DrawClone();
                TLegend legend_curves(.52, .58, .94, .89);
                legend_curves.SetFillStyle(0);
                legend_curves.SetBorderSize(0);
                legend_curves.SetTextSize(.025);
                for (i_group = 0; i_group < 6; ++i_group) {
                    const auto& sum = group_moments[i_channel_record][i_group];
                    count = sum.count;
                    if (count < 2)
                        continue;
                    mean_ne = sum.charge / count;
                    for (int i_sample = 0; i_sample < 28; ++i_sample) {
                        mean[i_sample] = sum.sum[i_version][i_sample] / count;
                        sem[i_sample] = std::sqrt(std::max(0., (sum.square[i_version][i_sample] / count - mean[i_sample] * mean[i_sample]) / (count - 1)));
                    }
                    t_waveforms.Fill();
                    TGraphErrors g_curve(28, time_values, mean, nullptr, sem);
                    g_curve.SetLineColor(colors[i_group]);
                    g_curve.SetMarkerColor(colors[i_group]);
                    g_curve.SetMarkerStyle(20);
                    g_curve.SetMarkerSize(.3);
                    legend_curves.AddEntry(g_curve.DrawClone("LP SAME"), Form("ne mean %.0f, N=%lld", mean_ne, count), "lp");
                }
                legend_curves.DrawClone();
            }
            c_grouped.Write();
        }
    }

    // ===== 5. 主指标汇总图：误差为配对bootstrap标准差，delta>0表示改善 =====
    TCanvas c_overview(is_all_positive ? "primary_metric_summary_all_positive" : "primary_metric_summary",
                     "Ungrouped mean residual scale and paired improvement", 1400, 900);
    c_overview.Divide(2, 2);
    const char* short_titles[]{"central", "left", "right", "between L", "between R"};
    for (int i_direction_index = 0; i_direction_index < 2; ++i_direction_index) {
        const int n_channels = i_direction_index == 0 ? 5 : 3;
        for (int i_plot = 0; i_plot < 2; ++i_plot) {
            c_overview.cd(i_direction_index * 2 + i_plot + 1);
            gPad->SetLeftMargin(.14);
            gPad->SetTopMargin(.14);
            TH1D h_frame(Form("metric_frame_d%d_p%d", i_direction_index, i_plot),
                       Form("%c | %s;Strip;[10^{-6} signal units]", 'X' + i_direction_index, i_plot == 0 ? "B before / after" : "Delta B = before - after"),
                       n_channels, -.5, n_channels - .5);
            h_frame.SetDirectory(nullptr);
            h_frame.SetStats(false);
            double value_low = 0., value_high = 0.;
            double x_values[5]{}, y_values[5]{}, error_values[5]{};
            for (int i_channel_combined = 0; i_channel_combined < n_channels; ++i_channel_combined) {
                const int i_channel_offset = i_direction_index == 0 ? i_channel_combined : i_channel_combined + 5;
                h_frame.GetXaxis()->SetBinLabel(i_channel_combined + 1, short_titles[i_channel_combined]);
                if (i_plot == 0) {
                    value_low = std::min({value_low, 1.e6 * (primary_before[i_channel_offset] - before_error[i_channel_offset]), 1.e6 * (primary_after[i_channel_offset] - after_error[i_channel_offset])});
                    value_high = std::max({value_high, 1.e6 * (primary_before[i_channel_offset] + before_error[i_channel_offset]), 1.e6 * (primary_after[i_channel_offset] + after_error[i_channel_offset])});
                } else {
                    value_low = std::min(value_low, 1.e6 * (primary_before[i_channel_offset] - primary_after[i_channel_offset] - delta_error[i_channel_offset]));
                    value_high = std::max(value_high, 1.e6 * (primary_before[i_channel_offset] - primary_after[i_channel_offset] + delta_error[i_channel_offset]));
                }
            }
            h_frame.SetMinimum(value_low - .15 * (value_high - value_low));
            h_frame.SetMaximum(value_high + .2 * (value_high - value_low));
            h_frame.DrawCopy("AXIS");
            TPaveText pave_heading(.12, .90, .95, .99, "NDC");
            pave_heading.SetFillStyle(0);
            pave_heading.SetBorderSize(0);
            pave_heading.SetTextSize(.04);
            pave_heading.AddText(Form("%c | %s", 'X' + i_direction_index, i_plot == 0 ? "B before / after" : "Delta B = before - after"));
            pave_heading.DrawClone();
            TLine g_zero(-.5, 0., n_channels - .5, 0.);
            g_zero.SetLineStyle(2);
            g_zero.DrawClone();
            TLegend legend_curves(.6, .77, .92, .89);
            legend_curves.SetFillStyle(0);
            legend_curves.SetBorderSize(0);
            for (int i_version = 0; i_version < (i_plot == 0 ? 2 : 1); ++i_version) {
                for (int i_channel_combined = 0; i_channel_combined < n_channels; ++i_channel_combined) {
                    const int i_channel_offset = i_direction_index == 0 ? i_channel_combined : i_channel_combined + 5;
                    x_values[i_channel_combined] = i_channel_combined + (i_plot == 0 ? (i_version == 0 ? -.1 : .1) : 0.);
                    y_values[i_channel_combined] = 1.e6 * (i_plot == 0 ? (i_version == 0 ? primary_before[i_channel_offset] : primary_after[i_channel_offset]) : primary_before[i_channel_offset] - primary_after[i_channel_offset]);
                    error_values[i_channel_combined] = 1.e6 * (i_plot == 0 ? (i_version == 0 ? before_error[i_channel_offset] : after_error[i_channel_offset]) : delta_error[i_channel_offset]);
                }
                TGraphErrors g_curve(n_channels, x_values, y_values, nullptr, error_values);
                g_curve.SetMarkerStyle(i_version == 0 ? 20 : 24);
                g_curve.SetMarkerColor(i_version == 0 ? kBlue : kRed);
                g_curve.SetLineColor(i_version == 0 ? kBlue : kRed);
                auto* graph_drawn = g_curve.DrawClone("P SAME");
                if (i_plot == 0)
                    legend_curves.AddEntry(graph_drawn, i_version == 0 ? "Before" : "After", "lp");
            }
            if (i_plot == 0)
                legend_curves.DrawClone();
        }
    }
    c_overview.Write();
    TTree t_frame_sources("bootstrap_sources", "Sampling frame: union of source IDs eligible for at least one primary channel");
    Long64_t source_entry_value = 0;
    int i_source_slot = 0;
    t_frame_sources.Branch("index", &i_source_slot);
    t_frame_sources.Branch("source_entry", &source_entry_value);
    for (i_source_slot = 0; i_source_slot < int(source_ids.size()); ++i_source_slot) {
        source_entry_value = source_ids[i_source_slot];
        t_frame_sources.Fill();
    }
    t_bootstrap.Write();
    t_metrics.Write();
    t_selections.Write();
    t_waveforms.Write();
    t_frame_sources.Write();
    mat_v_bootstrap_b.Write("Vbootstrap_B");
    TParameter<int>("bootstrap_replicates", n_bootstrap_replicates).Write();
    TParameter<Long64_t>("bootstrap_seed", seed).Write();
    TParameter<int>("bootstrap_source_count", source_ids.size()).Write();
    TParameter<int>("primary_category", primary_category).Write();
    TNamed("source_record_directories", "X/validation_corrections; Y/validation_corrections").Write();
    for (int i_direction_index = 0; i_direction_index < 2; ++i_direction_index)
        TNamed(Form("input_definition_%c", 'X' + i_direction_index), input_definitions[i_direction_index].Data()).Write();
    TNamed("selection_definition",
           Form("Inherited neighboring I_neighbor/I_center>0.01, no C cut; central and X between unchanged. Primary category%d (0 "
                "corrected range,4 all positive including unchanged tails). Per-method fit/selection rules recorded in "
                "input_definition_X/Y. Sample scope inherited from reference_file.",
                primary_category))
        .Write();
    TNamed(
        "definition",
        "Primary category recorded separately: category0 corrected range or category4 all retained positive-ne independent validation, "
        "fixed own-strip equal-integral reference; per-method procedure recorded in input_definition_X/Y. B=RMS over 27 nonzero-time "
        "samples of ungrouped same-strip event mean, not weighted group-mean RMS. Same source IDs resampled with replacement once per "
        "replicate across both directions/all channels; paired before/after and time vectors kept together, channel counts can fluctuate "
        "after selection. Error=sample SD of bootstrap estimates, not SD/sqrt(number of replicates). Delta B=Bbefore-Bafter, uncertainty "
        "includes before/after covariance. Templates not retrained by evaluator; errors conditional on fixed trained references and method "
        "settings. Evaluator does not fit events or select algorithms. Group curves auxiliary with analytic SEM; no confidence bands. "
        "Index0..4 X central,left,right,betweenL,betweenR,5..7 Y central,left,right. Vbootstrap_B columns2c/2c+1 before/after. "
        "Outside-range and ne0 counts/point metrics always separate; unchanged positive tails included only in category4 primary.")
        .Write();
}

} // namespace

// 【研究目标】训练MC-ne条件平均残差并扣除，再在独立奇数来源评估B、RMS与配对不确定度。
// 输入reference_residual.root的sampled_library和对应条参考；不再读原始库或中间文件。
// bootstrapReplicates>=2；训练模板固定，来源ID成组重抽样。MC-ne仍只是研究用选择变量。
void garfield_sample_library_correction_validation_AIinit(const char* reference_file = "result/sim/microtpc/charge/study/sample_library_residual/tau50ns/dt25ns/cut_1percent/"
                                                                                      "merged/reference_residual.root",
                                                          int n_bootstrap_replicates = 1000, UInt_t seed = 20261029, const char* output_file = "") {
    // ===== 1. 读取已整形的同批训练/验证观测，固定参考 =====
    TFile reference(reference_file, "READ");
    if (reference.IsZombie())
        return;
    auto* t_sampled = reference.Get<TTree>("sampled_library");
    if (!t_sampled)
        return;
    const TString destination_path = *output_file ? output_file
                                            : "result/sim/microtpc/charge/study/sample_library_residual/tau50ns/dt25ns/"
                                              "cut_1percent/merged/correction_validation.root";
    gSystem->mkdir(gSystem->DirName(destination_path.Data()), true);
    TFile file(destination_path.Data(), "RECREATE");
    if (file.IsZombie())
        return;
    // ===== 2. X/Y各自训练6组平均残差；验证仅在训练节点之间插值，尾部原值保留 =====
    for (int i_direction_index = 0; i_direction_index < 2; ++i_direction_index) {
        auto* dir_model = reference.GetDirectory(Form("%c/model", 'X' + i_direction_index));
        auto* dir_own = reference.GetDirectory(Form("%c/equal_integral", 'X' + i_direction_index));
        if (!dir_model || !dir_own)
            return;
        file.mkdir(Form("%c", 'X' + i_direction_index));
        auto* dir_output = file.GetDirectory(Form("%c", 'X' + i_direction_index));
        train_and_correct(*t_sampled, *dir_model, *dir_own, *dir_output, i_direction_index);
    }
    // ===== 3. 全保留正ne为主评价；范围内对照独立保存，不能替代主结论 =====
    file.mkdir("evaluation/all_positive", "", true);
    auto* dir_all = file.GetDirectory("evaluation/all_positive");
    evaluate_correction(file, *dir_all, n_bootstrap_replicates, seed, true);
    file.mkdir("evaluation/in_range");
    auto* dir_range = file.GetDirectory("evaluation/in_range");
    evaluate_correction(file, *dir_range, n_bootstrap_replicates, seed, false);
    file.cd();
    TNamed("reference_file", reference_file).Write();
    TNamed("definition",
           "Train and validation share one entry/output but stay statistically separate: even sources train six mean residual templates, "
           "odd sources validate. Same own-strip integral-matched initial residual and1%neighbor cut. No extrapolation; tails/ne0 "
           "unchanged. Pooled B primary, group plots auxiliary, paired source bootstrap with fixed templates. Input shaped observations "
           "from reference_residual, no raw-library reread or charge reconstruction changes.")
        .Write();
    std::cout << "Saved " << destination_path << '\n';
}
