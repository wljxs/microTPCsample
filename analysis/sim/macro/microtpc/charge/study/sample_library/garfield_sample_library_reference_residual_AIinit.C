#include "../../../../../pubilc/RootPlotUtils.h"
#include "../../../../../pubilc/WaveformProcessing.h"
#include <TDirectory.h>
#include <TFile.h>
#include <TTree.h>
#include <TMatrixD.h>
#include <TMatrixDUtils.h>
#include <TMatrixDSym.h>
#include <TVectorD.h>
#include <TCanvas.h>
#include <TH1D.h>
#include <TH1F.h>
#include <TH2D.h>
#include <TProfile2D.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPaveText.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <array>
#include <vector>
#include <algorithm>
#include <cmath>
#include <limits>
#include <iostream>

namespace {
struct ReferenceSample {
    Long64_t source = 0;
    int ne = 0;
    double x0 = 0., y0 = 0.;
    std::array<std::array<double, 28>, 8> vec_shaped{}; // 原始极性；参考/分配对照在对应阶段翻转Y。
};
struct ReferenceLibrary {
    TMatrixD mat_h{28, 140}; // 整形采样：28个采样点×140个原始点。
    TMatrixD raw_training_sum{8, 140}; // 原始训练和：8根条×140个原始点，无幅度标定。
    std::vector<ReferenceSample> vec_samples;
};

// 【观测构造】8路一次读库/整形；同时累积原始训练波形，保持H*(sum raw/ne)的原计算顺序。
bool read_reference_library(const char* input_file, int max_entries_per_region, ReferenceLibrary& data) {
    TFile file_input(input_file, "READ");
    if (file_input.IsZombie())
        return false;
    std::vector<double> kernel(140);
    for (int i_sample = 1; i_sample < 140; ++i_sample)
        kernel[i_sample] = std::exp(1.) * (i_sample * 5. / 50.) * std::exp(-i_sample * 5. / 50.);
    data.mat_h = SimAnalysis::BuildSamplingResponse(kernel, 5., 25.);
    const char* names[]{"sigzero", "sigxtestminus2", "sigxtest2", "sigxtestminus1", "sigxtest1", "sigy", "sigytestminus1", "sigytest1"};
    for (int i_region_x = 0; i_region_x < 10; ++i_region_x) {
        for (int i_region_y = 0; i_region_y < 10; ++i_region_y) {
            auto* tree = file_input.Get<TTree>(Form("region_%d_%d", i_region_x, i_region_y));
            if (!tree)
                return false;
            ReferenceSample row;
            std::vector<double>* waves[8]{};
            tree->SetBranchStatus("*", 0);
            for (const char* branch : {"source_entry", "ne", "x0", "y0"})
                tree->SetBranchStatus(branch, 1);
            tree->SetBranchAddress("source_entry", &row.source);
            tree->SetBranchAddress("ne", &row.ne);
            tree->SetBranchAddress("x0", &row.x0);
            tree->SetBranchAddress("y0", &row.y0);
            for (int i_channel = 0; i_channel < 8; ++i_channel) {
                tree->SetBranchStatus(names[i_channel], 1);
                tree->SetBranchAddress(names[i_channel], &waves[i_channel]);
            }
            const Long64_t entries =
                max_entries_per_region > 0 ? std::min<Long64_t>(max_entries_per_region, tree->GetEntries()) : tree->GetEntries();
            for (Long64_t i_entry = 0; i_entry < entries; ++i_entry) {
                if (tree->GetEntry(i_entry) <= 0)
                    return false;
                double vec_integral[8]{};
                for (int i_channel = 0; i_channel < 8; ++i_channel) {
                    // vector前140点复制为独立ROOT向量；H*raw保持库中的原始极性。
                    const TVectorD vec_raw(140, waves[i_channel]->data());
                    const TVectorD vec_shaped = data.mat_h * vec_raw;
                    // 复制28个整形观测用于后续阶段；积分仍逐点按25ns累积，保留原浮点顺序。
                    std::copy(vec_shaped.GetMatrixArray(), vec_shaped.GetMatrixArray() + 28, row.vec_shaped[i_channel].begin());
                    for (int i_sample = 0; i_sample < 28; ++i_sample)
                        vec_integral[i_channel] += 25. * vec_shaped(i_sample);
                }
                if (row.source % 2 == 0 && row.ne > 0) {
                    for (int i_channel = 0; i_channel < 8; ++i_channel) {
                        const int center = i_channel < 5 ? 0 : 5;
                        if ((i_channel == 1 || i_channel == 2 || i_channel == 6 || i_channel == 7) && !(vec_integral[center] != 0. && vec_integral[i_channel] / vec_integral[center] > .01))
                            continue;
                        for (int i_sample = 0; i_sample < 140; ++i_sample)
                            data.raw_training_sum(i_channel, i_sample) += waves[i_channel]->at(i_sample);
                    }
                }
                data.vec_samples.push_back(row);
            }
            tree->ResetBranchAddresses();
            for (auto* wave : waves)
                delete wave;
        }
    }
    return true;
}
struct LibraryResidualGroup {
    Long64_t count[5]{};
    double charge[5]{};
    double sum[5][28]{}, square[5][28]{}, projection[5]{}, projection_square[5]{};
};
// 【训练参考】同源缓存按奇偶拆分；a=H*(sum_train raw/sum_train ne)，生成6组ne基准残差及二次诊断。
// 各条独立cut；本基准保留原始Y极性，其后分配/等积分阶段统一翻正。
void build_ne_reference(const ReferenceLibrary& data, TDirectory& dir_output, int direction) {
    // ===== 1. 已知共用观测与H，建立本方向的6组统计和参考容器 =====
    constexpr int kGroups = 6, kSamples = 28;
    const int n_channels = direction == 0 ? 5 : 3;
    const char* x_branches[]{"sigzero", "sigxtestminus2", "sigxtest2", "sigxtestminus1", "sigxtest1"};
    const char* y_branches[]{"sigy", "sigytestminus1", "sigytest1"};
    const char* x_titles[]{"X center case: central", "X center case: left neighbor", "X center case: right neighbor", "X between case: left",
                          "X between case: right"};
    const char* y_titles[]{"Y central", "Y left neighbor", "Y right neighbor"};
    const auto* branch_names = direction == 0 ? x_branches : y_branches;
    const auto* observable_titles = direction == 0 ? x_titles : y_titles;
    using namespace SimAnalysis;
    const auto& mat_h = data.mat_h;
    const char* input_file = "sampled_library";
    // GetSub复制data.raw_training_sum(8×140)的本方向行及列0..139到raw_sum(n_channels×140)。
    // X取原行0..4，Y取5..7；目标行从0编号。raw_sum为独立副本，data保持原值。
    const int offset = direction == 0 ? 0 : 5;
    TMatrixD raw_sum = data.raw_training_sum.GetSub(offset, offset + n_channels - 1, 0, 139);
    TMatrixD mat_reference(n_channels, kSamples), mat_shape(n_channels, kSamples);
    double charge_sum[5]{};
    Long64_t accepted_training[5]{}, accepted_validation[5]{};
    int max_validation_charge = 0;
    Long64_t train_count = 0, validation_count = 0, zero_train = 0;
    std::vector<int> vec_training_charge;
    std::array<LibraryResidualGroup, kGroups + 1> groups;
    double vec_edges[kGroups + 1]{};
    double vec_times[kSamples];
    for (int i_sample = 0; i_sample < kSamples; ++i_sample)
        vec_times[i_sample] = i_sample * 25.;

    // ===== 2. 先训练单位ne响应，再用固定响应统计独立验证残差 =====
    // 同一条库记录的各路始终处于同一划分；只用ne>0训练，ne=0单独保留诊断。
    for (int i_pass = 0; i_pass < 2; ++i_pass) {
        for (const auto& sample_record : data.vec_samples) {
            const int ne = sample_record.ne;
            const Long64_t source_entry = sample_record.source;
            // 训练模板与验证均逐条执行相同积分比cut，不以一个邻条决定其他条是否保留。
            if ((i_pass == 0) != (source_entry % 2 == 0))
                continue;
            TMatrixD observed_waves(n_channels, kSamples);
            double vec_integrals[5]{};
            bool vec_accepted[5]{true, true, true, true, true};
            for (int i_channel = 0; i_channel < n_channels; ++i_channel) {
                // 独立复制本条28点观测，再通过可写行视图写入observed_waves；源缓存不变。
                const TVectorD vec_observed(kSamples, sample_record.vec_shaped[offset + i_channel].data());
                TMatrixDRow(observed_waves, i_channel) = vec_observed;
                for (int i_sample = 0; i_sample < kSamples; ++i_sample)
                    vec_integrals[i_channel] += 25. * vec_observed(i_sample);
            }
            for (int i_channel = 1; i_channel < 3; ++i_channel)
                vec_accepted[i_channel] = vec_integrals[0] != 0. && vec_integrals[i_channel] / vec_integrals[0] > .01;
            if (i_pass == 0) {
                // 训练分支：前面的奇偶筛选已固定为偶数，仅正ne参与响应归一化。
                ++train_count;
                if (ne == 0) {
                    ++zero_train;
                    continue;
                }
                vec_training_charge.push_back(ne);
                for (int i_channel = 0; i_channel < n_channels; ++i_channel) {
                    if (!vec_accepted[i_channel])
                        continue;
                    charge_sum[i_channel] += ne;
                    ++accepted_training[i_channel];
                }
            } else {
                // 验证分支：只累计奇数来源，ne0单列，既有参考不再更新。
                ++validation_count;
                max_validation_charge = std::max(max_validation_charge, ne);
                // 全部正Q均保留：训练五个内部分位边界决定六组，两端不截掉验证尾部。
                int i_position = 0;
                while (i_position < kGroups - 1 && !(ne < vec_edges[1 + i_position]))
                    ++i_position;
                const int group = ne == 0 ? 0 : 1 + i_position;
                auto& i_group = groups[group];
                for (int i_channel = 0; i_channel < n_channels; ++i_channel) {
                    if (!vec_accepted[i_channel])
                        continue;
                    ++i_group.count[i_channel];
                    i_group.charge[i_channel] += ne;
                    ++accepted_validation[i_channel];
                    double amplitude = 0.;
                    for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
                        const double res = observed_waves(i_channel, i_sample) - ne * mat_reference(i_channel, i_sample);
                        i_group.sum[i_channel][i_sample] += res;
                        i_group.square[i_channel][i_sample] += res * res;
                        amplitude += mat_shape(i_channel, i_sample) * res;
                    }
                    i_group.projection[i_channel] += amplitude;
                    i_group.projection_square[i_channel] += amplitude * amplitude;
                }
            }
        }
        if (i_pass == 0) {
            std::sort(vec_training_charge.begin(), vec_training_charge.end());
            for (int i_group = 0; i_group <= kGroups; ++i_group)
                vec_edges[i_group] = vec_training_charge[(vec_training_charge.size() - 1) * i_group / kGroups];
            for (int i_channel = 0; i_channel < n_channels; ++i_channel) {
                // 只读行视图引用rawSum；构造raw后得到独立副本，再保留逐点除法的计算顺序。
                TVectorD vec_raw(TMatrixDRow_const(raw_sum, i_channel));
                for (int i_sample = 0; i_sample < 140; ++i_sample)
                    vec_raw(i_sample) /= charge_sum[i_channel];
                const TVectorD vec_shaped = mat_h * vec_raw;
                // Norm2Sqr=sum_j shaped(j)^2，给出单位ne响应的L2范数。
                const double norm = std::sqrt(vec_shaped.Norm2Sqr());
                if (!(norm > 0.)) {
                    std::cerr << "Zero response reference\n";
                    return;
                }
                // 可写行视图分别写入单位ne响应和单位L2形状；归一化副本不修改shaped/reference。
                TMatrixDRow(mat_reference, i_channel) = vec_shaped;
                TVectorD normalized_shape(vec_shaped);
                normalized_shape *= 1. / norm;
                TMatrixDRow(mat_shape, i_channel) = normalized_shape;
            }
        }
    }

    // ===== 3. 检验答案：原始Y极性的分组残差、投影及逐时间二次描述性拟合 =====
    dir_output.cd();
    TCanvas c_wave("group_mean_residual", "Mean waveform residual by avalanche charge", 1800, direction == 0 ? 1000 : 500);
    c_wave.Divide(3, direction == 0 ? 2 : 1);
    TCanvas c_observed("mean_observed", "Mean signal waveform of all validation records", 1800, direction == 0 ? 1000 : 500);
    c_observed.Divide(3, direction == 0 ? 2 : 1);
    TCanvas c_map("residual_time_charge", "Time versus avalanche charge: mean residual", 1800, direction == 0 ? 1000 : 500);
    c_map.Divide(3, direction == 0 ? 2 : 1);
    TCanvas c_amplitude("amplitude_vs_charge", "Projection of mean residual versus avalanche charge", 1800,
                            direction == 0 ? 1000 : 500);
    c_amplitude.Divide(3, direction == 0 ? 2 : 1);
    TCanvas c_fit("time_quadratic_fit", "Pointwise quadratic fit quality", 1800, direction == 0 ? 1000 : 500);
    c_fit.Divide(3, direction == 0 ? 2 : 1);
    TTree t_summary("group_summary", "Validation residual groups; group0=ne0, groups1..6=train positive-ne quantiles, open tails");
    int channel = 0, group = 0;
    Long64_t count = 0;
    double mean_ne = 0., amplitude = 0., amplitude_error = 0.;
    std::vector<double> vec_mean(kSamples), vec_mean_error(kSamples);
    t_summary.Branch("channel", &channel);
    t_summary.Branch("group", &group);
    t_summary.Branch("count", &count);
    t_summary.Branch("charge_mean_ne", &mean_ne);
    t_summary.Branch("amplitude", &amplitude);
    t_summary.Branch("amplitude_error", &amplitude_error);
    t_summary.Branch("mean_residual", &vec_mean);
    t_summary.Branch("mean_error", &vec_mean_error);
    TTree t_fits("quadratic_fit", "Descriptive fit to validation group means; sample=-1 projection, otherwise time sample");
    int sample_index = -1, ndf = 0;
    double vec_coefficient[3]{}, vec_coefficient_error[3]{}, chi2 = 0.;
    t_fits.Branch("channel", &channel);
    t_fits.Branch("sample", &sample_index);
    t_fits.Branch("coefficient", vec_coefficient, "coefficient[3]/D");
    t_fits.Branch("coefficient_error", vec_coefficient_error, "coefficient_error[3]/D");
    t_fits.Branch("chi2", &chi2);
    t_fits.Branch("ndf", &ndf);
    const int colors[]{kBlue, kCyan + 2, kGreen + 2, kOrange + 1, kRed, kMagenta};
    double vec_map_edges[kGroups + 2];
    vec_map_edges[0] = -.5;
    vec_map_edges[1] = .5;
    for (int i_group = 1; i_group < kGroups; ++i_group)
        vec_map_edges[i_group + 1] = vec_edges[i_group] - .5;

    // 最后bin只用于显示，标明尾组是开放区间；组内统计始终包含所有验证尾部。
    vec_map_edges[kGroups + 1] = std::max(vec_edges[kGroups] + .5, double(max_validation_charge) + .5);
    for (channel = 0; channel < n_channels; ++channel) {
        for (auto* canvas : {&c_wave, &c_map, &c_amplitude, &c_fit}) {
            canvas->cd(channel + 1);
            gPad->SetLeftMargin(.15);
            gPad->SetRightMargin(.05);
        }
        c_wave.cd(channel + 1);
        double low = 0., high = 0.;
        for (int i_group = 0; i_group <= kGroups; ++i_group)
            for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
                const auto& row = groups[i_group];
                if (row.count[channel] < 2)
                    continue;
                const double mean_value = row.sum[channel][i_sample] / row.count[channel];
                const double se = std::sqrt(std::max(0., (row.square[channel][i_sample] / row.count[channel] - mean_value * mean_value) / (row.count[channel] - 1)));
                low = std::min(low, mean_value - se);
                high = std::max(high, mean_value + se);
            }
        auto* p_frame = gPad->DrawFrame(-12.5, low - .12 * (high - low), 687.5, high + .15 * (high - low));
        p_frame->SetTitle(Form("%s;Sample time [ns];Mean residual", observable_titles[channel]));
        TLegend legend_curves(.50, .59, .89, .88);
        legend_curves.SetTextSize(.025);
        TH2D h2_map(Form("map_c%d", channel), Form("%s;Sample time [ns];Avalanche charge Q=ne", observable_titles[channel]), kSamples, -12.5, 687.5,
                 kGroups + 1, vec_map_edges);
        h2_map.SetDirectory(nullptr);
        h2_map.SetStats(false);
        double q[kGroups], a[kGroups], se[kGroups], vec_zero[kGroups]{};
        for (group = 0; group <= kGroups; ++group) {
            const auto& row = groups[group];
            count = row.count[channel];
            if (!count)
                continue;
            mean_ne = row.charge[channel] / count;
            amplitude = row.projection[channel] / count;
            amplitude_error =
                count > 1 ? std::sqrt(std::max(0., (row.projection_square[channel] / count - amplitude * amplitude) / (count - 1))) : 0.;
            for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
                vec_mean[i_sample] = row.sum[channel][i_sample] / count;
                vec_mean_error[i_sample] = count > 1 ? std::sqrt(std::max(0., (row.square[channel][i_sample] / count - vec_mean[i_sample] * vec_mean[i_sample]) / (count - 1))) : 0.;
            }
            t_summary.Fill();
            for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
                h2_map.SetBinContent(i_sample + 1, group + 1, vec_mean[i_sample]);
                h2_map.SetBinError(i_sample + 1, group + 1, vec_mean_error[i_sample]);
            }
            if (group == 0) {
                c_wave.cd(channel + 1);
                TGraphErrors g_graph(kSamples, vec_times, vec_mean.data(), nullptr, vec_mean_error.data());
                g_graph.SetName(Form("zero_ne_c%d", channel));
                g_graph.SetLineStyle(2);
                g_graph.SetLineColor(kBlack);
                legend_curves.AddEntry(g_graph.DrawClone("L SAME"), Form("Q=0, N=%lld (not fitted)", count), "l");
                continue;
            }
            q[group - 1] = mean_ne;
            a[group - 1] = amplitude;
            se[group - 1] = amplitude_error;
            TGraphErrors g_graph(kSamples, vec_times, vec_mean.data(), nullptr, vec_mean_error.data());
            g_graph.SetName(Form("residual_c%d_g%d", channel, group));
            g_graph.SetLineColor(colors[group - 1]);
            g_graph.SetMarkerColor(colors[group - 1]);
            g_graph.SetMarkerStyle(20);
            g_graph.SetMarkerSize(.35);
            c_wave.cd(channel + 1);
            auto* g_drawn = g_graph.DrawClone("LP SAME");
            legend_curves.AddEntry(g_drawn, Form("Q mean %.0f, N=%lld", mean_ne, count), "lp");
        }
        c_wave.cd(channel + 1);
        legend_curves.DrawClone();
        c_map.cd(channel + 1);
        gPad->SetRightMargin(.16);
        const double range = std::max(std::abs(low), std::abs(high));
        h2_map.SetMinimum(-range);
        h2_map.SetMaximum(range);
        h2_map.DrawCopy("COLZ");

        // 全部验证记录只画一条平均信号，包含ne=0，按记录数加权。
        // sum(y)=sum(r)+sum(Q)*a；不将残差SEM直接作为信号SEM。
        c_observed.cd(channel + 1);
        gPad->SetLeftMargin(.15);
        gPad->SetRightMargin(.05);
        double vec_observed_mean[kSamples]{};
        for (const auto& row : groups)
            for (int i_sample = 0; i_sample < kSamples; ++i_sample)
                vec_observed_mean[i_sample] += (row.sum[channel][i_sample] + row.charge[channel] * mat_reference(channel, i_sample)) / accepted_validation[channel];
        TGraph g_observed_mean(kSamples, vec_times, vec_observed_mean);
        g_observed_mean.SetName(Form("observed_mean_c%d", channel));
        g_observed_mean.SetTitle(Form("%s;Sample time [ns];Mean signal", observable_titles[channel]));
        g_observed_mean.SetLineColor(kBlue);
        g_observed_mean.SetLineWidth(2);
        g_observed_mean.DrawClone("AL");
        TPaveText p_signal_label(.53, .77, .89, .88, "NDC");
        p_signal_label.SetFillStyle(0);
        p_signal_label.SetBorderSize(0);
        p_signal_label.SetTextSize(.028);
        p_signal_label.AddText(Form("After cut: N=%lld", accepted_validation[channel]));
        p_signal_label.DrawClone();

        // ===== 4. 幅度及各时间点分别作二次GLS拟合，Q缩放后求解再换回原单位 =====
        TMatrixD mat_design(kGroups, 3), mat_v(kGroups, kGroups);
        TVectorD vec_values(kGroups);
        for (int i_group = 0; i_group < kGroups; ++i_group) {
            mat_design(i_group, 0) = 1.;
            mat_design(i_group, 1) = q[i_group] / 1000.;
            mat_design(i_group, 2) = mat_design(i_group, 1) * mat_design(i_group, 1);
        }
        double time_chi2[kSamples]{};
        for (sample_index = -1; sample_index < kSamples; ++sample_index) {
            if (sample_index == 0)
                continue; // t=0所有波形为零，无拟合信息。
            mat_v.Zero();
            for (int i_group = 0; i_group < kGroups; ++i_group) {
                const auto& row = groups[i_group + 1];
                vec_values(i_group) = sample_index < 0 ? a[i_group] : row.sum[channel][sample_index] / row.count[channel];
                mat_v(i_group, i_group) = sample_index < 0 ? se[i_group] * se[i_group]
                                     : std::max(0., (row.square[channel][sample_index] / row.count[channel] - vec_values(i_group) * vec_values(i_group)) /
                                                        (row.count[channel] - 1));
            }
            // 这里拟合的是均值对ne的描述性参数；V来自组均值SEM，不是电荷真值残差协方差。
        // 通用接口fit.charge/fit.Vcharge分别返回系数与系数估计协方差，不执行电荷重建。
        const auto fit = FitGLS(mat_design, mat_v, vec_values);
            chi2 = fit.chi2;
            ndf = fit.degreesOfFreedom;
            for (int i_coefficient = 0; i_coefficient < 3; ++i_coefficient) {
                vec_coefficient[i_coefficient] = fit.charge(i_coefficient) / std::pow(1000., i_coefficient);
                vec_coefficient_error[i_coefficient] = std::sqrt(fit.Vcharge(i_coefficient, i_coefficient)) / std::pow(1000., i_coefficient);
            }
            t_fits.Fill();
            if (sample_index >= 0)
                time_chi2[sample_index] = chi2 / ndf;
            else {
                std::cout << branch_names[channel] << " projection chi2/ndf=" << chi2 << '/' << ndf << '\n';
                c_amplitude.cd(channel + 1);
                TGraphErrors g_graph(kGroups, q, a, vec_zero, se);
                g_graph.SetName(Form("amplitude_c%d", channel));
                g_graph.SetTitle(Form("%s;Avalanche charge Q=ne;Residual projection c", observable_titles[channel]));
                g_graph.SetMarkerStyle(20);
                g_graph.DrawClone("AP");
                TF1 f_curve(Form("quadratic_c%d", channel), "pol2", q[0], q[kGroups - 1]);
                f_curve.SetParameters(vec_coefficient);
                f_curve.SetLineColor(kRed);
                f_curve.DrawClone("SAME");
                TPaveText p_label(channel == 1 || channel == 2 ? .50 : .17, .65, channel == 1 || channel == 2 ? .94 : .65, .88, "NDC");
                p_label.SetFillStyle(0);
                p_label.SetBorderSize(0);
                p_label.SetTextAlign(12);
                p_label.SetTextSize(.026);
                p_label.AddText("c(Q) = a_{0} + a_{1}Q + a_{2}Q^{2}");
                for (int i_coefficient = 0; i_coefficient < 3; ++i_coefficient)
                    p_label.AddText(Form("a_{%d} = %.4g #pm %.2g", i_coefficient, vec_coefficient[i_coefficient], vec_coefficient_error[i_coefficient]));
                p_label.AddText(Form("#chi^{2}/ndf = %.2f/%d", chi2, ndf));
                p_label.DrawClone();
            }
        }
        c_fit.cd(channel + 1);
        TGraph g_graph(kSamples - 1, vec_times + 1, time_chi2 + 1);
        g_graph.SetName(Form("time_fit_c%d", channel));
        g_graph.SetTitle(Form("%s;Sample time [ns];Pointwise quadratic #chi^{2}/ndf", observable_titles[channel]));
        g_graph.SetMarkerStyle(20);
        g_graph.DrawClone("ALP");
    }
    TTree t_channel_counts("channel_counts", "Per-channel retained training positive-ne and validation including ne0");
    Long64_t train_accepted = 0, validation_accepted = 0;
    t_channel_counts.Branch("channel", &channel);
    t_channel_counts.Branch("training", &train_accepted);
    t_channel_counts.Branch("validation", &validation_accepted);
    for (channel = 0; channel < n_channels; ++channel) {
        train_accepted = accepted_training[channel];
        validation_accepted = accepted_validation[channel];
        t_channel_counts.Fill();
    }
    t_channel_counts.Write();
    TNamed("neighbor_integral_cut",
           "Channels1/2: signed I_neighbor/I_center > 0.01, no C cut; applied separately in training and validation; each channel "
           "reference=sum(accepted y)/sum(accepted ne), channel-specific group counts and mean ne; central and X between case unchanged")
        .Write();
    t_summary.Write();
    t_fits.Write();
    mat_h.Write("H");
    mat_reference.Write("unit_charge_reference");
    mat_shape.Write("projection_shape");
    TVectorD vec_boundaries(kGroups + 1, vec_edges);
    vec_boundaries.Write("training_charge_quantiles");
    c_wave.Write();
    c_observed.Write();
    c_map.Write();
    c_amplitude.Write();
    c_fit.Write();
    TParameter<Long64_t>("training_records", train_count).Write();
    TParameter<Long64_t>("validation_records", validation_count).Write();
    TParameter<Long64_t>("zero_ne_training", zero_train).Write();
    TNamed("input_file", input_file).Write();
    TNamed("readout_direction", direction == 0 ? "X" : "Y").Write();
    for (int i_channel = 0; i_channel < n_channels; ++i_channel)
        TNamed(Form("channel_%d_branch", i_channel), branch_names[i_channel]).Write();
    TNamed("definition",
           "Separate X or Y, no position binning. Train source_entry even; validation odd. Train Q>0 unit response a=sum(y)/sum(ne), "
           "residual=y-ne*a. n1 tau50ns dt25ns window700ns, no noise, no waveform scaling or polarity reversal. Positive train-ne quantile "
           "groups6 with open validation tails; ne0 separate in group_summary. Projection shape=train unit charge response / L2 norm, not "
           "mean residual (which is zero in training). Projection and per-time quadratic fits descriptive on validation groups; no "
           "correction; training reference uncertainty and group Q uncertainty excluded. Channels0central,1leftneighbor,2rightneighbor; X "
           "additionally3betweenleft,4betweenright; Y has no X two-strip channel combination.")
        .Write();
}
struct AllocationWaveform {
    Long64_t source = 0;
    int ne = 0, channel = 0, group = 0;
    double integral_fraction = 0., peak_fraction = 0.;
    std::array<double, 28> wave{};
};
struct AllocationMoments {
    Long64_t count = 0;
    double charge = 0.;
    std::array<double, 28> sum{}, square{};
};
// 【对照分支】三方法共用正ne、通过本条cut且两个组合分母有效的样本：own/ne、积分份额、峰值份额。
// 各方法分别累计训练/验证残差，份额乘ne只是信号等效量，不是逐条收集电子真值。
void analyze_signal_allocation(const ReferenceLibrary& data, TDirectory& dir_model, TDirectory& dir_output, int direction) {
    // 同一有效样本的三种对照；方法循环各自累计，不以份额作为逐条真值。
    enum AllocationMethod { OwnNeResponse = 0, IntegralShareResponse = 1, PeakShareResponse = 2 };

    const auto* mat_h = dir_model.Get<TMatrixD>("H");
    const auto* mat_own_reference = dir_model.Get<TMatrixD>("unit_charge_reference");
    const auto* vec_edges = dir_model.Get<TVectorD>("training_charge_quantiles");
    if (!mat_h || !mat_own_reference || !vec_edges)
        return;
    const int n_channels = direction == 0 ? 5 : 3;
    const int combinations = direction == 0 ? 2 : 1;
    const char* x_titles[]{"X central", "X left neighbor", "X right neighbor", "X between left", "X between right"};
    const char* y_titles[]{"Y central", "Y left neighbor", "Y right neighbor"};
    const auto* observable_titles = direction == 0 ? x_titles : y_titles;
    TMatrixD mat_total_reference(combinations, 28); // 各组合的训练总信号/总雪崩ne。
    double vec_training_charge[2]{};
    Long64_t positive_records[2]{};
    Long64_t vec_selected[5][2]{}, invalid_denominator[5][2]{};
    std::vector<AllocationWaveform> vec_records;
    for (const auto& sample_record : data.vec_samples) {
        const int ne = sample_record.ne;
        const Long64_t source = sample_record.source;
        if (ne <= 0)
            continue;
        const int i_split = source % 2;
        ++positive_records[i_split];
        std::array<std::array<double, 28>, 5> vec_observed{};
        double vec_integral[5]{}, vec_peak[5]{}, vec_total_integral[2]{}, vec_total_peak[2]{};
        for (int i_channel = 0; i_channel < n_channels; ++i_channel) {
            const int combination = i_channel < 3 ? 0 : 1;
            for (int i_sample = 0; i_sample < 28; ++i_sample) {
                vec_observed[i_channel][i_sample] = direction == 0 ? sample_record.vec_shaped[i_channel][i_sample] : -sample_record.vec_shaped[5 + i_channel][i_sample];
                vec_integral[i_channel] += 25. * vec_observed[i_channel][i_sample];
                vec_peak[i_channel] = std::max(vec_peak[i_channel], vec_observed[i_channel][i_sample]);
                if (i_split == 0)
                    mat_total_reference(combination, i_sample) += vec_observed[i_channel][i_sample];
            }
            vec_total_integral[combination] += vec_integral[i_channel];
            vec_total_peak[combination] += vec_peak[i_channel];
        }
        if (i_split == 0) {
            for (int i_combination = 0; i_combination < combinations; ++i_combination)
                vec_training_charge[i_combination] += ne;
        }
        int i_bin = 0;
        while (i_bin < 5 && !(ne < vec_edges->GetMatrixArray()[1 + i_bin]))
            ++i_bin;
        for (int i_channel = 0; i_channel < n_channels; ++i_channel) {
            if ((i_channel == 1 || i_channel == 2) && !(vec_integral[0] != 0. && vec_integral[i_channel] / vec_integral[0] > .01))
                continue;
            ++vec_selected[i_channel][i_split];
            const int combination = i_channel < 3 ? 0 : 1;
            if (vec_total_integral[combination] == 0. || vec_total_peak[combination] == 0.) {
                ++invalid_denominator[i_channel][i_split];
                continue;
            }
            AllocationWaveform row;
            row.source = source;
            row.ne = ne;
            row.channel = i_channel;
            row.group = i_bin;
            row.integral_fraction = vec_integral[i_channel] / vec_total_integral[combination];
            row.peak_fraction = vec_peak[i_channel] / vec_total_peak[combination];
            row.wave = vec_observed[i_channel];
            if (!std::isfinite(row.integral_fraction) || !std::isfinite(row.peak_fraction)) {
                ++invalid_denominator[i_channel][i_split];
                continue;
            }
            vec_records.push_back(row);
        }
    }
    for (int i_combination = 0; i_combination < combinations; ++i_combination) {
        if (!(vec_training_charge[i_combination] > 0.))
            return;
        for (int i_sample = 0; i_sample < 28; ++i_sample)
            mat_total_reference(i_combination, i_sample) /= vec_training_charge[i_combination];
    }

    // ===== 2. 固定总波形基准，用积分/幅值份额分别构造各条预期波形 =====
    dir_output.cd();
    int channel = 0, i_split = 0, method = 0, group = 0, ne = 0;
    Long64_t source = 0, count = 0;
    double integral_fraction = 0., peak_fraction = 0., allocated_integral = 0., allocated_peak = 0.;
    std::array<double, 28> vec_own_residual{}, vec_integral_residual{}, vec_peak_residual{};
    TTree t_events("validation_allocation", "Matched validation rows; signed integral fractions not clipped; qhat=ne*f");
    t_events.Branch("source_entry", &source);
    t_events.Branch("channel", &channel);
    t_events.Branch("group", &group);
    t_events.Branch("ne", &ne);
    t_events.Branch("integral_fraction", &integral_fraction);
    t_events.Branch("peak_fraction", &peak_fraction);
    t_events.Branch("allocated_integral_ne", &allocated_integral);
    t_events.Branch("allocated_peak_ne", &allocated_peak);
    t_events.Branch("own_residual", vec_own_residual.data(), "own_residual[28]/D");
    t_events.Branch("integral_residual", vec_integral_residual.data(), "integral_residual[28]/D");
    t_events.Branch("peak_residual", vec_peak_residual.data(), "peak_residual[28]/D");
    std::array<std::array<std::array<std::array<AllocationMoments, 6>, 3>, 2>, 5> mat_sums;
    Long64_t outside_fraction[5][2]{};
    for (const auto& row : vec_records) {
        source = row.source;
        channel = row.channel;
        ne = row.ne;
        group = row.group;
        i_split = source % 2;
        const int combination = channel < 3 ? 0 : 1;
        integral_fraction = row.integral_fraction;
        peak_fraction = row.peak_fraction;
        allocated_integral = ne * integral_fraction;
        allocated_peak = ne * peak_fraction;
        outside_fraction[channel][i_split] += integral_fraction < 0. || integral_fraction > 1.;
        for (int i_sample = 0; i_sample < 28; ++i_sample) {
            const double own = direction == 0 ? (*mat_own_reference)(channel, i_sample) : -(*mat_own_reference)(channel, i_sample);
            vec_own_residual[i_sample] = row.wave[i_sample] - ne * own;
            vec_integral_residual[i_sample] = row.wave[i_sample] - allocated_integral * mat_total_reference(combination, i_sample);
            vec_peak_residual[i_sample] = row.wave[i_sample] - allocated_peak * mat_total_reference(combination, i_sample);
        }
        for (method = 0; method < 3; ++method) {
            const auto& vec_residual = method == OwnNeResponse ? vec_own_residual : method == IntegralShareResponse ? vec_integral_residual : vec_peak_residual;
            auto& sum = mat_sums[channel][i_split][method][group];
            ++sum.count;
            sum.charge += ne;
            for (int i_sample = 0; i_sample < 28; ++i_sample) {
                sum.sum[i_sample] += vec_residual[i_sample];
                sum.square[i_sample] += vec_residual[i_sample] * vec_residual[i_sample];
            }
        }
        if (i_split == 1)
            t_events.Fill();
    }

    // ===== 3. 保存训练/验证分组平均残差和逐事件RMS，直接比较形状 =====
    double mean_ne = 0., rms = 0., group_mean_rms = 0.;
    std::array<double, 28> vec_mean{}, vec_sem{};
    TTree t_means("group_mean_residuals", "Train/validation six ne groups; method0 own baseline,1 integral allocation,2 peak allocation");
    t_means.Branch("channel", &channel);
    t_means.Branch("split", &i_split);
    t_means.Branch("method", &method);
    t_means.Branch("group", &group);
    t_means.Branch("count", &count);
    t_means.Branch("mean_ne", &mean_ne);
    t_means.Branch("mean", vec_mean.data(), "mean[28]/D");
    t_means.Branch("sem", vec_sem.data(), "sem[28]/D");
    TTree t_metrics("allocation_metrics", "Matched samples; 27 nonzero-time samples; no residual correction applied");
    t_metrics.Branch("channel", &channel);
    t_metrics.Branch("split", &i_split);
    t_metrics.Branch("method", &method);
    t_metrics.Branch("count", &count);
    t_metrics.Branch("rms", &rms);
    t_metrics.Branch("group_mean_rms", &group_mean_rms);
    const char* method_titles[]{"Own mean response", "Integral allocation", "Peak allocation"};
    double vec_times[28];
    for (int i_sample = 0; i_sample < 28; ++i_sample)
        vec_times[i_sample] = 25. * i_sample;
    const int colors[]{kBlue, kCyan + 2, kGreen + 2, kOrange + 1, kRed, kMagenta};
    for (channel = 0; channel < n_channels; ++channel) {
        TCanvas canvas(Form("channel_%d_allocation_residuals", channel), observable_titles[channel], 1800, 1000);
        canvas.Divide(3, 2);
        double low = 0., high = 0.;
        for (i_split = 0; i_split < 2; ++i_split) {
            for (method = 0; method < 3; ++method) {
                Long64_t total_count = 0;
                double square_sum = 0., mean_square_sum = 0.;
                for (group = 0; group < 6; ++group) {
                    const auto& sum = mat_sums[channel][i_split][method][group];
                    count = sum.count;
                    if (!count)
                        continue;
                    total_count += count;
                    mean_ne = sum.charge / count;
                    for (int i_sample = 0; i_sample < 28; ++i_sample) {
                        vec_mean[i_sample] = sum.sum[i_sample] / count;
                        vec_sem[i_sample] = count > 1 ? std::sqrt(std::max(0., (sum.square[i_sample] / count - vec_mean[i_sample] * vec_mean[i_sample]) / (count - 1))) : 0.;
                        low = std::min(low, vec_mean[i_sample] - vec_sem[i_sample]);
                        high = std::max(high, vec_mean[i_sample] + vec_sem[i_sample]);
                        square_sum += sum.square[i_sample];
                        mean_square_sum += count * vec_mean[i_sample] * vec_mean[i_sample];
                    }
                    t_means.Fill();
                }
                count = total_count;
                rms = count ? std::sqrt(square_sum / (27. * count)) : 0.;
                group_mean_rms = count ? std::sqrt(mean_square_sum / (27. * count)) : 0.;
                t_metrics.Fill();
                if (i_split == 1)
                    std::cout << observable_titles[channel] << " | " << method_titles[method] << " N=" << count << " RMS=" << rms
                              << " grouped mean RMS=" << group_mean_rms << '\n';
            }
        }
        for (i_split = 0; i_split < 2; ++i_split) {
            for (method = 0; method < 3; ++method) {
                canvas.cd(i_split * 3 + method + 1);
                gPad->SetLeftMargin(.15);
                gPad->SetRightMargin(.05);
                auto* p_frame = gPad->DrawFrame(0., low - .1 * (high - low), 675., high + .15 * (high - low));
                p_frame->SetTitle(Form("%s | %s | %s;Time [ns];Mean residual [signal units]", observable_titles[channel],
                                     i_split == 0 ? "Train" : "Validation", method_titles[method]));
                TLegend legend_curves(.53, .61, .94, .89);
                legend_curves.SetTextSize(.025);
                for (int i_group = 0; i_group < 6; ++i_group) {
                    const auto& sum = mat_sums[channel][i_split][method][i_group];
                    if (sum.count < 2)
                        continue;
                    for (int i_sample = 0; i_sample < 28; ++i_sample) {
                        vec_mean[i_sample] = sum.sum[i_sample] / sum.count;
                        vec_sem[i_sample] = std::sqrt(std::max(0., (sum.square[i_sample] / sum.count - vec_mean[i_sample] * vec_mean[i_sample]) / (sum.count - 1)));
                    }
                    TGraphErrors g_graph(28, vec_times, vec_mean.data(), nullptr, vec_sem.data());
                    g_graph.SetLineColor(colors[i_group]);
                    g_graph.SetMarkerColor(colors[i_group]);
                    g_graph.SetMarkerStyle(20);
                    g_graph.SetMarkerSize(.3);
                    legend_curves.AddEntry(g_graph.DrawClone("LP SAME"), Form("Q=%.0f, N=%lld", sum.charge / sum.count, sum.count), "lp");
                }
                legend_curves.DrawClone();
            }
        }
        canvas.Write();
        // 份额本身及残差随份额的关系；保留带符号积分，范围外记录仍在树和溢出中。
        TCanvas c_fractions(Form("channel_%d_fraction_diagnostics", channel), observable_titles[channel], 1300, 950);
        c_fractions.Divide(2, 2);
        TH1D h_integral_shares(Form("integral_shares_%d", channel),
                            Form("%s | validation;Equivalent signal fraction;Records", observable_titles[channel]), 220, -.05, 1.05);
        TH1D h_peak_shares(Form("peak_shares_%d", channel), "", 220, -.05, 1.05);
        TH2D h2_relation(Form("fraction_relation_%d", channel), Form("%s | validation;Integral fraction;Peak fraction", observable_titles[channel]), 110,
                      -.05, 1.05, 105, 0., 1.05);
        TProfile2D h2_integral_map(Form("integral_map_%d", channel),
                               Form("%s | integral allocation;Time [ns];Integral fraction;Mean residual", observable_titles[channel]), 28, -12.5,
                               687.5, 50, 0., 1.05);
        TProfile2D h2_peak_map(Form("peak_map_%d", channel),
                           Form("%s | peak allocation;Time [ns];Peak fraction;Mean residual", observable_titles[channel]), 28, -12.5, 687.5, 50, 0.,
                           1.05);
        h_integral_shares.SetDirectory(nullptr);
        h_peak_shares.SetDirectory(nullptr);
        h2_relation.SetDirectory(nullptr);
        h2_integral_map.SetDirectory(nullptr);
        h2_peak_map.SetDirectory(nullptr);
        Long64_t fraction_outside = 0;
        const int combination = channel < 3 ? 0 : 1;
        for (const auto& row : vec_records) {
            if (row.channel != channel || row.source % 2 == 0)
                continue;
            h_integral_shares.Fill(row.integral_fraction);
            h_peak_shares.Fill(row.peak_fraction);
            h2_relation.Fill(row.integral_fraction, row.peak_fraction);
            fraction_outside += row.integral_fraction < -.05 || row.integral_fraction >= 1.05;
            for (int i_sample = 0; i_sample < 28; ++i_sample) {
                h2_integral_map.Fill(vec_times[i_sample], row.integral_fraction,
                                 row.wave[i_sample] - row.ne * row.integral_fraction * mat_total_reference(combination, i_sample));
                h2_peak_map.Fill(vec_times[i_sample], row.peak_fraction, row.wave[i_sample] - row.ne * row.peak_fraction * mat_total_reference(combination, i_sample));
            }
        }
        c_fractions.cd(1);
        gPad->SetLogy();
        h_integral_shares.SetStats(false);
        h_peak_shares.SetStats(false);
        h_integral_shares.SetLineColor(kBlue);
        h_peak_shares.SetLineColor(kRed);
        h_integral_shares.SetMaximum(1.5 * std::max(h_integral_shares.GetMaximum(), h_peak_shares.GetMaximum()));
        h_integral_shares.Draw("HIST");
        h_peak_shares.Draw("HIST SAME");
        TLegend legend_shares(.55, .72, .9, .88);
        legend_shares.AddEntry(&h_integral_shares, "Integral fraction", "l");
        legend_shares.AddEntry(&h_peak_shares, "Peak fraction", "l");
        legend_shares.DrawClone();
        TPaveText p_label(.13, .82, .52, .89, "NDC");
        p_label.SetFillStyle(0);
        p_label.SetBorderSize(0);
        p_label.SetTextSize(.025);
        p_label.AddText(Form("Integral fraction outside view: %lld", fraction_outside));
        p_label.DrawClone();
        c_fractions.cd(2);
        gPad->SetLogz();
        h2_relation.SetStats(false);
        h2_relation.Draw("COLZ");
        const double limit = std::max({std::abs(h2_integral_map.GetMinimum()), std::abs(h2_integral_map.GetMaximum()),
                                       std::abs(h2_peak_map.GetMinimum()), std::abs(h2_peak_map.GetMaximum())});
        c_fractions.cd(3);
        gPad->SetRightMargin(.18);
        h2_integral_map.SetStats(false);
        h2_integral_map.SetMinimum(-limit);
        h2_integral_map.SetMaximum(limit);
        h2_integral_map.Draw("COLZ");
        c_fractions.cd(4);
        gPad->SetRightMargin(.18);
        h2_peak_map.SetStats(false);
        h2_peak_map.SetMinimum(-limit);
        h2_peak_map.SetMaximum(limit);
        h2_peak_map.Draw("COLZ");
        c_fractions.Write();
    }
    TTree t_counts("allocation_counts", "Per-channel accepted cut count, invalid denominator count, signed fraction outside [0,1]");
    Long64_t cut_count = 0, invalid_count = 0, outside_count = 0;
    t_counts.Branch("channel", &channel);
    t_counts.Branch("split", &i_split);
    t_counts.Branch("cut_count", &cut_count);
    t_counts.Branch("invalid_denominator", &invalid_count);
    t_counts.Branch("integral_fraction_outside_unit_interval", &outside_count);
    for (channel = 0; channel < n_channels; ++channel) {
        for (i_split = 0; i_split < 2; ++i_split) {
            cut_count = vec_selected[channel][i_split];
            invalid_count = invalid_denominator[channel][i_split];
            outside_count = outside_fraction[channel][i_split];
            t_counts.Fill();
        }
    }
    t_events.Write();
    t_means.Write();
    t_metrics.Write();
    t_counts.Write();
    mat_total_reference.Write("total_unit_ne_reference");
    mat_own_reference->Write("original_own_unit_ne_reference");
    mat_h->Write("H");
    vec_edges->Write("training_ne_quantiles");
    TNamed("definition",
           "Train even source positive-ne, validate odd positive-ne. tau50 dt25, no noise. X original polarity, Y flipped. Separate X "
           "center triplet, X between pair, Y triplet. Reference=sum_train(all corresponding channel waves)/sum_train(ne), before neighbor "
           "cut. qhat=ne*Istrip/Isum or ne*Astrip/sum_channel_peaks; signed I, fixed-main-polarity nonnegative peak. No clipping. Neighbor "
           "cut Istrip/Icenter>.01 independently, does not modify denominators or training total response. Three models use same "
           "finite-denominator samples. Common total shape per combination, own-response baseline retained. No residual-template "
           "subtraction, no extrapolation or fitted polynomial; group means are diagnostics. Allocated charges are signal-based "
           "equivalents, not collected-electron truth, and require MC ne.")
        .Write();
}
struct EqualIntegralMoments {
    Long64_t count = 0;
    double charge = 0.;
    std::array<double, 28> sum{}, square{};
};
// 【参考缩放】同一验证观测分别减去总形状/对应条形状，两种参考都约束为该条实际有符号积分。
// ne只用于恢复已配对的原观测和分组；这些中间观测供下一阶段使用后不重复保留。
void analyze_equal_integral(TDirectory& dir_input, TDirectory& dir_output, int direction) {
    // 两个参考都匹配相同的实际积分；只比较形状，不重新估计观测或收集电荷。
    enum IntegralReferenceMethod { TotalWaveformShape = 0, OwnStripShape = 1 };

    auto* t_source_tree = dir_input.Get<TTree>("validation_allocation");
    const auto* mat_total_reference = dir_input.Get<TMatrixD>("total_unit_ne_reference");
    const auto* mat_own_reference = dir_input.Get<TMatrixD>("original_own_unit_ne_reference");
    if (!t_source_tree || !mat_total_reference || !mat_own_reference)
        return;
    const int n_channels = direction == 0 ? 5 : 3;
    const char* x_titles[]{"X central", "X left neighbor", "X right neighbor", "X between left", "X between right"};
    const char* y_titles[]{"Y central", "Y left neighbor", "Y right neighbor"};
    const auto* observable_titles = direction == 0 ? x_titles : y_titles;
    double vec_reference_integral[2]{};
    for (int i_combination = 0; i_combination < mat_total_reference->GetNrows(); ++i_combination) {
        for (int i_sample = 0; i_sample < 28; ++i_sample)
            vec_reference_integral[i_combination] += 25. * (*mat_total_reference)(i_combination, i_sample);
        if (vec_reference_integral[i_combination] == 0. || !std::isfinite(vec_reference_integral[i_combination])) {
            std::cerr << "Zero or invalid reference integral\n";
            return;
        }
    }
    // a_k=sum(S_k)/sum(ne)，乘该条训练平均ne得到真正的平均波形sum(S_k)/N。
    // 后续积分匹配会消去整体常数，保存实际均值便于直接检查模板幅度。
    auto* t_training_groups = dir_input.Get<TTree>("group_mean_residuals");
    if (!t_training_groups)
        return;
    int train_channel = 0, train_split = 0, train_method = 0;
    Long64_t train_count = 0;
    double train_mean_ne = 0.;
    t_training_groups->SetBranchAddress("channel", &train_channel);
    t_training_groups->SetBranchAddress("split", &train_split);
    t_training_groups->SetBranchAddress("method", &train_method);
    t_training_groups->SetBranchAddress("count", &train_count);
    t_training_groups->SetBranchAddress("mean_ne", &train_mean_ne);
    double charge_sum[5]{};
    Long64_t vec_training_count[5]{};
    for (Long64_t i_entry = 0; i_entry < t_training_groups->GetEntries(); ++i_entry) {
        t_training_groups->GetEntry(i_entry);
        if (train_split != 0 || train_method != 0)
            continue;
        vec_training_count[train_channel] += train_count;
        charge_sum[train_channel] += train_count * train_mean_ne;
    }
    t_training_groups->ResetBranchAddresses();
    TMatrixD mat_channel_mean_reference(n_channels, 28); // 各条训练平均信号，原库信号幅度单位。
    double vec_own_integral[5]{};
    for (int i_channel = 0; i_channel < n_channels; ++i_channel) {
        if (!vec_training_count[i_channel])
            return;
        for (int i_sample = 0; i_sample < 28; ++i_sample) {
            const double own = direction == 0 ? (*mat_own_reference)(i_channel, i_sample) : -(*mat_own_reference)(i_channel, i_sample);
            mat_channel_mean_reference(i_channel, i_sample) = own * charge_sum[i_channel] / vec_training_count[i_channel];
            vec_own_integral[i_channel] += 25. * mat_channel_mean_reference(i_channel, i_sample);
        }
        if (vec_own_integral[i_channel] == 0. || !std::isfinite(vec_own_integral[i_channel])) {
            std::cerr << "Zero or invalid own-strip mean integral\n";
            return;
        }
    }
    Long64_t source = 0;
    int channel = 0, ne = 0, group = 0;
    std::array<double, 28> vec_own_residual{}, vec_old_residual{}, vec_observed{}, vec_matched_reference{}, vec_residual{};
    t_source_tree->SetBranchAddress("source_entry", &source);
    t_source_tree->SetBranchAddress("channel", &channel);
    t_source_tree->SetBranchAddress("ne", &ne);
    t_source_tree->SetBranchAddress("group", &group);
    t_source_tree->SetBranchAddress("own_residual", vec_own_residual.data());

    // ===== 2. 逐条将参考积分匹配到实际信号积分，再相减 =====
    dir_output.cd();
    double signal_integral = 0., scale = 0., residual_integral = 0., matched_integral = 0.;
    TTree t_events("equal_integral_residuals", "Same validation rows; reference scaled to signed same-strip integral");
    t_events.Branch("source_entry", &source);
    t_events.Branch("channel", &channel);
    t_events.Branch("ne", &ne);
    t_events.Branch("group", &group);
    t_events.Branch("signal_integral", &signal_integral);
    t_events.Branch("reference_scale", &scale);
    t_events.Branch("matched_integral", &matched_integral);
    t_events.Branch("residual_integral", &residual_integral);
    t_events.Branch("observed", vec_observed.data(), "observed[28]/D");
    t_events.Branch("old_residual", vec_old_residual.data(), "old_residual[28]/D");
    t_events.Branch("residual", vec_residual.data(), "residual[28]/D");
    std::array<std::array<std::array<EqualIntegralMoments, 6>, 2>, 5> mat_sums;
    std::array<std::array<double, 28>, 5> example_wave{}, example_reference{}, example_residual{};
    int example_ne[5]{};
    Long64_t example_source[5]{};
    double example_integral[5]{}, max_integral_mismatch[5]{}, max_old_integral_mismatch[5]{};
    int vec_closest[5]{1000000, 1000000, 1000000, 1000000, 1000000};
    Long64_t per_channel[5]{};
    for (Long64_t i_entry = 0; i_entry < t_source_tree->GetEntries(); ++i_entry) {
        if (t_source_tree->GetEntry(i_entry) <= 0)
            return;

        ++per_channel[channel];
        const int combination = channel < 3 ? 0 : 1;
        signal_integral = 0.;
        for (int i_sample = 0; i_sample < 28; ++i_sample) {
            const double own = direction == 0 ? (*mat_own_reference)(channel, i_sample) : -(*mat_own_reference)(channel, i_sample);
            vec_observed[i_sample] = vec_own_residual[i_sample] + ne * own;
            signal_integral += 25. * vec_observed[i_sample];
        }
        scale = signal_integral / vec_own_integral[channel];
        const double total_scale = signal_integral / vec_reference_integral[combination];
        residual_integral = 0.;
        matched_integral = 0.;
        double absolute_area = 0.;
        double old_integral = 0.;
        for (int i_sample = 0; i_sample < 28; ++i_sample) {
            vec_matched_reference[i_sample] = scale * mat_channel_mean_reference(channel, i_sample);
            vec_old_residual[i_sample] = vec_observed[i_sample] - total_scale * (*mat_total_reference)(combination, i_sample);
            vec_residual[i_sample] = vec_observed[i_sample] - vec_matched_reference[i_sample];
            residual_integral += 25. * vec_residual[i_sample];
            matched_integral += 25. * vec_matched_reference[i_sample];
            absolute_area += 25. * std::abs(vec_observed[i_sample]);
            old_integral += 25. * vec_old_residual[i_sample];
        }
        if (std::abs(residual_integral) > 1.e-12 * std::max(1., absolute_area)) {
            std::cerr << "Integral matching failed\n";
            return;
        }
        max_integral_mismatch[channel] = std::max(max_integral_mismatch[channel], std::abs(residual_integral));
        max_old_integral_mismatch[channel] = std::max(max_old_integral_mismatch[channel], std::abs(old_integral));
        for (int method = 0; method < 2; ++method) {
            auto& sum = mat_sums[channel][method][group];
            ++sum.count;
            sum.charge += ne;
            for (int i_sample = 0; i_sample < 28; ++i_sample) {
                const double value = method == TotalWaveformShape ? vec_old_residual[i_sample] : vec_residual[i_sample];
                sum.sum[i_sample] += value;
                sum.square[i_sample] += value * value;
            }
        }
        if (std::abs(ne - 100) < vec_closest[channel]) {
            vec_closest[channel] = std::abs(ne - 100);
            example_ne[channel] = ne;
            example_source[channel] = source;
            example_integral[channel] = signal_integral;
            example_wave[channel] = vec_observed;
            example_reference[channel] = vec_matched_reference;
            example_residual[channel] = vec_residual;
        }
        t_events.Fill();
    }
    t_source_tree->ResetBranchAddresses();

    // ===== 3. 相同事件、相同电荷组比较残差波形，积分约束不作为改善证据 =====
    Long64_t count = 0;
    int method = 0;
    double mean_ne = 0., rms = 0., group_mean_rms = 0., maximum_integral_mismatch = 0.;
    std::array<double, 28> vec_mean{}, vec_sem{};
    TTree t_means("group_mean_residuals", "Same six train-ne groups; method0 total-shape equal integral,1 own-strip mean equal integral");
    t_means.Branch("channel", &channel);
    t_means.Branch("method", &method);
    t_means.Branch("group", &group);
    t_means.Branch("count", &count);
    t_means.Branch("mean_ne", &mean_ne);
    t_means.Branch("mean", vec_mean.data(), "mean[28]/D");
    t_means.Branch("sem", vec_sem.data(), "sem[28]/D");
    TTree t_metrics("residual_metrics", "RMS over 27 nonzero-time samples, same positive-ne validation rows");
    t_metrics.Branch("channel", &channel);
    t_metrics.Branch("method", &method);
    t_metrics.Branch("count", &count);
    t_metrics.Branch("rms", &rms);
    t_metrics.Branch("group_mean_rms", &group_mean_rms);
    t_metrics.Branch("max_abs_residual_integral", &maximum_integral_mismatch);
    double vec_times[28];
    for (int i_sample = 0; i_sample < 28; ++i_sample)
        vec_times[i_sample] = 25. * i_sample;
    const int colors[]{kBlue, kCyan + 2, kGreen + 2, kOrange + 1, kRed, kMagenta};
    TCanvas c_examples("equal_integral_examples", "Observed, integral-matched reference, residual", 1800, n_channels > 3 ? 1000 : 500);
    c_examples.Divide(3, n_channels > 3 ? 2 : 1);
    for (channel = 0; channel < n_channels; ++channel) {
        TCanvas c_comparison(Form("channel_%d_equal_integral", channel), observable_titles[channel], 1300, 550);
        c_comparison.Divide(2, 1);
        double low = 0., high = 0.;
        for (method = 0; method < 2; ++method) {
            Long64_t total_count = 0;
            double energy = 0., mean_energy = 0.;
            for (group = 0; group < 6; ++group) {
                const auto& sum = mat_sums[channel][method][group];
                count = sum.count;
                if (!count)
                    continue;
                total_count += count;
                mean_ne = sum.charge / count;
                for (int i_sample = 0; i_sample < 28; ++i_sample) {
                    vec_mean[i_sample] = sum.sum[i_sample] / count;
                    vec_sem[i_sample] = count > 1 ? std::sqrt(std::max(0., (sum.square[i_sample] / count - vec_mean[i_sample] * vec_mean[i_sample]) / (count - 1))) : 0.;
                    low = std::min(low, vec_mean[i_sample] - vec_sem[i_sample]);
                    high = std::max(high, vec_mean[i_sample] + vec_sem[i_sample]);
                    energy += sum.square[i_sample];
                    mean_energy += count * vec_mean[i_sample] * vec_mean[i_sample];
                }
                t_means.Fill();
            }
            count = total_count;
            rms = count ? std::sqrt(energy / (27. * count)) : 0.;
            group_mean_rms = count ? std::sqrt(mean_energy / (27. * count)) : 0.;
            maximum_integral_mismatch = method == 1 ? max_integral_mismatch[channel] : max_old_integral_mismatch[channel];
            t_metrics.Fill();
            std::cout << observable_titles[channel] << " method=" << method << " N=" << count << " RMS=" << rms << " mean RMS=" << group_mean_rms
                      << '\n';
        }
        for (method = 0; method < 2; ++method) {
            c_comparison.cd(method + 1);
            gPad->SetLeftMargin(.15);
            gPad->SetRightMargin(.05);
            auto* p_frame = gPad->DrawFrame(0., low - .1 * (high - low), 675., high + .15 * (high - low));
            p_frame->SetTitle(Form("%s | %s;Time [ns];Mean residual [signal units]", observable_titles[channel],
                                 method == TotalWaveformShape ? "Total-shape equal integral" : "Own-strip mean equal integral"));
            TLegend legend_curves(.53, .6, .94, .89);
            legend_curves.SetTextSize(.025);
            for (int i_group = 0; i_group < 6; ++i_group) {
                const auto& sum = mat_sums[channel][method][i_group];
                if (sum.count < 2)
                    continue;
                for (int i_sample = 0; i_sample < 28; ++i_sample) {
                    vec_mean[i_sample] = sum.sum[i_sample] / sum.count;
                    vec_sem[i_sample] = std::sqrt(std::max(0., (sum.square[i_sample] / sum.count - vec_mean[i_sample] * vec_mean[i_sample]) / (sum.count - 1)));
                }
                TGraphErrors g_graph(28, vec_times, vec_mean.data(), nullptr, vec_sem.data());
                g_graph.SetLineColor(colors[i_group]);
                g_graph.SetMarkerColor(colors[i_group]);
                g_graph.SetMarkerStyle(20);
                g_graph.SetMarkerSize(.3);
                legend_curves.AddEntry(g_graph.DrawClone("LP SAME"), Form("ne=%.0f, N=%lld", sum.charge / sum.count, sum.count), "lp");
            }
            legend_curves.DrawClone();
        }
        c_comparison.Write();
        c_examples.cd(channel + 1);
        gPad->SetLeftMargin(.15);
        TGraph g_wave(28, vec_times, example_wave[channel].data());
        TGraph g_reference(28, vec_times, example_reference[channel].data());
        TGraph g_res(28, vec_times, example_residual[channel].data());
        const double ymin = std::min({*std::min_element(example_wave[channel].begin(), example_wave[channel].end()),
                                      *std::min_element(example_reference[channel].begin(), example_reference[channel].end()),
                                      *std::min_element(example_residual[channel].begin(), example_residual[channel].end())});
        const double ymax = std::max({*std::max_element(example_wave[channel].begin(), example_wave[channel].end()),
                                      *std::max_element(example_reference[channel].begin(), example_reference[channel].end()),
                                      *std::max_element(example_residual[channel].begin(), example_residual[channel].end())});
        auto* p_frame = gPad->DrawFrame(0., ymin - .1 * (ymax - ymin), 675., ymax + .3 * (ymax - ymin));
        p_frame->SetTitle(
            Form("%s | ne=%d, source=%lld;Time [ns];Signal [signal units]", observable_titles[channel], example_ne[channel], example_source[channel]));
        g_wave.SetLineColor(kBlue);
        g_reference.SetLineColor(kRed);
        g_res.SetLineColor(kGreen + 2);
        TLegend legend_curves(.49, .61, .94, .89);
        legend_curves.SetTextSize(.027);
        legend_curves.AddEntry(g_wave.DrawClone("L SAME"), "Observed", "l");
        legend_curves.AddEntry(g_reference.DrawClone("L SAME"), "Own-strip equal-integral mean", "l");
        legend_curves.AddEntry(g_res.DrawClone("L SAME"), "Residual", "l");
        legend_curves.DrawClone();
        TPaveText p_label(.17, .82, .49, .89, "NDC");
        p_label.SetFillStyle(0);
        p_label.SetBorderSize(0);
        p_label.SetTextSize(.025);
        p_label.AddText(Form("Both integrals = %.4g", example_integral[channel]));
        p_label.DrawClone();
    }
    c_examples.Write();
    t_events.Write();
    t_means.Write();
    t_metrics.Write();
    mat_channel_mean_reference.Write("training_channel_mean_reference");
    mat_total_reference->Write("training_total_reference");
    TTree t_template_counts("training_template_counts", "Positive-ne even-source selected per-strip average waveform");
    t_template_counts.Branch("channel", &channel);
    t_template_counts.Branch("count", &train_count);
    t_template_counts.Branch("mean_ne", &train_mean_ne);
    for (channel = 0; channel < n_channels; ++channel) {
        train_count = vec_training_count[channel];
        train_mean_ne = charge_sum[channel] / train_count;
        t_template_counts.Fill();
    }
    t_template_counts.Write();
    TNamed("definition",
           "Same positive-ne odd-source validation rows, neighbor integral ratio>.01 inherited. Candidate uses each strip's own "
           "positive-ne even-source post-cut mean waveform, recovered as own unit-ne response times training mean ne. Reference and "
           "candidate both scale to Iobserved using signed full-window 28-sample 25ns rectangular integrals. Comparison method0 "
           "total-shape equal integral, method1 own-strip mean equal integral. Y flipped. ne used only to restore saved "
           "observations/grouping, not candidate amplitude scale. Zero residual integral is a constraint, not shape-quality evidence. No "
           "additional mean-residual correction. RMS over 27 nonzero-time samples; group SEM excludes reference uncertainty.")
        .Write();
}
struct DirectMeanRecord {
    int i_index = 0, ne = 0, group = 0;
    std::array<double, 28> vec_observed{}, scaled_residual{};
};
struct DirectMeanMoments {
    Long64_t count = 0;
    double charge = 0.; // 本统计集合的sum(ne)，ne始终是整次雪崩量。
    double sum[3][28]{}, square[3][28]{}; // 三种参考各自的残差一阶/对角二阶矩。
};
// 【核心统计】同批均值、独立训练均值、等积分训练参考三种残差，逐方法统计而不混合。
// 主量B先对全样本求均值；棒为事件标准差，Vwave围绕相应总体/组内均值中心化。
void analyze_mean_and_covariance(TFile& file_output, TDirectory& dir_output) {
    // 三方法共享相同奇数验证记录；编号只用于ROOT导出，计算处按物理名称选择。
    enum MeanReferenceMethod { SameSampleMean = 0, FixedTrainingMean = 1, IntegralMatchedMean = 2 };

    const char* observable_titles[]{"X central",       "X left neighbor", "X right neighbor", "X between left",
                         "X between right", "Y central",       "Y left neighbor",  "Y right neighbor"};
    const int colors[]{kBlack, kBlue, kRed};
    const char* short_labels[]{"Same-batch mean", "Training mean", "Scaled training mean"};
    TMatrixD mat_train_reference(8, 28), mat_validation_reference(8, 28);
    Long64_t vec_counts[8]{};
    std::vector<DirectMeanRecord> vec_records;
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        TDirectory& dir_input = *file_output.GetDirectory(Form("%c/equal_integral", 'X' + i_axis));
        const auto* mat_reference = dir_input.Get<TMatrixD>("training_channel_mean_reference");
        auto* tree = dir_input.Get<TTree>("equal_integral_residuals");
        if (!mat_reference || !tree)
            return;
        // SetSub(d==0?0:5,0,source)：起始行X为0/Y为5，起始列0；源reference为5×28或3×28，目标为8×28。
        // 写入X行0..4或Y行5..7、列0..27(0..675ns)；其它方向行和source均保持原值。
        mat_train_reference.SetSub(i_axis == 0 ? 0 : 5, 0, *mat_reference);
        Long64_t source = 0;
        int channel = 0;
        DirectMeanRecord record;
        tree->SetBranchAddress("source_entry", &source);
        tree->SetBranchAddress("channel", &channel);
        tree->SetBranchAddress("ne", &record.ne);
        tree->SetBranchAddress("group", &record.group);
        tree->SetBranchAddress("observed", record.vec_observed.data());
        tree->SetBranchAddress("residual", record.scaled_residual.data());
        for (Long64_t i_entry = 0; i_entry < tree->GetEntries(); ++i_entry) {
            if (tree->GetEntry(i_entry) <= 0)
                return;

            record.i_index = channel + (i_axis == 0 ? 0 : 5);
            ++vec_counts[record.i_index];
            for (int i_sample = 0; i_sample < 28; ++i_sample)
                mat_validation_reference(record.i_index, i_sample) += record.vec_observed[i_sample];
            vec_records.push_back(record);
        }
        tree->ResetBranchAddresses();
    }
    for (int i_channel = 0; i_channel < 8; ++i_channel) {
        if (vec_counts[i_channel] < 2) {
            std::cerr << "Insufficient validation events\n";
            return;
        }
        for (int i_sample = 0; i_sample < 28; ++i_sample)
            mat_validation_reference(i_channel, i_sample) /= vec_counts[i_channel];
    }

    // ===== 2. 对照分支：同批均值、固定训练均值、等积分训练参考逐事件相减 =====
    // 方法0的均值恒等为零；其事件散布仍保留，不能把它当成独立验证的修正能力。
    TMatrixD mat_same_batch_scaled_mean(8, 28);
    DirectMeanMoments mat_moments[8][7]; // 0总体，1..6沿用ne分组，仅辅助展示。
    for (const auto& record : vec_records) {
        const int i_channel = record.i_index;
        double observed_area = 0., reference_area = 0.;
        for (int i_sample = 0; i_sample < 28; ++i_sample) {
            observed_area += 25. * record.vec_observed[i_sample];
            reference_area += 25. * mat_validation_reference(i_channel, i_sample);
        }
        for (int i_sample = 0; i_sample < 28; ++i_sample)
            mat_same_batch_scaled_mean(i_channel, i_sample) += (record.vec_observed[i_sample] - observed_area / reference_area * mat_validation_reference(i_channel, i_sample)) / vec_counts[i_channel];
        // selection=0统计总体，group+1统计所属电荷组；使用相同残差，不为组重定义参考。
        for (int i_selection : {0, record.group + 1}) {
            auto& sum = mat_moments[i_channel][i_selection];
            ++sum.count;
            sum.charge += record.ne;
            for (int i_sample = 0; i_sample < 28; ++i_sample) {
                const double vec_residual[]{record.vec_observed[i_sample] - mat_validation_reference(i_channel, i_sample), record.vec_observed[i_sample] - mat_train_reference(i_channel, i_sample),
                                        record.scaled_residual[i_sample]};
                for (int i_method = 0; i_method < 3; ++i_method) {
                    sum.sum[i_method][i_sample] += vec_residual[i_method];
                    sum.square[i_method][i_sample] += vec_residual[i_method] * vec_residual[i_method];
                }
            }
        }
    }

    // ===== 3. 逐事件中心化外积构造28x28时间协方差，保留t0的零行零列 =====
    TMatrixDSym mat_vwave[8][7][2]; // 最后维0直接扣参考，1等积分缩放；selection0总体，1..6电荷组。
    for (int i_channel = 0; i_channel < 8; ++i_channel) {
        for (int i_selection = 0; i_selection < 7; ++i_selection) {
            for (int kind = 0; kind < 2; ++kind)
                mat_vwave[i_channel][i_selection][kind].ResizeTo(28, 28);
        }
    }
    for (const auto& record : vec_records) {
        const int i_channel = record.i_index;
        for (int i_selection : {0, record.group + 1}) {
            const auto& sum = mat_moments[i_channel][i_selection];
            TVectorD direct_res(28), scaled_res(28);
            for (int i_sample = 0; i_sample < 28; ++i_sample) {
                direct_res(i_sample) = record.vec_observed[i_sample] - mat_validation_reference(i_channel, i_sample) - sum.sum[0][i_sample] / sum.count;
                scaled_res(i_sample) = record.scaled_residual[i_sample] - sum.sum[2][i_sample] / sum.count;
            }
            mat_vwave[i_channel][i_selection][0].Rank1Update(direct_res, 1.);
            mat_vwave[i_channel][i_selection][1].Rank1Update(scaled_res, 1.);
        }
    }
    for (int i_channel = 0; i_channel < 8; ++i_channel) {
        for (int i_selection = 0; i_selection < 7; ++i_selection) {
            if (mat_moments[i_channel][i_selection].count < 2)
                continue;
            for (int kind = 0; kind < 2; ++kind)
                mat_vwave[i_channel][i_selection][kind] *= 1. / (mat_moments[i_channel][i_selection].count - 1);
        }
    }

    // ===== 4. 保存均值、标准差和协方差；SEM另存但不作为图中的棒 =====
    dir_output.cd();
    int i_index = 0, group = -1, method = 0;
    Long64_t count = 0;
    double mean_ne = 0., vec_mean[28]{}, vec_sem[28]{}, vec_event_std[28]{}, b_value = 0., rms = 0., max_mean = 0.;
    bool is_sem_available = true;
    TTree t_waveforms("mean_residual_waveforms",
                    "Same-strip mean residual; method0 same-sample identity,1 independent fixed train mean,2 integral-matched train mean");
    t_waveforms.Branch("index", &i_index);
    t_waveforms.Branch("group", &group);
    t_waveforms.Branch("method", &method);
    t_waveforms.Branch("count", &count);
    t_waveforms.Branch("mean_ne", &mean_ne);
    t_waveforms.Branch("mean", vec_mean, "mean[28]/D");
    t_waveforms.Branch("sem", vec_sem, "sem[28]/D");
    t_waveforms.Branch("sem_available", &is_sem_available);
    t_waveforms.Branch("event_std", vec_event_std, "event_std[28]/D");
    TTree t_metrics("primary_metrics", "Pooled same-strip B, direct same-sample identity is not independent correction performance");
    t_metrics.Branch("index", &i_index);
    t_metrics.Branch("method", &method);
    t_metrics.Branch("count", &count);
    t_metrics.Branch("B", &b_value);
    t_metrics.Branch("event_rms", &rms);
    t_metrics.Branch("max_abs_mean", &max_mean);
    for (i_index = 0; i_index < 8; ++i_index) {
        for (int i_selection = 0; i_selection < 7; ++i_selection) {
            group = i_selection - 1;
            const auto& sum = mat_moments[i_index][i_selection];
            count = sum.count;
            if (!count)
                continue;
            mean_ne = sum.charge / count;
            for (method = 0; method < 3; ++method) {
                b_value = 0.;
                rms = 0.;
                max_mean = 0.;
                is_sem_available = method != SameSampleMean || i_selection == 0;
                // 只读对角视图引用已固定的28×28 Vwave，对角元为逐时刻事件方差。
                const TMatrixDDiag_const variance(mat_vwave[i_index][i_selection][method == IntegralMatchedMean ? 1 : 0]);
                for (int i_sample = 0; i_sample < 28; ++i_sample) {
                    vec_mean[i_sample] = sum.sum[method][i_sample] / count;
                    vec_event_std[i_sample] = std::sqrt(std::max(0., variance(i_sample)));
                    vec_sem[i_sample] = method == SameSampleMean ? (i_selection == 0 ? 0. : std::numeric_limits<double>::quiet_NaN())
                                                      : vec_event_std[i_sample] / std::sqrt(double(count));
                    max_mean = std::max(max_mean, std::abs(vec_mean[i_sample]));
                    if (i_sample == 0)
                        continue;
                    rms += sum.square[method][i_sample] / count / 27.;
                }
                // 独立复制25..675ns的27个均值点，Norm2Sqr对应主指标sum_j mean(j)^2。
                const TVectorD vec_mean_residual(27, vec_mean + 1);
                b_value = std::sqrt(vec_mean_residual.Norm2Sqr() / 27.);
                rms = std::sqrt(rms);
                t_waveforms.Fill();
                if (i_selection != 0)
                    continue;
                t_metrics.Fill();
                std::cout << observable_titles[i_index] << " method=" << method << " N=" << count << " B=" << b_value << " maxMean=" << max_mean << '\n';
            }
        }
    }
    double vec_times[28];
    for (int i_sample = 0; i_sample < 28; ++i_sample)
        vec_times[i_sample] = 25. * i_sample;
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        const int n_channels = i_axis == 0 ? 5 : 3;
        TCanvas c_pooled(Form("direct_mean_%c", 'X' + i_axis), "Same-strip pooled mean +/- event standard deviation", 1800, i_axis == 0 ? 1800 : 1100);
        c_pooled.Divide(3, n_channels);
        for (int i_channel = 0; i_channel < n_channels; ++i_channel) {
            i_index = i_channel + (i_axis == 0 ? 0 : 5);
            const auto& sum = mat_moments[i_index][0];
            double low = 0., high = 0.;
            for (int i_method = 0; i_method < 3; ++i_method) {
                for (int i_sample = 0; i_sample < 28; ++i_sample) {
                    const double value = sum.sum[i_method][i_sample] / sum.count;
                    const double error = std::sqrt(std::max(0., mat_vwave[i_index][0][i_method == IntegralMatchedMean ? 1 : 0](i_sample, i_sample)));
                    low = std::min(low, value - error);
                    high = std::max(high, value + error);
                }
            }
            for (int i_method = 0; i_method < 3; ++i_method) {
                c_pooled.cd(3 * i_channel + i_method + 1);
                gPad->SetLeftMargin(.15);
                auto* p_frame = gPad->DrawFrame(0., low - .1 * (high - low), 675., high + .2 * (high - low));
                p_frame->SetTitle(Form("%s | %s;Time [ns];Mean residual +/- event SD [signal units]", observable_titles[i_index], short_labels[i_method]));
                TLine l_zero(0., 0., 675., 0.);
                l_zero.SetLineStyle(2);
                l_zero.SetLineColor(kGray + 2);
                l_zero.DrawClone();
                for (int i_sample = 0; i_sample < 28; ++i_sample) {
                    vec_mean[i_sample] = sum.sum[i_method][i_sample] / sum.count;
                    vec_event_std[i_sample] = std::sqrt(std::max(0., mat_vwave[i_index][0][i_method == IntegralMatchedMean ? 1 : 0](i_sample, i_sample)));
                }
                TGraphErrors g_graph(28, vec_times, vec_mean, nullptr, vec_event_std);
                g_graph.SetLineColor(colors[i_method]);
                g_graph.SetMarkerColor(colors[i_method]);
                g_graph.SetMarkerStyle(20);
                g_graph.SetMarkerSize(.3);
                g_graph.DrawClone("LP SAME");
            }
        }
        c_pooled.Write();
        for (int i_channel = 0; i_channel < n_channels; ++i_channel) {
            i_index = i_channel + (i_axis == 0 ? 0 : 5);
            TCanvas c_grouped(Form("direct_mean_channel_%d_groups", i_index), observable_titles[i_index], 1800, 560);
            c_grouped.Divide(3, 1);
            double low = 0., high = 0.;
            for (int i_group = 1; i_group < 7; ++i_group) {
                const auto& sum = mat_moments[i_index][i_group];
                if (sum.count < 2)
                    continue;
                for (int i_method = 0; i_method < 3; ++i_method) {
                    for (int i_sample = 0; i_sample < 28; ++i_sample) {
                        const double value = sum.sum[i_method][i_sample] / sum.count;
                        const double dir_spread = std::sqrt(std::max(0., mat_vwave[i_index][i_group][i_method == IntegralMatchedMean ? 1 : 0](i_sample, i_sample)));
                        low = std::min(low, value - dir_spread);
                        high = std::max(high, value + dir_spread);
                    }
                }
            }
            const int group_colors[]{kBlue, kCyan + 2, kGreen + 2, kOrange + 1, kRed, kMagenta};
            for (int i_method = 0; i_method < 3; ++i_method) {
                c_grouped.cd(i_method + 1);
                gPad->SetLeftMargin(.15);
                auto* p_frame = gPad->DrawFrame(0., low - .1 * (high - low), 675., high + .3 * (high - low));
                p_frame->SetTitle(Form("%s | %s;Time [ns];Group mean +/- event SD [signal units]", observable_titles[i_index], short_labels[i_method]));
                TLine l_zero(0., 0., 675., 0.);
                l_zero.SetLineStyle(2);
                l_zero.DrawClone();
                TLegend legend_curves(.54, .62, .92, .89);
                legend_curves.SetTextSize(.025);
                legend_curves.SetBorderSize(0);
                for (int i_group = 1; i_group < 7; ++i_group) {
                    const auto& sum = mat_moments[i_index][i_group];
                    if (sum.count < 2)
                        continue;
                    for (int i_sample = 0; i_sample < 28; ++i_sample) {
                        vec_mean[i_sample] = sum.sum[i_method][i_sample] / sum.count;
                        vec_event_std[i_sample] = std::sqrt(std::max(0., mat_vwave[i_index][i_group][i_method == IntegralMatchedMean ? 1 : 0](i_sample, i_sample)));
                    }
                    TGraphErrors g_graph(28, vec_times, vec_mean, nullptr, vec_event_std);
                    g_graph.SetLineColor(group_colors[i_group - 1]);
                    legend_curves.AddEntry(g_graph.DrawClone("LP SAME"), Form("ne mean %.0f, N=%lld", sum.charge / sum.count, sum.count), "l");
                }
                legend_curves.DrawClone();
            }
            c_grouped.Write();
        }
    }
    // ===== 5. 每条一张协方差总画布；直接减两个固定参考的协方差严格相同 =====
    gStyle->SetOptStat(0);
    const char* kinds[]{"direct", "scaled"};
    for (int i_channel = 0; i_channel < 8; ++i_channel) {
        TCanvas c_covariance(Form("residual_covariance_channel_%d", i_channel), observable_titles[i_channel], 1400, 600);
        c_covariance.Divide(2, 1);
        for (int i_selection = 0; i_selection < 7; ++i_selection) {
            if (mat_moments[i_channel][i_selection].count < 2)
                continue;
            for (int kind = 0; kind < 2; ++kind) {
                mat_vwave[i_channel][i_selection][kind].Write(Form("Vwave_%s_channel_%d_selection_%d", kinds[kind], i_channel, i_selection));
                if (i_selection != 0)
                    continue;
                c_covariance.cd(kind + 1);
                gPad->SetLeftMargin(.13);
                gPad->SetRightMargin(.19);
                TH2D h2_histogram(Form("covariance_c%d_k%d", i_channel, kind),
                               Form("%s | %s;Sample time t_{j} [ns];Sample time t_{k} [ns];Covariance [signal units^{2}]", observable_titles[i_channel],
                                    kind == 0 ? "direct reference subtraction" : "integral-matched reference"),
                               28, -12.5, 687.5, 28, -12.5, 687.5);
                h2_histogram.SetDirectory(nullptr);
                double extent = 0.;
                for (int i_sample = 0; i_sample < 28; ++i_sample) {
                    for (int i_sample_col = 0; i_sample_col < 28; ++i_sample_col) {
                        h2_histogram.SetBinContent(i_sample + 1, i_sample_col + 1, mat_vwave[i_channel][0][kind](i_sample, i_sample_col));
                        extent = std::max(extent, std::abs(mat_vwave[i_channel][0][kind](i_sample, i_sample_col)));
                    }
                }
                h2_histogram.SetMinimum(-extent);
                h2_histogram.SetMaximum(extent);
                h2_histogram.DrawCopy("COLZ");
            }
        }
        c_covariance.Write();
    }
    mat_same_batch_scaled_mean.Write("same_batch_integral_scaled_mean_check");
    mat_train_reference.Write("training_mean_reference");
    mat_validation_reference.Write("validation_mean_reference");
    t_waveforms.Write();
    t_metrics.Write();

    TNamed("definition",
           "tau50ns dt25ns window700ns; same retained positive-ne odd validation sources as own-strip equal-integral analysis; signed "
           "neighbor/center integral>0.01 inherited; even-source fixed training reference. Each channel independently, all charge groups "
           "pooled for primary B over25..675ns. method0 y-validation_mean, identity check using same data; method1 y-training_mean, no "
           "scale or shift; method2 existing y-(I_y/I_train)*training_mean. Both direct and integral-scaled subtraction have exactly zero "
           "pooled residual when the reference is the arithmetic mean of that SAME batch (linear signed full-window integral). Independent "
           "validation need not give exactly zero. Method0 pooled mean uncertainty is identically0 when reestimating its mean on each "
           "resample, despite nonzero event_std; method0 group SEM is not estimated (sem_available=false, sem=NaN). Methods1/2 SEM "
           "conditional on fixed training reference, no training-reference uncertainty. Pooled canvases have channel rows and method "
           "columns with common y limits per channel, preventing identical direct-method bars from hiding each other. All plotted bars are "
           "event SD=sqrt(diag(Vwave)), not SEM or confidence intervals, for pooled and charge-group curves including method0. Covariance "
           "Vwave=sum_i[(r_i-mean_r)(r_i-mean_r)^T]/(N-1), 28x28 including zero t0; selection0 pooled,1..6 charge groups. Direct "
           "methods0/1 have identical covariance under fixed additive reference shifts and share Vwave_direct; method2 uses Vwave_scaled. "
           "Each group is centered on its own residual mean for covariance, but still subtracts the same global reference for its "
           "residual. Covariance maps display independent symmetric color limits in signal units squared. SEM retained as separate "
           "metadata only; it is never drawn as a bar here. ne used only for inherited selection/grouping, no fit, PCA, time alignment or "
           "MC-ne correction. Training/validation scope follows max_entries_per_region of this reference input.")
        .Write();
}

} // namespace

// 【已知条件】140点/5ns原库，tau50ns、dt25ns、28点窗口；X/Y与各条分别建参考。
// 【求解目标】统一ne模型、信号份额、等积分参考及直接均值的平均残差/SD/协方差对照。
// max_entries_per_region=0全量；偶数训练、奇数验证，邻条有符号积分比>1%。
// 不加噪声，不做MC-ne残差模板修正；原始Y极性仅用于ne基准，后续统一翻正。
void garfield_sample_library_reference_residual_AIinit(int max_entries_per_region = 0, const char* output_file = "",
                                                       const char* input_file = "data/sim/samplelibrary_avalanche.root") {
    // ===== 1. 一次读库与整形，保留后续训练/验证共用观测 =====
    ReferenceLibrary data;
    if (!read_reference_library(input_file, max_entries_per_region, data)) {
        std::cerr << "Cannot prepare reference observations\n";
        return;
    }
    const TString output_path = *output_file ? output_file
                                            : "result/sim/microtpc/charge/study/sample_library_residual/tau50ns/dt25ns/"
                                              "cut_1percent/merged/reference_residual.root";
    gSystem->mkdir(gSystem->DirName(output_path.Data()), true);
    TFile file_output(output_path.Data(), "RECREATE");
    if (file_output.IsZombie())
        return;
    ReferenceSample row;
    TTree t_sampled("sampled_library", "Same source sampled raw-polarity waves; common input for correction and PCA");
    t_sampled.SetAutoSave(0);
    t_sampled.Branch("source_entry", &row.source);
    t_sampled.Branch("ne", &row.ne);
    t_sampled.Branch("x0_cm", &row.x0);
    t_sampled.Branch("y0_cm", &row.y0);
    t_sampled.Branch("shaped", row.vec_shaped.data(), "shaped[8][28]/D");
    for (const auto& sample_record : data.vec_samples) {
        row = sample_record;
        t_sampled.Fill();
    }
    t_sampled.Write("", TObject::kOverwrite);
    data.mat_h.Write("H");
    // ===== 2. 每方向独立建立ne模型，然后汇合到信号份额/等积分参考对照 =====
    for (int direction = 0; direction < 2; ++direction) {
        file_output.mkdir(Form("%c/model", 'X' + direction), "", true);
        auto* dir_model = file_output.GetDirectory(Form("%c/model", 'X' + direction));
        build_ne_reference(data, *dir_model, direction);
        file_output.mkdir(Form("%c/allocation", 'X' + direction));
        auto* dir_allocation = file_output.GetDirectory(Form("%c/allocation", 'X' + direction));
        analyze_signal_allocation(data, *dir_model, *dir_allocation, direction);
        file_output.mkdir(Form("%c/equal_integral", 'X' + direction));
        auto* dir_equal = file_output.GetDirectory(Form("%c/equal_integral", 'X' + direction));
        analyze_equal_integral(*dir_allocation, *dir_equal, direction);
    }
    // ===== 3. 同批均值/独立训练均值/等积分训练参考：逐条SD和时间协方差 =====
    file_output.mkdir("direct_mean");
    auto* dir_spread = file_output.GetDirectory("direct_mean");
    analyze_mean_and_covariance(file_output, *dir_spread);
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        file_output.GetDirectory(Form("%c/allocation", 'X' + i_axis))->Delete("validation_allocation;*");
        file_output.GetDirectory(Form("%c/equal_integral", 'X' + i_axis))->Delete("equal_integral_residuals;*");
    }
    file_output.cd();
    TParameter<int>("max_entries_per_region", max_entries_per_region).Write();
    TNamed("input_file", input_file).Write();
    TNamed("definition",
           "Single-pass raw read and shaping for all reference models; odd/even split and1%cut unchanged. X/Y independent. Internal "
           "model/allocation/equal_integral directories replace intermediate ROOT files. Direct_mean plots use event SD, covariance "
           "centered on residual mean; B pooled over27 nonzero-time points. sampled_library preserves all source events, including ne0, "
           "with original Y polarity for independent correction/PCA. No MC-ne correction applied here.")
        .Write();
    std::cout << "Saved " << output_path << '\n';
}
