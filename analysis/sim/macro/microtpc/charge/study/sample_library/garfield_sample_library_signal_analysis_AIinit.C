#include "../../../../../pubilc/RootPlotUtils.h"
#include "../../../../../pubilc/WaveformProcessing.h"
#include <TDirectory.h>
#include <TFile.h>
#include <TTree.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TPaveText.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TList.h>
#include <TSystem.h>
#include <array>
#include <map>
#include <vector>
#include <algorithm>
#include <cmath>
#include <limits>
#include <iostream>

namespace {
struct SignalFeatures {
    Long64_t source = 0;
    int ne = 0, region = 0;
    double x0 = 0., y0 = 0.;
    std::array<double, 8> strip_peak{}, strip_integral{}; // X五条、Y三条，逐条观测。
    std::array<double, 3> total_peak{}, total_integral{}; // X中心三条、X跨条两条、Y三条的波形和。
    std::array<bool, 8> strip_accepted{};
};
struct SignalLibrary {
    TMatrixD mat_h{28, 140}; // 整形采样矩阵：28个采样点×140个原始时间点。
    double x_mid = 0., y_mid = 0.;
    std::vector<SignalFeatures> vec_records;
};
struct SignalObservable {
    Long64_t source_entry = 0;
    int ne = 0;
    double x0 = 0., y0 = 0.;
    std::array<double, 5> value{};
    std::array<bool, 5> accepted{};
};

// 【观测构造】整库只读一次；8路分别H*raw，Y翻正；总峰值先加波形后取峰。
bool read_signal_library(const char* input_file, int max_entries_per_region, SignalLibrary& data) {
    TFile file_input(input_file, "READ");
    if (file_input.IsZombie())
        return false;
    auto* t_meta = file_input.Get<TTree>("meta");
    if (!t_meta)
        return false;
    double x_min = 0., x_max = 0., ymin = 0., ymax = 0.;
    t_meta->SetBranchAddress("xmin", &x_min);
    t_meta->SetBranchAddress("xmax", &x_max);
    t_meta->SetBranchAddress("ymin", &ymin);
    t_meta->SetBranchAddress("ymax", &ymax);
    if (t_meta->GetEntry(0) <= 0)
        return false;
    data.x_mid = .5 * (x_min + x_max);
    data.y_mid = .5 * (ymin + ymax);
    std::vector<double> vec_kernel(140);
    for (int i_sample = 1; i_sample < 140; ++i_sample)
        vec_kernel[i_sample] = std::exp(1.) * (i_sample * 5. / 50.) * std::exp(-i_sample * 5. / 50.);
    data.mat_h = SimAnalysis::BuildSamplingResponse(vec_kernel, 5., 25.);
    const char* branch_names[]{"sigzero", "sigxtestminus2", "sigxtest2", "sigxtestminus1", "sigxtest1", "sigy", "sigytestminus1", "sigytest1"};
    for (int i_region_x = 0; i_region_x < 10; ++i_region_x) {
        for (int i_region_y = 0; i_region_y < 10; ++i_region_y) {
            auto* t_region = file_input.Get<TTree>(Form("region_%d_%d", i_region_x, i_region_y));
            if (!t_region)
                return false;
            SignalFeatures row;
            std::vector<double>* vec_waves[8]{};
            t_region->SetBranchStatus("*", 0);
            for (const char* branch : {"source_entry", "ne", "x0", "y0"})
                t_region->SetBranchStatus(branch, 1);
            t_region->SetBranchAddress("source_entry", &row.source);
            t_region->SetBranchAddress("ne", &row.ne);
            t_region->SetBranchAddress("x0", &row.x0);
            t_region->SetBranchAddress("y0", &row.y0);
            for (int i_channel = 0; i_channel < 8; ++i_channel) {
                t_region->SetBranchStatus(branch_names[i_channel], 1);
                t_region->SetBranchAddress(branch_names[i_channel], &vec_waves[i_channel]);
            }
            const Long64_t entries =
                max_entries_per_region > 0 ? std::min<Long64_t>(max_entries_per_region, t_region->GetEntries()) : t_region->GetEntries();
            for (Long64_t i_entry = 0; i_entry < entries; ++i_entry) {
                if (t_region->GetEntry(i_entry) <= 0)
                    return false;
                row.region = int(row.x0 >= data.x_mid) + 2 * int(row.y0 >= data.y_mid);
                row.strip_peak.fill(0.);
                row.strip_integral.fill(0.);
                row.strip_accepted.fill(true);
                row.total_peak.fill(0.);
                row.total_integral.fill(0.);
                // 偶数来源只决定12组训练ne边界；峰值/积分统计共用奇数验证观测。
                if (row.source % 2) {
                    double mat_total[3][28]{};
                    for (int i_channel = 0; i_channel < 8; ++i_channel) {
                        // 从库vector前140点独立复制为ROOT向量；H*raw不修改原波形。
                        const TVectorD raw(140, vec_waves[i_channel]->data());
                        const TVectorD shaped = data.mat_h * raw;
                        const int combination = i_channel < 3 ? 0 : i_channel < 5 ? 1 : 2;
                        for (int i_sample = 0; i_sample < 28; ++i_sample) {
                            const double value = i_channel < 5 ? shaped(i_sample) : -shaped(i_sample);
                            row.strip_peak[i_channel] = std::max(row.strip_peak[i_channel], value);
                            row.strip_integral[i_channel] += 25. * value;
                            mat_total[combination][i_sample] += value;
                        }
                    }
                    for (int i_combination = 0; i_combination < 3; ++i_combination) {
                        for (int i_sample = 0; i_sample < 28; ++i_sample) {
                            row.total_peak[i_combination] = std::max(row.total_peak[i_combination], mat_total[i_combination][i_sample]);
                            row.total_integral[i_combination] += 25. * mat_total[i_combination][i_sample];
                        }
                    }
                    for (int i_channel : {1, 2, 6, 7}) {
                        const int center = i_channel < 5 ? 0 : 5;
                        row.strip_accepted[i_channel] = row.strip_integral[center] != 0. && row.strip_integral[i_channel] / row.strip_integral[center] > .01;
                    }
                }
                data.vec_records.push_back(row);
            }
            t_region->ResetBranchAddresses();
            for (auto* wave : vec_waves)
                delete wave;
        }
    }
    return true;
}
// 【统计/拟合】峰值与积分共用同一套12组统计和GLS；value/meanValue表示本次选定的物理量。
// 每次方向、组合、位置区分别统计，不混合不同条件；SEM用于组均值直线拟合。
void draw_signal_charge(const SignalLibrary& data, TDirectory& dir_output, int direction, bool use_sum_channels, int position_region, bool use_integral,
                      const char* input_file) {
    using namespace SimAnalysis;
    constexpr int kGroups = 12, kSamples = 28;
    const int n_input_channels = direction == 0 ? 5 : 3;
    const int n_channels = use_sum_channels ? (direction == 0 ? 2 : 1) : n_input_channels;
    const char* x_branches[]{"sigzero", "sigxtestminus2", "sigxtest2", "sigxtestminus1", "sigxtest1"};
    const char* y_branches[]{"sigy", "sigytestminus1", "sigytest1"};
    const char* x_titles[]{"X center case: central", "X center case: left neighbor", "X center case: right neighbor", "X between case: left",
                          "X between case: right"};
    const char* y_titles[]{"Y central", "Y left neighbor", "Y right neighbor"};
    const auto* branch_names = direction == 0 ? x_branches : y_branches;
    const char* x_total_titles[]{"X center case: summed three channels", "X between case: summed two channels"};
    const char* y_total_titles[]{"Y summed three channels"};
    const char* x_total_branches[]{"sigzero+sigxtestminus2+sigxtest2", "sigxtestminus1+sigxtest1"};
    const char* y_total_branches[]{"sigy+sigytestminus1+sigytest1"};
    const auto* observable_titles = use_sum_channels ? (direction == 0 ? x_total_titles : y_total_titles) : (direction == 0 ? x_titles : y_titles);
    const auto* output_branches = use_sum_channels ? (direction == 0 ? x_total_branches : y_total_branches) : branch_names;

    const double x_mid = data.x_mid, y_mid = data.y_mid;
    std::vector<int> vec_training_charge;
    std::vector<SignalObservable> validation;
    Long64_t n_training = 0;
    for (const auto& source : data.vec_records) {
        if (position_region >= 0 && source.region != position_region)
            continue;
        if (source.source % 2 == 0) {
            ++n_training;
            if (source.ne > 0)
                vec_training_charge.push_back(source.ne);
            continue;
        }
        SignalObservable row;
        row.source_entry = source.source;
        row.ne = source.ne;
        row.x0 = source.x0;
        row.y0 = source.y0;
        for (int i_channel = 0; i_channel < n_channels; ++i_channel) {
            // 单条与总波形分别取值，总波形不套用邻条cut；本方法选定后只累计自己的value。
            if (use_sum_channels) {
                const int combination = direction == 0 ? i_channel : 2;
                row.value[i_channel] = use_integral ? source.total_integral[combination] : source.total_peak[combination];
                row.accepted[i_channel] = true;
            } else {
                const int strip = direction == 0 ? i_channel : 5 + i_channel;
                row.value[i_channel] = use_integral ? source.strip_integral[strip] : source.strip_peak[strip];
                row.accepted[i_channel] = source.strip_accepted[strip];
            }
        }
        validation.push_back(row);
    }
    std::sort(vec_training_charge.begin(), vec_training_charge.end());
    double vec_edge[kGroups + 1];
    for (int i_group_index = 0; i_group_index <= kGroups; ++i_group_index)
        vec_edge[i_group_index] = vec_training_charge[(vec_training_charge.size() - 1) * i_group_index / kGroups];
    int max_ne = vec_training_charge.back();
    for (const auto& row : validation)
        max_ne = std::max(max_ne, row.ne);

    // ===== 2. 保存逐记录峰值和正电荷分组均值，ne0保留但不拟合 =====
    dir_output.cd();
    TTree t_records(use_integral ? "signal_integrals" : "signal_peaks", "Validation single-record peak or signed integral, no residual subtraction");
    Long64_t source_entry = 0, count = 0;
    int channel = 0, ne = 0, group = 0;
    double x0 = 0., y0 = 0.;
    int record_region = 0;
    double value = 0., mean_ne = 0., mean_value = 0., value_sd = 0., value_sem = 0.;
    t_records.Branch("source_entry", &source_entry);
    t_records.Branch("channel", &channel);
    t_records.Branch("ne", &ne);
    t_records.Branch(use_integral ? "integral" : "peak", &value);
    t_records.Branch("x0_mm", &x0);
    t_records.Branch("y0_mm", &y0);
    t_records.Branch("position_region", &record_region);
    TTree t_groups(use_integral ? "integral_groups" : "peak_groups", "group0=ne0; group1..12=train positive-ne quantiles, open validation tails");
    t_groups.Branch("channel", &channel);
    t_groups.Branch("group", &group);
    t_groups.Branch("count", &count);
    t_groups.Branch("mean_ne", &mean_ne);
    t_groups.Branch(use_integral ? "mean_integral" : "mean_peak", &mean_value);
    t_groups.Branch(use_integral ? "integral_std" : "peak_std", &value_sd);
    t_groups.Branch(use_integral ? "integral_sem" : "peak_sem", &value_sem);
    TTree t_fits("linear_fit", "Descriptive free-intercept GLS line to twelve positive-ne validation group means");
    double intercept = 0., slope = 0., intercept_error = 0., slope_error = 0., chi2 = 0., correlation = 0., largest_relative_deviation = 0.;
    int ndf = 0;
    t_fits.Branch("channel", &channel);
    t_fits.Branch("intercept", &intercept);
    t_fits.Branch("slope", &slope);
    t_fits.Branch("intercept_error", &intercept_error);
    t_fits.Branch("slope_error", &slope_error);
    t_fits.Branch("chi2", &chi2);
    t_fits.Branch("ndf", &ndf);
    t_fits.Branch("pearson_positive_ne", &correlation);
    t_fits.Branch("maximum_relative_group_deviation", &largest_relative_deviation);
    const int columns = use_sum_channels ? n_channels : 3;
    const int rows = n_channels > 3 ? 2 : 1;
    TCanvas c_density(use_integral ? "signal_integral_vs_avalanche" : "signal_peak_vs_avalanche",
                    "Signal observable versus avalanche size, validation records", 600 * columns, 500 * rows);
    c_density.Divide(columns, rows);
    TCanvas c_deviations("linear_mean_residual", "Deviation of group mean observable from straight line", 600 * columns, 500 * rows);
    c_deviations.Divide(columns, rows);
    for (channel = 0; channel < n_channels; ++channel) {
        Long64_t vec_counts[kGroups + 1]{};
        double vec_sum_q[kGroups + 1]{}, vec_sum_a[kGroups + 1]{}, vec_sum_a2[kGroups + 1]{}, sum_q2 = 0., sum_qa = 0.;
        double min_peak = 0., max_peak = 0.;
        for (const auto& row : validation) {
            if (!row.accepted[channel])
                continue;
            min_peak = std::min(min_peak, row.value[channel]);
            max_peak = std::max(max_peak, row.value[channel]);
        }
        const double spread = max_peak - min_peak;
        TH2D h2_histogram(Form("%s_density_c%d", use_integral ? "integral" : "peak", channel),
                       Form("%s;Avalanche size ne [electrons];%s", observable_titles[channel],
                            use_integral ? "Signal integral [signal units ns]" : "Signal peak amplitude"),
                       160, -5., max_ne + 5., 140, use_integral ? min_peak - .03 * spread : 0.,
                       use_integral ? max_peak + .05 * spread : max_peak * 1.05);
        h2_histogram.SetDirectory(nullptr);
        h2_histogram.SetStats(false);
        for (const auto& row : validation) {
            if (!row.accepted[channel])
                continue;
            source_entry = row.source_entry;
            ne = row.ne;
            value = row.value[channel];
            x0 = row.x0 * 10.;
            y0 = row.y0 * 10.;
            record_region = int(row.x0 >= x_mid) + 2 * int(row.y0 >= y_mid);
            t_records.Fill();
            h2_histogram.Fill(ne, value);
            int position = 0;
            while (position < kGroups - 1 && !(ne < vec_edge[1 + position]))
                ++position;
            group = ne == 0 ? 0 : 1 + position;
            ++vec_counts[group];
            vec_sum_q[group] += ne;
            vec_sum_a[group] += value;
            vec_sum_a2[group] += value * value;
            if (ne > 0) {
                sum_q2 += double(ne) * ne;
                sum_qa += ne * value;
            }
        }
        double vec_q[kGroups]{}, vec_a[kGroups]{}, vec_se[kGroups]{}, vec_zero[kGroups]{};
        int n_fit_groups = 0;
        for (group = 0; group <= kGroups; ++group) {
            count = vec_counts[group];
            if (!count)
                continue;
            mean_ne = vec_sum_q[group] / count;
            mean_value = vec_sum_a[group] / count;
            value_sd = count > 1 ? std::sqrt(std::max(0., (vec_sum_a2[group] - count * mean_value * mean_value) / (count - 1))) : 0.;
            value_sem = value_sd / std::sqrt(double(count));
            t_groups.Fill();
            if (group > 0 && count > 1 && value_sem > 0.) {
                vec_q[n_fit_groups] = mean_ne;
                vec_a[n_fit_groups] = mean_value;
                vec_se[n_fit_groups] = value_sem;
                ++n_fit_groups;
            }
        }
        if (n_fit_groups < 3) {
            c_density.cd(channel + 1);
            gPad->SetLogz();
            h2_histogram.DrawCopy("COLZ");
            TPaveText p_label(.15, .75, .8, .88, "NDC");
            p_label.SetFillColor(kWhite);
            p_label.AddText("Insufficient populated groups: no line fit");
            p_label.DrawClone();
            continue;
        }
        // ===== 3. 直线检验使用组均值SEM；同时保存逐记录相关系数但不以其判定线性 =====
        TMatrixD design(n_fit_groups, 2), mat_covariance(n_fit_groups, n_fit_groups);
        TVectorD values(n_fit_groups);
        for (int i_group_index = 0; i_group_index < n_fit_groups; ++i_group_index) {
            design(i_group_index, 0) = 1.;
            design(i_group_index, 1) = vec_q[i_group_index] / 1000.;
            mat_covariance(i_group_index, i_group_index) = vec_se[i_group_index] * vec_se[i_group_index];
            values(i_group_index) = vec_a[i_group_index];
        }
        // 这是组均值的描述性直线拟合，不是标定或电荷重建。
        // 通用接口fit.charge为(a,1000*b)，fit.Vcharge来自输入SEM协方差，不按chi2重标定。
        const auto fit = FitGLS(design, mat_covariance, values);
        intercept = fit.charge(0);
        slope = fit.charge(1) / 1000.;
        intercept_error = std::sqrt(fit.Vcharge(0, 0));
        slope_error = std::sqrt(fit.Vcharge(1, 1)) / 1000.;
        chi2 = fit.chi2;
        ndf = fit.degreesOfFreedom;
        double n_positive = 0., sum_total_q = 0., sum_total_a = 0., sum_total_a2 = 0.;
        for (int i_group_index = 1; i_group_index <= kGroups; ++i_group_index) {
            n_positive += vec_counts[i_group_index];
            sum_total_q += vec_sum_q[i_group_index];
            sum_total_a += vec_sum_a[i_group_index];
            sum_total_a2 += vec_sum_a2[i_group_index];
        }
        correlation = (sum_qa - sum_total_q * sum_total_a / n_positive) /
                      std::sqrt((sum_q2 - sum_total_q * sum_total_q / n_positive) * (sum_total_a2 - sum_total_a * sum_total_a / n_positive));
        double vec_residual[kGroups];
        largest_relative_deviation = 0.;
        for (int i_group_index = 0; i_group_index < n_fit_groups; ++i_group_index) {
            vec_residual[i_group_index] = vec_a[i_group_index] - intercept - slope * vec_q[i_group_index];
            largest_relative_deviation = std::max(largest_relative_deviation, std::abs(vec_residual[i_group_index]) / std::abs(vec_a[i_group_index]));
        }
        t_fits.Fill();
        fit.Vcharge.Write(Form("scaled_linear_covariance_c%d", channel));
        c_density.cd(channel + 1);
        gPad->SetLeftMargin(.15);
        gPad->SetRightMargin(.16);
        gPad->SetLogz();
        h2_histogram.DrawCopy("COLZ");
        TGraphErrors g_means(n_fit_groups, vec_q, vec_a, vec_zero, vec_se);
        g_means.SetName(Form("%s_c%d", use_integral ? "integral_means" : "peak_means", channel));
        g_means.SetMarkerStyle(20);
        g_means.SetMarkerSize(.6);
        g_means.DrawClone("P SAME");
        TF1 f_line(Form("%s_c%d", use_integral ? "integral_line" : "peak_line", channel), "pol1", vec_q[0], vec_q[n_fit_groups - 1]);
        f_line.SetParameters(intercept, slope);
        f_line.SetLineColor(kRed);
        f_line.SetLineWidth(2);
        f_line.DrawClone("SAME");
        TPaveText p_label(.17, .65, .65, .88, "NDC");
        p_label.SetFillColor(kWhite);
        p_label.SetBorderSize(0);
        p_label.SetTextAlign(12);
        p_label.SetTextSize(.026);
        if (position_region >= 0)
            p_label.AddText(Form("Position region %d", position_region));
        p_label.AddText(Form("%s = a + b ne (%d group means)", use_integral ? "Integral" : "Peak", n_fit_groups));
        p_label.AddText(Form("a = %.4g #pm %.2g", intercept, intercept_error));
        p_label.AddText(Form("b = %.4g #pm %.2g", slope, slope_error));
        p_label.AddText(Form("#chi^{2}/ndf = %.2f/%d", chi2, ndf));
        p_label.AddText(Form("Pearson r = %.4f", correlation));
        p_label.DrawClone();
        c_deviations.cd(channel + 1);
        gPad->SetLeftMargin(.15);
        TGraphErrors g_graph(n_fit_groups, vec_q, vec_residual, vec_zero, vec_se);
        g_graph.SetName(Form("line_residual_c%d", channel));
        g_graph.SetTitle(Form("%s;Mean avalanche size ne;Mean %s minus fitted line", observable_titles[channel], use_integral ? "integral" : "peak"));
        g_graph.SetMarkerStyle(20);
        g_graph.DrawClone("AP");
        TF1 f_zero(Form("zero_c%d", channel), "0", vec_q[0], vec_q[n_fit_groups - 1]);
        f_zero.SetLineColor(kRed);
        f_zero.DrawClone("SAME");
        std::cout << output_branches[channel] << " chi2/ndf=" << chi2 << '/' << ndf << " r=" << correlation
                  << " max relative mean deviation=" << largest_relative_deviation << '\n';
    }
    TNamed("neighbor_integral_cut", "Channels1/2: signed I_neighbor/I_center > 0.01, no C cut; central, X between case and total waveforms "
                                    "unchanged; training quantile boundaries from all even-source positive-ne events")
        .Write();
    t_records.Write();
    t_groups.Write();
    t_fits.Write();
    c_density.Write();
    c_deviations.Write();
    TVectorD quantiles(kGroups + 1, vec_edge);
    quantiles.Write("training_ne_quantiles");
    TNamed("input_file", input_file).Write();
    TNamed("readout_direction", direction == 0 ? "X" : "Y").Write();
    for (int i_channel = 0; i_channel < n_channels; ++i_channel)
        TNamed(Form("channel_%d_branch", i_channel), output_branches[i_channel]).Write();
    TParameter<Long64_t>("training_records", n_training).Write();
    TParameter<Long64_t>("validation_records", validation.size()).Write();
    TParameter<int>("position_region", position_region).Write();
    TParameter<double>("position_xmid_mm", x_mid * 10.).Write();
    TParameter<double>("position_ymid_mm", y_mid * 10.).Write();
    TNamed("position_definition", "region=(x0>=xmid)+2*(y0>=ymid), using original library initial coordinates; region0 lowXlowY,1 "
                                  "highXlowY,2 lowXhighY,3 highXhighY; each region trains its own positive-ne quantile boundaries")
        .Write();
    TNamed("waveform_combination",
           use_sum_channels ? "Waveforms summed before peak extraction; X cases separate, Y separate" : "Individual channels")
        .Write();
    TNamed("definition", "Same-source peak/integral extraction; even-source12 training ne quantiles; odd validation, independent neighbor "
                         "cut. Free-intercept GLS to group means weighted by SEM; ne0 kept outside fit. X original/Y flipped, signed 25ns "
                         "integral; no clipping or new correction.")
        .Write();
}

struct LibraryPeakIntegral {
    Long64_t source_entry = 0;
    int ne = 0, region = 0;
    double peak_value = 0., integral_value = 0., x0 = 0., y0 = 0.;
};
void draw_peak_integral(const SignalLibrary& data, TDirectory& dir_output, int direction, bool use_sum_channels) {
    const int n_channels = use_sum_channels ? (direction == 0 ? 2 : 1) : (direction == 0 ? 5 : 3);
    const char* x_titles[]{"X center case: central", "X center case: left neighbor", "X center case: right neighbor", "X between case: left",
                          "X between case: right"};
    const char* y_titles[]{"Y central", "Y left neighbor", "Y right neighbor"};
    const char* x_total_titles[]{"X center total", "X between total"};
    const char* y_total_titles[]{"Y total"};
    const auto* observable_titles = use_sum_channels ? (direction == 0 ? x_total_titles : y_total_titles) : (direction == 0 ? x_titles : y_titles);

    Long64_t peak_source = 0;
    int peak_ne = 0, region = 0;
    double peak_value = 0., integral_value = 0., x0 = 0., y0 = 0.;
    std::vector<std::vector<LibraryPeakIntegral>> rows(n_channels);
    for (const auto& source : data.vec_records) {
        if (source.source % 2 == 0)
            continue;
        for (int i_channel = 0; i_channel < n_channels; ++i_channel) {
            LibraryPeakIntegral row;
            row.source_entry = source.source;
            row.ne = source.ne;
            row.region = source.region;
            row.x0 = 10. * source.x0;
            row.y0 = 10. * source.y0;
            if (use_sum_channels) {
                const int combination = direction == 0 ? i_channel : 2;
                row.peak_value = source.total_peak[combination];
                row.integral_value = source.total_integral[combination];
            } else {
                const int strip = direction == 0 ? i_channel : 5 + i_channel;
                if (!source.strip_accepted[strip])
                    continue;
                row.peak_value = source.strip_peak[strip];
                row.integral_value = source.strip_integral[strip];
            }
            rows[i_channel].push_back(row);
        }
    }
    dir_output.cd();
    TTree t_pairs("signal_peak_integral", "Same-source validation peak and signed integral; per-neighbor signed integral ratio > 0.01");
    int channel = 0;
    t_pairs.Branch("source_entry", &peak_source);
    t_pairs.Branch("channel", &channel);
    t_pairs.Branch("ne", &peak_ne);
    t_pairs.Branch("position_region", &region);
    t_pairs.Branch("x0_mm", &x0);
    t_pairs.Branch("y0_mm", &y0);
    t_pairs.Branch("peak", &peak_value);
    t_pairs.Branch("integral", &integral_value);
    TTree t_statistics("peak_integral_summary", "Pearson and descriptive unweighted free-intercept OLS on individual pairs");
    Long64_t count = 0, negative_count = 0, zero_peak_count = 0;
    int position_region = -1;
    double correlation = 0., intercept = 0., slope = 0., rms = 0.;
    t_statistics.Branch("channel", &channel);
    t_statistics.Branch("position_region", &position_region);
    t_statistics.Branch("count", &count);
    t_statistics.Branch("negative_integrals", &negative_count);
    t_statistics.Branch("zero_peaks", &zero_peak_count);
    t_statistics.Branch("pearson", &correlation);
    t_statistics.Branch("intercept", &intercept);
    t_statistics.Branch("slope_ns", &slope);
    t_statistics.Branch("residual_rms", &rms);
    const int columns = use_sum_channels ? n_channels : 3;
    const int n_canvas_rows = n_channels > 3 ? 2 : 1;
    TCanvas c_overall("signal_peak_vs_integral", "Signal integral versus signal peak", 600 * columns, 500 * n_canvas_rows);
    c_overall.Divide(columns, n_canvas_rows);
    for (channel = 0; channel < n_channels; ++channel) {
        double max_peak = 0., min_integral = 0., max_integral = 0.;
        for (const auto& row : rows[channel]) {
            max_peak = std::max(max_peak, row.peak_value);
            min_integral = std::min(min_integral, row.integral_value);
            max_integral = std::max(max_integral, row.integral_value);
            peak_source = row.source_entry;
            peak_ne = row.ne;
            region = row.region;
            peak_value = row.peak_value;
            integral_value = row.integral_value;
            x0 = row.x0;
            y0 = row.y0;
            t_pairs.Fill();
        }
        const double integral_range = max_integral - min_integral;
        const double low = min_integral - .03 * integral_range, high = max_integral + .05 * integral_range;
        // 全样本与四区的坐标、bin尺寸及计数色标相同；四区计数可逐bin还原全样本。
        TH2D h2_all(Form("all_c%d", channel), "", 160, 0., max_peak * 1.05, 140, low, high);
        h2_all.SetDirectory(nullptr);
        for (const auto& row : rows[channel])
            h2_all.Fill(row.peak_value, row.integral_value);
        const double max_count = h2_all.GetMaximum();
        TCanvas c_quadrants(Form("channel_%d_quadrants", channel), observable_titles[channel], 1400, 1000);
        c_quadrants.Divide(2, 2);
        for (position_region = -1; position_region < 4; ++position_region) {
            if (position_region < 0)
                c_overall.cd(channel + 1);
            else
                c_quadrants.cd(position_region + 1);
            gPad->SetLeftMargin(.15);
            gPad->SetRightMargin(.16);
            gPad->SetLogz();
            TH2D h2_histogram(Form("peak_integral_c%d_r%d", channel, position_region),
                           Form("%s%s;Signal peak amplitude;Signed signal integral [signal unit ns]", observable_titles[channel],
                                position_region < 0 ? "" : Form(" | region %d", position_region)),
                           160, 0., max_peak * 1.05, 140, low, high);
            h2_histogram.SetDirectory(nullptr);
            h2_histogram.SetStats(false);
            h2_histogram.SetMinimum(1.);
            h2_histogram.SetMaximum(max_count);
            count = 0;
            negative_count = 0;
            zero_peak_count = 0;
            double sum_p = 0., sum_i = 0., sum_p2 = 0., sum_i2 = 0., sum_pi = 0.;
            for (const auto& row : rows[channel]) {
                if (position_region >= 0 && row.region != position_region)
                    continue;
                h2_histogram.Fill(row.peak_value, row.integral_value);
                ++count;
                if (row.integral_value < 0.)
                    ++negative_count;
                if (row.peak_value == 0.)
                    ++zero_peak_count;
                sum_p += row.peak_value;
                sum_i += row.integral_value;
                sum_p2 += row.peak_value * row.peak_value;
                sum_i2 += row.integral_value * row.integral_value;
                sum_pi += row.peak_value * row.integral_value;
            }
            const double variance_peak = sum_p2 - sum_p * sum_p / count;
            const double variance_integral = sum_i2 - sum_i * sum_i / count;
            const double covariance_pi = sum_pi - sum_p * sum_i / count;
            correlation = covariance_pi / std::sqrt(variance_peak * variance_integral);
            slope = covariance_pi / variance_peak;
            intercept = (sum_i - slope * sum_p) / count;
            double residual_square = 0.;
            for (const auto& row : rows[channel]) {
                if (position_region >= 0 && row.region != position_region)
                    continue;
                const double res = row.integral_value - intercept - slope * row.peak_value;
                residual_square += res * res;
            }
            rms = std::sqrt(residual_square / count);
            t_statistics.Fill();
            h2_histogram.DrawCopy("COLZ");
            // 逐记录OLS只作形状比例诊断，不给出假设同方差的拟合显著性或误差。
            TF1 f_line(Form("integral_peak_line_c%d_r%d", channel, position_region), "pol1", 0., max_peak);
            f_line.SetParameters(intercept, slope);
            f_line.SetLineColor(kRed);
            f_line.DrawClone("SAME");
            TPaveText p_label(.17, .67, .65, .88, "NDC");
            p_label.SetFillColor(kWhite);
            p_label.SetBorderSize(0);
            p_label.SetTextAlign(12);
            p_label.SetTextSize(.027);
            p_label.AddText(Form("N = %lld, r = %.4f", count, correlation));
            p_label.AddText("Integral = a + b Peak (OLS)");
            p_label.AddText(Form("a = %.4g, b = %.4g ns", intercept, slope));
            p_label.AddText(Form("RMS = %.4g", rms));
            p_label.DrawClone();
            if (position_region < 0)
                std::cout << observable_titles[channel] << " r=" << correlation << " slope_ns=" << slope << " residual_rms=" << rms << '\n';
        }
        c_quadrants.Modified();
        c_quadrants.Update();
        dir_output.cd();
        c_quadrants.Write();
    }
    c_overall.Modified();
    c_overall.Update();
    dir_output.cd();
    c_overall.Write();
    TNamed("neighbor_integral_cut",
           "Channels1/2 inherit signed I_neighbor/I_center >0.01; central, X between case and total unchanged; no C cut")
        .Write();
    t_pairs.Write();
    t_statistics.Write();
    TNamed("readout_direction", direction == 0 ? "X" : "Y").Write();
    TNamed("waveform_combination",
           use_sum_channels ? "Sum corresponding waveforms before peak and integral; X cases separate" : "Individual channels")
        .Write();
    TNamed("definition",
           "Peak/integral extracted together from the same source/channel; tau50ns dt25ns no-noise validation. Canonical rows stored in "
           "root signal_features, individual-pair/group fits stored in corresponding directories. X peak=max(y), I=25ns sum(y); Y "
           "peak=-min(y), I=-25ns sum(y). Includes ne0; individual neighbor channels1/2 inherit signed integral ratio >0.01 from inputs; "
           "central, X between case and total unchanged. All and four original-position quadrants use same axes, bins and count scale per "
           "channel. OLS free-intercept lines describe individual pairs, no correction or homoscedastic significance claim; slope has "
           "units ns and does not by itself define a unique pulse width.")
        .Write();
}

struct LibraryCentralNeighbors {
    int ne = 0, region = 0, mask = 0;
    std::array<double, 3> peak_value{}, integral_value{};
};
struct LibraryNeighborRatio {
    Long64_t source = 0;
    int ne = 0, region = 0;
    double center_peak = 0., neighbor_peak = 0., center_integral = 0., neighbor_integral = 0.;
    double peak_ratio = 0., integral_ratio = 0.;
    bool is_peak_valid = false, is_integral_valid = false;
};
void draw_neighbor_ratios(const SignalLibrary& data, TDirectory& dir_output, int direction) {

    std::map<Long64_t, LibraryCentralNeighbors> map_events;
    for (const auto& source : data.vec_records) {
        if (source.source % 2 == 0)
            continue;
        auto& row = map_events[source.source];
        row.ne = source.ne;
        row.region = source.region;
        for (int i_channel = 0; i_channel < 3; ++i_channel) {
            const int i_index = direction == 0 ? i_channel : i_channel + 5;
            if (!source.strip_accepted[i_index])
                continue;
            row.peak_value[i_channel] = source.strip_peak[i_index];
            row.integral_value[i_channel] = source.strip_integral[i_index];
            row.mask |= 1 << i_channel;
        }
    }
    std::array<std::vector<LibraryNeighborRatio>, 2> rows;
    int n_used = 0;
    for (const auto& event_entry : map_events) {

        const auto& event_data = event_entry.second;
        if (!(event_data.mask & 1)) {
            std::cerr << "Missing central or neighbor channel\n";
            return;
        }
        ++n_used;
        for (int side = 0; side < 2; ++side) {
            if (!(event_data.mask & (1 << (side + 1))))
                continue;
            LibraryNeighborRatio row;
            row.source = event_entry.first;
            row.ne = event_data.ne;
            row.region = event_data.region;
            row.center_peak = event_data.peak_value[0];
            row.neighbor_peak = event_data.peak_value[side + 1];
            row.center_integral = event_data.integral_value[0];
            row.neighbor_integral = event_data.integral_value[side + 1];
            row.peak_ratio = row.center_peak != 0. ? row.neighbor_peak / row.center_peak : std::numeric_limits<double>::quiet_NaN();
            row.integral_ratio =
                row.center_integral != 0. ? row.neighbor_integral / row.center_integral : std::numeric_limits<double>::quiet_NaN();
            row.is_peak_valid = std::isfinite(row.peak_ratio);
            row.is_integral_valid = std::isfinite(row.integral_ratio);
            rows[side].push_back(row);
        }
    }

    // ===== 2. 保存原始分子/分母、比值及有效标志 =====
    dir_output.cd();
    int neighbor = 1;
    LibraryNeighborRatio neighbor_record;
    TTree t_records("neighbor_central_ratios", "Left/right neighbor divided by central; invalid ratios retained as NaN");
    t_records.Branch("source_entry", &neighbor_record.source);
    t_records.Branch("ne", &neighbor_record.ne);
    t_records.Branch("position_region", &neighbor_record.region);
    t_records.Branch("neighbor_channel", &neighbor);
    t_records.Branch("central_peak", &neighbor_record.center_peak);
    t_records.Branch("neighbor_peak", &neighbor_record.neighbor_peak);
    t_records.Branch("central_integral", &neighbor_record.center_integral);
    t_records.Branch("neighbor_integral", &neighbor_record.neighbor_integral);
    t_records.Branch("peak_ratio", &neighbor_record.peak_ratio);
    t_records.Branch("integral_ratio", &neighbor_record.integral_ratio);
    t_records.Branch("peak_ratio_valid", &neighbor_record.is_peak_valid);
    t_records.Branch("integral_ratio_valid", &neighbor_record.is_integral_valid);
    Long64_t count = 0, peak_count = 0, integral_count = 0, pair_count = 0, negative_count = 0, zero_peak_denominator = 0,
             zero_integral_denominator = 0;
    int position_region = -1;
    TTree t_summary("ratio_counts", "Exact counts per side and position, including invalid and negative integral ratios");
    t_summary.Branch("neighbor_channel", &neighbor);
    t_summary.Branch("position_region", &position_region);
    t_summary.Branch("records", &count);
    t_summary.Branch("valid_peak_ratios", &peak_count);
    t_summary.Branch("valid_integral_ratios", &integral_count);
    t_summary.Branch("valid_pairs", &pair_count);
    t_summary.Branch("negative_integral_ratios", &negative_count);
    t_summary.Branch("zero_peak_denominators", &zero_peak_denominator);
    t_summary.Branch("zero_integral_denominators", &zero_integral_denominator);
    // 所有方向/邻条/位置区使用同一原始比值范围；溢出不截断或丢弃。
    constexpr double kPeakLow = 0., kPeakHigh = 1., kIntegralLow = -1., kIntegralHigh = 1.;
    constexpr double kNeLow = 0., kNeHigh = 1000., kMaxDisplayCount = 50050.;
    constexpr int kBins = 200;
    const char* keys[]{"peak_ratio_distribution", "integral_ratio_distribution", "peak_ratio_vs_integral_ratio", "peak_ratio_vs_ne",
                       "integral_ratio_vs_ne"};
    const char* x_titles[]{"Peak ratio A_{neighbor}/A_{central}", "Integral ratio I_{neighbor}/I_{central}",
                          "Peak ratio A_{neighbor}/A_{central}", "Avalanche size ne", "Avalanche size ne"};
    const char* y_titles[]{"Records", "Records", "Integral ratio I_{neighbor}/I_{central}", "Peak ratio A_{neighbor}/A_{central}",
                          "Integral ratio I_{neighbor}/I_{central}"};
    TCanvas c_peak_distribution(keys[0], keys[0], 1400, 550);
    TCanvas c_integral_distribution(keys[1], keys[1], 1400, 550);
    TCanvas c_pair(keys[2], keys[2], 1400, 550);
    TCanvas c_peak(keys[3], keys[3], 1400, 550);
    TCanvas c_integral(keys[4], keys[4], 1400, 550);
    TCanvas* vec_canvases[]{&c_peak_distribution, &c_integral_distribution, &c_pair, &c_peak, &c_integral};
    for (auto* c_canvas : vec_canvases)
        c_canvas->Divide(2, 1);
    TTree t_plot_counts("plot_counts", "Raw ratio display counts; same fixed ranges for directions, sides and regions");
    int metric = 0;
    Long64_t n_valid = 0, n_undefined = 0, n_in_view = 0, n_outside = 0;
    t_plot_counts.Branch("neighbor_channel", &neighbor);
    t_plot_counts.Branch("position_region", &position_region);
    t_plot_counts.Branch("metric", &metric);
    t_plot_counts.Branch("valid", &n_valid);
    t_plot_counts.Branch("undefined", &n_undefined);
    t_plot_counts.Branch("in_view", &n_in_view);
    t_plot_counts.Branch("outside", &n_outside);

    // ===== 3. 两种比值一维分布、相互二维关系及各自与ne的关系 =====
    for (int side = 0; side < 2; ++side) {
        neighbor = side + 1;
        for (const auto& row : rows[side]) {
            neighbor_record = row;
            t_records.Fill();
        }
        for (position_region = -1; position_region < 4; ++position_region) {
            count = peak_count = integral_count = pair_count = negative_count = zero_peak_denominator = zero_integral_denominator = 0;
            for (const auto& row : rows[side]) {
                if (position_region >= 0 && row.region != position_region)
                    continue;
                ++count;
                if (row.is_peak_valid)
                    ++peak_count;
                if (row.is_integral_valid)
                    ++integral_count;
                if (row.is_peak_valid && row.is_integral_valid)
                    ++pair_count;
                if (row.is_integral_valid && row.integral_ratio < 0.)
                    ++negative_count;
                if (row.center_peak == 0.)
                    ++zero_peak_denominator;
                if (row.center_integral == 0.)
                    ++zero_integral_denominator;
            }
            t_summary.Fill();
        }
        for (metric = 0; metric < 5; ++metric) {
            const bool is_one_dimensional = metric < 2;
            const double x_low = metric == 1 ? kIntegralLow : (metric >= 3 ? kNeLow : kPeakLow);
            const double x_high = metric == 1 ? kIntegralHigh : (metric >= 3 ? kNeHigh : kPeakHigh);
            const double y_low = metric == 3 ? kPeakLow : kIntegralLow;
            const double y_high = metric == 3 ? kPeakHigh : kIntegralHigh;
            TCanvas c_quadrants(Form("%s_neighbor_%d_quadrants", keys[metric], neighbor), "Position quadrants", 1400, 1000);
            c_quadrants.Divide(2, 2);
            for (position_region = -1; position_region < 4; ++position_region) {
                if (position_region < 0)
                    vec_canvases[metric]->cd(side + 1);
                else
                    c_quadrants.cd(position_region + 1);
                gPad->SetLeftMargin(.15);
                gPad->SetRightMargin(is_one_dimensional ? .05 : .16);
                if (is_one_dimensional)
                    gPad->SetLogy();
                else
                    gPad->SetLogz();
                const TString title_text =
                    Form("%c %s neighbor / central%s;%s;%s", direction == 0 ? 'X' : 'Y', side == 0 ? "left" : "right",
                         position_region < 0 ? "" : Form(" | region %d", position_region), x_titles[metric], y_titles[metric]);
                TH1D h_distribution(Form("distribution_s%d_m%d_r%d", side, metric, position_region), title_text, kBins, x_low, x_high);
                h_distribution.SetDirectory(nullptr);
                h_distribution.SetStats(false);
                TH2D h2_density(Form("density_s%d_m%d_r%d", side, metric, position_region), title_text, kBins, x_low, x_high, kBins, y_low, y_high);
                h2_density.SetDirectory(nullptr);
                h2_density.SetStats(false);
                n_valid = n_undefined = n_in_view = n_outside = 0;
                for (const auto& row : rows[side]) {
                    if (position_region >= 0 && row.region != position_region)
                        continue;
                    const bool is_defined = metric == 0 || metric == 3
                                             ? row.is_peak_valid
                                             : (metric == 1 || metric == 4 ? row.is_integral_valid : row.is_peak_valid && row.is_integral_valid);
                    if (!is_defined) {
                        ++n_undefined;
                        continue;
                    }
                    ++n_valid;
                    const double x_value = metric == 1 ? row.integral_ratio : (metric >= 3 ? row.ne : row.peak_ratio);
                    const double y_value = metric == 3 ? row.peak_ratio : row.integral_ratio;
                    if (is_one_dimensional)
                        h_distribution.Fill(x_value);
                    else
                        h2_density.Fill(x_value, y_value);
                    if (x_value >= x_low && x_value < x_high && (is_one_dimensional || (y_value >= y_low && y_value < y_high)))
                        ++n_in_view;
                    else
                        ++n_outside;
                }
                t_plot_counts.Fill();
                if (is_one_dimensional) {
                    h_distribution.SetMinimum(1.);
                    h_distribution.SetMaximum(kMaxDisplayCount);
                    h_distribution.SetLineColor(kBlue);
                    h_distribution.SetLineWidth(2);
                    h_distribution.DrawCopy("HIST");
                } else {
                    h2_density.SetMinimum(1.);
                    h2_density.SetMaximum(kMaxDisplayCount);
                    h2_density.DrawCopy("COLZ");
                }
                TPaveText p_label(is_one_dimensional ? .44 : .19, .74, is_one_dimensional ? .91 : .67, .89, "NDC");
                p_label.SetFillColor(kWhite);
                p_label.SetBorderSize(0);
                p_label.SetTextSize(.026);
                p_label.AddText(Form("Valid=%lld, undefined=%lld", n_valid, n_undefined));
                p_label.AddText(Form("In view=%lld, outside=%lld", n_in_view, n_outside));
                p_label.DrawClone();
            }
            c_quadrants.Modified();
            c_quadrants.Update();
            dir_output.cd();
            c_quadrants.Write();
        }
    }
    dir_output.cd();
    for (auto* c_canvas : vec_canvases) {
        c_canvas->Modified();
        c_canvas->Update();
        c_canvas->Write();
    }
    TNamed("neighbor_integral_cut", "Signed I_neighbor/I_center > 0.01, inherited independently per neighbor from paired input; no C cut")
        .Write();
    t_records.Write();
    t_summary.Write();
    t_plot_counts.Write();

    TNamed("readout_direction", direction == 0 ? "X" : "Y").Write();
    TNamed("definition",
           "Left/channel1 and right/channel2 each divided by central/channel0, raw ratios with no coordinate transform. tau50ns dt25ns "
           "no-noise validation records. Exact zero denominators/nonfinite ratios invalid (NaN); ne0 retained; signed integral ratio >0.01 "
           "inherited from input; each neighbor selected independently. Five plots: peak ratio 1D, signed integral ratio 1D, pair 2D, each "
           "ratio versus ne. Shared fixed ranges peak[0,1), integral[-1,1), ne[0,1000), including all directions/sides/regions. Counts "
           "kept in histogram under/overflow and plot_counts; raw values unchanged. Only count axes and color scale logarithmic, ratio "
           "axes linear. Shared count scale1..50050. No fitting or correction, X center case only.")
        .Write();
}

void draw_position_comparisons(TFile& file_output, bool use_sum_channels, bool use_integral) {
    struct Comparison {
        const char* name;
        const char* label;
        const char* direction;
        int source_pad;
    };
    const std::vector<Comparison> comparisons = use_sum_channels
                                                    ? std::vector<Comparison>{{"X_center_quadrants", "X center total", "X", 1},
                                                                              {"X_between_quadrants", "X between total", "X", 2},
                                                                              {"Y_quadrants", "Y total", "Y", 1}}
                                                    : std::vector<Comparison>{{"X_central_quadrants", "X central", "X", 1},
                                                                              {"X_left_neighbor_quadrants", "X left neighbor", "X", 2},
                                                                              {"X_right_neighbor_quadrants", "X right neighbor", "X", 3},
                                                                              {"X_between_left_quadrants", "X between left", "X", 4},
                                                                              {"X_between_right_quadrants", "X between right", "X", 5},
                                                                              {"Y_central_quadrants", "Y central", "Y", 1},
                                                                              {"Y_left_neighbor_quadrants", "Y left neighbor", "Y", 2},
                                                                              {"Y_right_neighbor_quadrants", "Y right neighbor", "Y", 3}};
    const TString prefix = use_sum_channels ? "total_signal_" + TString(use_integral ? "integral" : "peak") + "_vs_avalanche_"
                                       : "signal_" + TString(use_integral ? "integral" : "peak") + "_vs_avalanche_";
    const TString comparison_path =
        TString("position_quadrants/") + (use_sum_channels ? "total_" : "strip_") + (use_integral ? "integral" : "peak") + "_quadrants";
    file_output.mkdir(comparison_path);
    TDirectory& dir_output = *file_output.GetDirectory(comparison_path);
    for (const auto& comparison : comparisons) {
        // 四个区域沿用未分区总图的坐标、bin尺寸和计数色标，便于直接比较散布。
        TDirectory& unsplit = *file_output.GetDirectory(prefix + comparison.direction);
        auto* original = unsplit.Get<TCanvas>(use_integral ? "signal_integral_vs_avalanche" : "signal_peak_vs_avalanche");
        if (!original) {
            std::cerr << "Missing unsplit result\n";
            return;
        }
        TH2* h2_original = nullptr;
        for (auto* object : *original->GetPad(comparison.source_pad)->GetListOfPrimitives())
            if (auto* h2_histogram = dynamic_cast<TH2*>(object))
                h2_original = h2_histogram;
        const double max_ne = h2_original->GetXaxis()->GetXmax();
        const double max_peak = h2_original->GetYaxis()->GetXmax();
        const double min_peak = h2_original->GetYaxis()->GetXmin();
        const double max_count = h2_original->GetMaximum();
        TCanvas c_canvas(comparison.name, comparison.name, 1400, 1000);
        c_canvas.Divide(2, 2);
        for (int region = 0; region < 4; ++region) {
            TDirectory& dir_input = *file_output.GetDirectory(Form("position_quadrants/region%d/%s%s", region, prefix.Data(), comparison.direction));
            auto* source = dir_input.Get<TCanvas>(use_integral ? "signal_integral_vs_avalanche" : "signal_peak_vs_avalanche");
            if (!source) {
                std::cerr << "Missing position result\n";
                return;
            }
            auto* target = c_canvas.cd(region + 1);
            target->SetLeftMargin(.15);
            target->SetRightMargin(.16);
            target->SetLogz();
            auto* p_pad = source->GetPad(comparison.source_pad);
            TH2D h2_histogram(Form("%s_density_r%d", comparison.name, region),
                           Form("%s | R%d: x0 %s 0.60, y0 %s 0.60 mm;Avalanche size ne [electrons];Signal peak", comparison.label, region,
                                region % 2 ? ">=" : "<", region / 2 ? ">=" : "<"),
                           160, -5., max_ne, 140, min_peak, max_peak);
            h2_histogram.SetDirectory(nullptr);
            h2_histogram.SetStats(false);
            h2_histogram.SetMinimum(1.);
            h2_histogram.SetMaximum(max_count);
            auto* t_records = dir_input.Get<TTree>(use_integral ? "signal_integrals" : "signal_peaks");
            int channel = 0, ne = 0;
            double peak_value = 0.;
            t_records->SetBranchAddress("channel", &channel);
            t_records->SetBranchAddress("ne", &ne);
            t_records->SetBranchAddress(use_integral ? "integral" : "peak", &peak_value);
            for (Long64_t i_entry = 0; i_entry < t_records->GetEntries(); ++i_entry) {
                if (t_records->GetEntry(i_entry) <= 0) {
                    std::cerr << "Cannot read position peaks\n";
                    return;
                }
                if (channel == comparison.source_pad - 1)
                    h2_histogram.Fill(ne, peak_value);
            }
            t_records->ResetBranchAddresses();
            h2_histogram.DrawCopy("COLZ");
            for (auto* link = p_pad->GetListOfPrimitives()->FirstLink(); link; link = link->Next()) {
                auto* object = link->GetObject();
                if (object->InheritsFrom("TFrame") || object->InheritsFrom("TH2") || TString(object->GetName()) == "title")
                    continue;
                auto* object_copy = object->Clone();
                if (auto* named = dynamic_cast<TNamed*>(object_copy))
                    named->SetName(Form("%s_r%d_%s", comparison.name, region, object->GetName()));
                object_copy->SetBit(kCanDelete);
                object_copy->Draw(link->GetOption());
            }
        }
        c_canvas.Modified();
        c_canvas.Update();
        dir_output.cd();
        c_canvas.Write();
    }
    TNamed("definition", "Original library position split at x0=0.60 mm,y0=0.60 mm. Pads1..4=regions0..3, "
                         "lowXlowY/highXlowY/lowXhighY/highXhighY. Separate channels by default; sumChannels=true uses three separate "
                         "summed readout combinations. Direct object clones into independent pads, no nested pads.")
        .Write();
}

struct RegionalLine {
    double intercept = 0., slope = 0., x_min = 0., x_max = 0.;
    Long64_t count = 0;
};

// ROOT的cd(n)按父画布名寻找子pad，重命名父画布时必须同步子pad名称。
void name_regional_canvas(TCanvas* c_canvas, TString name) {
    c_canvas->SetName(name);
    for (auto* object : *c_canvas->GetListOfPrimitives()) {
        if (auto* p_pad = dynamic_cast<TPad*>(object))
            p_pad->SetName(Form("%s_%d", name.Data(), p_pad->GetNumber()));
    }
}

// 主图统一重画All/四区拟合线及本宏图例，重复运行不会叠加重复图形。
void draw_regional_lines(TPad* p_pad, const std::array<RegionalLine, 5>& lines, int channel, int metric) {
    p_pad->cd();
    const int colors[]{kBlack, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7};
    const TString legend_name = Form("region_overlay_legend_m%d_c%d", metric, channel);
    if (auto* old = p_pad->GetListOfPrimitives()->FindObject(legend_name)) {
        p_pad->GetListOfPrimitives()->Remove(old);
        delete old;
    }
    TLegend legend_curves(.61, .65, .83, .89);
    legend_curves.SetName(legend_name);
    legend_curves.SetFillColor(kWhite);
    legend_curves.SetBorderSize(0);
    legend_curves.SetTextSize(.026);
    // 原有全样本拟合线由新的黑虚线代替，原参数框保留。
    std::vector<TObject*> vec_previous_fits;
    for (auto* object : *p_pad->GetListOfPrimitives()) {
        if (object->InheritsFrom("TF1"))
            vec_previous_fits.push_back(object);
    }
    for (auto* object : vec_previous_fits) {
        p_pad->GetListOfPrimitives()->Remove(object);
        delete object;
    }
    for (int i_index = 0; i_index < 5; ++i_index) {
        const auto& row = lines[i_index];
        if (row.count < 3 || !(row.x_max > row.x_min) || !std::isfinite(row.intercept) || !std::isfinite(row.slope))
            continue;
        TF1 f_line(Form("region_overlay_m%d_c%d_r%d", metric, channel, i_index - 1), "pol1", row.x_min, row.x_max, TF1::EAddToList::kNo);
        f_line.SetParameters(row.intercept, row.slope);
        f_line.SetLineColor(colors[i_index]);
        f_line.SetLineStyle(i_index == 0 ? 2 : 1);
        f_line.SetLineWidth(2);
        auto* f_drawn = f_line.DrawClone("SAME");
        static_cast<TF1*>(f_drawn)->AddToGlobalList(false);
        legend_curves.AddEntry(f_drawn, i_index == 0 ? "All" : Form("Region %d", i_index - 1), "l");
    }
    legend_curves.DrawClone();
    p_pad->Modified();
}
void overlay_signal_regions(TFile& file_output) {
    const char* single_keys_x[]{"X_central_quadrants", "X_left_neighbor_quadrants", "X_right_neighbor_quadrants", "X_between_left_quadrants",
                              "X_between_right_quadrants"};
    const char* single_keys_y[]{"Y_central_quadrants", "Y_left_neighbor_quadrants", "Y_right_neighbor_quadrants"};
    const char* total_keys_x[]{"X_center_quadrants", "X_between_quadrants"};
    const char* total_keys_y[]{"Y_quadrants"};
    for (int observable = 0; observable < 4; ++observable) {
        for (int i_total = 0; i_total < (observable == 3 ? 1 : 2); ++i_total) {
            for (int direction = 0; direction < 2; ++direction) {
                const TString suffix = direction == 0 ? "X" : "Y";
                const TString prefix = i_total ? "total_signal_" : "signal_";
                const TString variable =
                    observable == 0 ? "peak_vs_avalanche_" : (observable == 1 ? "integral_vs_avalanche_" : "peak_vs_integral_");
                const TString file_name = observable == 3 ? "neighbor_central_ratios_" + suffix : prefix + variable + suffix;
                TDirectory& dir_output = *file_output.GetDirectory(file_name);
                if (!file_output.GetDirectory(file_name)) {
                    std::cerr << "Cannot update " << file_name << '\n';
                    return;
                }
                const int n_channels = observable == 3 ? 2 : (i_total ? (direction == 0 ? 2 : 1) : (direction == 0 ? 5 : 3));
                int channel = 0, region = -1, metric = 0;
                RegionalLine regional_line;
                TTree t_summaries("region_overlay_summary",
                                "Main plot lines: global and four original-position fits; ratio fits only within shared displayed ranges");
                t_summaries.SetDirectory(nullptr);
                t_summaries.Branch("channel", &channel);
                t_summaries.Branch("region", &region);
                t_summaries.Branch("metric", &metric);
                t_summaries.Branch("intercept", &regional_line.intercept);
                t_summaries.Branch("slope", &regional_line.slope);
                t_summaries.Branch("xmin", &regional_line.x_min);
                t_summaries.Branch("xmax", &regional_line.x_max);
                t_summaries.Branch("count", &regional_line.count);

                // ===== 1. 峰值/积分对ne：把四区画布写入未分区ROOT，直接复用已有GLS直线 =====
                if (observable < 2) {
                    const TString canvas_key = observable == 0 ? "signal_peak_vs_avalanche" : "signal_integral_vs_avalanche";
                    const TString graph_prefix = observable == 0 ? "peak" : "integral";
                    auto* c_main = dir_output.Get<TCanvas>(canvas_key);
                    if (!c_main) {
                        std::cerr << "Missing main canvas\n";
                        return;
                    }
                    name_regional_canvas(c_main, "overlay_" + file_name + "_main");
                    TDirectory& comparison =
                        *file_output.GetDirectory(TString("position_quadrants/") + (i_total ? "total_" : "strip_") + graph_prefix + "_quadrants");
                    if (!file_output.GetDirectory(TString("position_quadrants/") + (i_total ? "total_" : "strip_") + graph_prefix + "_quadrants")) {
                        std::cerr << "Missing quadrant comparison\n";
                        return;
                    }
                    const auto* comparison_keys =
                        i_total ? (direction == 0 ? total_keys_x : total_keys_y) : (direction == 0 ? single_keys_x : single_keys_y);
                    for (channel = 0; channel < n_channels; ++channel) {
                        auto* c_quadrant = comparison.Get<TCanvas>(comparison_keys[channel]);
                        if (!c_quadrant) {
                            std::cerr << "Missing quadrant canvas\n";
                            return;
                        }
                        auto* object_copy = static_cast<TCanvas*>(c_quadrant->Clone(Form("%s_c%d_quadrants", file_name.Data(), channel)));
                        name_regional_canvas(object_copy, object_copy->GetName());
                        dir_output.cd();
                        object_copy->Write(Form("channel_%d_quadrants", channel), TObject::kOverwrite);
                        delete object_copy;
                        std::array<RegionalLine, 5> lines;
                        for (region = -1; region < 4; ++region) {
                            TDirectory& dir_fit_input = *file_output.GetDirectory(
                                region < 0 ? file_name : TString(Form("position_quadrants/region%d/", region)) + file_name);
                            auto* t_fits = dir_fit_input.Get<TTree>("linear_fit");
                            auto* t_groups = dir_fit_input.Get<TTree>(graph_prefix + "_groups");
                            if (!t_fits || !t_groups) {
                                std::cerr << "Missing linear fit data\n";
                                return;
                            }
                            int source_channel = 0, group = 0;
                            Long64_t group_count = 0;
                            double mean_q = 0.;
                            regional_line.intercept = std::numeric_limits<double>::quiet_NaN();
                            regional_line.slope = std::numeric_limits<double>::quiet_NaN();
                            bool is_fit_found = false;
                            t_fits->SetBranchAddress("channel", &source_channel);
                            t_fits->SetBranchAddress("intercept", &regional_line.intercept);
                            t_fits->SetBranchAddress("slope", &regional_line.slope);
                            for (Long64_t i_entry = 0; i_entry < t_fits->GetEntries(); ++i_entry) {
                                t_fits->GetEntry(i_entry);
                                if (source_channel == channel) {
                                    is_fit_found = true;
                                    break;
                                }
                            }
                            t_fits->ResetBranchAddresses();
                            if (!is_fit_found) {
                                regional_line = RegionalLine{};
                                lines[region + 1] = regional_line;
                                continue;
                            }
                            regional_line.x_min = std::numeric_limits<double>::infinity();
                            regional_line.x_max = 0.;
                            regional_line.count = 0;
                            t_groups->SetBranchAddress("channel", &source_channel);
                            t_groups->SetBranchAddress("group", &group);
                            t_groups->SetBranchAddress("count", &group_count);
                            t_groups->SetBranchAddress("mean_ne", &mean_q);
                            for (Long64_t i_entry = 0; i_entry < t_groups->GetEntries(); ++i_entry) {
                                t_groups->GetEntry(i_entry);
                                if (source_channel != channel || group == 0)
                                    continue;
                                regional_line.x_min = std::min(regional_line.x_min, mean_q);
                                regional_line.x_max = std::max(regional_line.x_max, mean_q);
                                regional_line.count += group_count;
                            }
                            t_groups->ResetBranchAddresses();
                            lines[region + 1] = regional_line;
                            t_summaries.Fill();
                        }
                        draw_regional_lines(static_cast<TPad*>(c_main->GetPad(channel + 1)), lines, channel, metric);
                    }
                    dir_output.cd();
                    c_main->Modified();
                    c_main->Update();
                    c_main->Write(canvas_key, TObject::kOverwrite);
                }

                // ===== 2. 峰值—积分：四区画布已在主ROOT，复用每区已有的逐记录OLS =====
                if (observable == 2) {
                    auto* c_main = dir_output.Get<TCanvas>("signal_peak_vs_integral");
                    auto* t_fits = dir_output.Get<TTree>("peak_integral_summary");
                    auto* t_records = dir_output.Get<TTree>("signal_peak_integral");
                    if (!c_main || !t_fits || !t_records) {
                        std::cerr << "Missing peak-integral data\n";
                        return;
                    }
                    name_regional_canvas(c_main, "overlay_" + file_name + "_main");
                    int source_channel = 0, source_region = -1;
                    Long64_t count = 0;
                    double intercept = 0., slope = 0., peak_value = 0.;
                    t_fits->SetBranchAddress("channel", &source_channel);
                    t_fits->SetBranchAddress("position_region", &source_region);
                    t_fits->SetBranchAddress("count", &count);
                    t_fits->SetBranchAddress("intercept", &intercept);
                    t_fits->SetBranchAddress("slope_ns", &slope);
                    for (channel = 0; channel < n_channels; ++channel) {
                        std::array<RegionalLine, 5> lines;
                        for (auto& item : lines)
                            item.x_min = std::numeric_limits<double>::infinity();
                        for (Long64_t i_entry = 0; i_entry < t_fits->GetEntries(); ++i_entry) {
                            t_fits->GetEntry(i_entry);
                            if (source_channel != channel)
                                continue;
                            auto& item = lines[source_region + 1];
                            item.intercept = intercept;
                            item.slope = slope;
                            item.count = count;
                        }
                        int record_channel = 0, record_region = 0;
                        t_records->SetBranchAddress("channel", &record_channel);
                        t_records->SetBranchAddress("position_region", &record_region);
                        t_records->SetBranchAddress("peak", &peak_value);
                        for (Long64_t i_entry = 0; i_entry < t_records->GetEntries(); ++i_entry) {
                            t_records->GetEntry(i_entry);
                            if (record_channel != channel)
                                continue;
                            for (int i_index : {0, record_region + 1}) {
                                lines[i_index].x_min = std::min(lines[i_index].x_min, peak_value);
                                lines[i_index].x_max = std::max(lines[i_index].x_max, peak_value);
                            }
                        }
                        t_records->ResetBranchAddresses();
                        for (region = -1; region < 4; ++region) {
                            regional_line = lines[region + 1];
                            t_summaries.Fill();
                        }
                        draw_regional_lines(static_cast<TPad*>(c_main->GetPad(channel + 1)), lines, channel, metric);
                    }
                    t_fits->ResetBranchAddresses();
                    dir_output.cd();
                    c_main->Modified();
                    c_main->Update();
                    c_main->Write("signal_peak_vs_integral", TObject::kOverwrite);
                }

                // ===== 3. 三类比值二维图：仅在已统一的可见范围内作逐记录OLS =====
                if (observable == 3) {
                    auto* t_records = dir_output.Get<TTree>("neighbor_central_ratios");
                    if (!t_records) {
                        std::cerr << "Missing ratio records\n";
                        return;
                    }
                    int neighbor = 0, record_region = 0, ne = 0;
                    double peak_ratio = 0., integral_ratio = 0.;
                    bool is_peak_valid = false, is_integral_valid = false;
                    t_records->SetBranchAddress("neighbor_channel", &neighbor);
                    t_records->SetBranchAddress("position_region", &record_region);
                    t_records->SetBranchAddress("ne", &ne);
                    t_records->SetBranchAddress("peak_ratio", &peak_ratio);
                    t_records->SetBranchAddress("integral_ratio", &integral_ratio);
                    t_records->SetBranchAddress("peak_ratio_valid", &is_peak_valid);
                    t_records->SetBranchAddress("integral_ratio_valid", &is_integral_valid);
                    const char* keys[]{"peak_ratio_vs_integral_ratio", "peak_ratio_vs_ne", "integral_ratio_vs_ne"};
                    for (metric = 0; metric < 3; ++metric) {
                        auto* c_main = dir_output.Get<TCanvas>(keys[metric]);
                        if (!c_main) {
                            std::cerr << "Missing ratio main canvas\n";
                            return;
                        }
                        name_regional_canvas(c_main, Form("overlay_ratio_%d_%d_main", direction, metric));
                        for (channel = 0; channel < 2; ++channel) {
                            std::array<RegionalLine, 5> lines;
                            for (region = -1; region < 4; ++region) {
                                double sum_x = 0., sum_y = 0., sum_xx = 0., sum_xy = 0.;
                                regional_line = RegionalLine{};
                                regional_line.x_min = std::numeric_limits<double>::infinity();
                                for (Long64_t i_entry = 0; i_entry < t_records->GetEntries(); ++i_entry) {
                                    t_records->GetEntry(i_entry);
                                    if (neighbor != channel + 1 || (region >= 0 && record_region != region))
                                        continue;
                                    if ((metric == 0 && !(is_peak_valid && is_integral_valid)) || (metric == 1 && !is_peak_valid) ||
                                        (metric == 2 && !is_integral_valid))
                                        continue;
                                    const double x_value = metric == 0 ? peak_ratio : ne;
                                    const double y_value = metric == 1 ? peak_ratio : integral_ratio;
                                    const double x_max = metric == 0 ? 1. : 1000.;
                                    const double ymin = metric == 1 ? 0. : -1.;
                                    if (x_value < 0. || x_value >= x_max || y_value < ymin || y_value >= 1.)
                                        continue;
                                    ++regional_line.count;
                                    sum_x += x_value;
                                    sum_y += y_value;
                                    sum_xx += x_value * x_value;
                                    sum_xy += x_value * y_value;
                                    regional_line.x_min = std::min(regional_line.x_min, x_value);
                                    regional_line.x_max = std::max(regional_line.x_max, x_value);
                                }
                                const double variance_x = sum_xx - sum_x * sum_x / regional_line.count;
                                if (regional_line.count < 2 || !(variance_x > 0.)) {
                                    lines[region + 1] = RegionalLine{};
                                    continue;
                                }
                                regional_line.slope = (sum_xy - sum_x * sum_y / regional_line.count) / variance_x;
                                regional_line.intercept = (sum_y - regional_line.slope * sum_x) / regional_line.count;
                                lines[region + 1] = regional_line;
                                t_summaries.Fill();
                            }
                            draw_regional_lines(static_cast<TPad*>(c_main->GetPad(channel + 1)), lines, channel, metric);
                            const TString quadrant_key = Form("%s_neighbor_%d_quadrants", keys[metric], channel + 1);
                            auto* c_quadrant = dir_output.Get<TCanvas>(quadrant_key);
                            if (!c_quadrant) {
                                std::cerr << "Missing ratio quadrant canvas\n";
                                return;
                            }
                            name_regional_canvas(c_quadrant, Form("overlay_ratio_%d_%d_c%d_quadrants", direction, metric, channel));
                            const int colors[]{kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7};
                            for (int i_region = 0; i_region < 4; ++i_region) {
                                auto* p_pad = static_cast<TPad*>(c_quadrant->GetPad(i_region + 1));
                                if (!p_pad) {
                                    std::cerr << "Missing ratio region pad " << i_region << std::endl;
                                    return;
                                }
                                p_pad->cd();
                                for (const TString& object_name :
                                     {TString("ratio_region_fit"), TString(Form("ratio_region_fit_c%d_m%d_r%d", channel, metric, i_region)),
                                      TString("ratio_region_parameters")}) {
                                    if (auto* old = p_pad->GetListOfPrimitives()->FindObject(object_name)) {
                                        p_pad->GetListOfPrimitives()->Remove(old);
                                        delete old;
                                    }
                                }
                                const auto& row = lines[i_region + 1];
                                TF1 f_curve(Form("ratio_region_fit_c%d_m%d_r%d", channel, metric, i_region), "pol1", row.x_min, row.x_max,
                                          TF1::EAddToList::kNo);
                                f_curve.SetParameters(row.intercept, row.slope);
                                f_curve.SetLineColor(colors[i_region]);
                                f_curve.SetLineWidth(2);
                                static_cast<TF1*>(f_curve.DrawClone("SAME"))->AddToGlobalList(false);
                                TPaveText p_label(.19, .59, .67, .73, "NDC");
                                p_label.SetName("ratio_region_parameters");
                                p_label.SetFillColor(kWhite);
                                p_label.SetBorderSize(0);
                                p_label.SetTextSize(.025);
                                p_label.AddText(Form("Visible-window OLS, N=%lld", row.count));
                                p_label.AddText(Form("a=%.4g, b=%.4g", row.intercept, row.slope));
                                p_label.DrawClone();
                            }
                            c_quadrant->Modified();
                            c_quadrant->Update();
                            dir_output.cd();
                            c_quadrant->Write(quadrant_key, TObject::kOverwrite);
                        }
                        dir_output.cd();
                        c_main->Modified();
                        c_main->Update();
                        c_main->Write(keys[metric], TObject::kOverwrite);
                    }
                    t_records->ResetBranchAddresses();
                }
                dir_output.cd();
                t_summaries.Write("region_overlay_summary", TObject::kOverwrite);
                TNamed("region_overlay_definition",
                       "All main 2D plots overlay All (black dashed), R0 blue, R1 green, R2 magenta, R3 orange. Original position "
                       "midpoints0.60mm. Peak/integral versus ne reuse original12-group GLS fits; peak versus integral reuse original "
                       "individual-pair OLS. Ratio plots use visible-window individual-pair OLS, explicitly conditioned on raw peak "
                       "ratio[0,1), integral ratio[-1,1), ne[0,1000); not a correction or evidence of global linearity. Lines limited to "
                       "each fit's observed x range. Quadrant canvases stored in same main file; original numerical trees retained.")
                    .Write("region_overlay_definition", TObject::kOverwrite);
                std::cout << "Updated " << file_name << '\n';
            }
        }
    }
}

} // namespace

// 【已知条件】原库100个region、140点/5ns，x0/y0单位cm；ne为整次雪崩电子数。
// 【求解目标】一次读取同时提取峰值、积分、ne，作逐条/总波形及四区两两相关和邻条比值。
// H为28x140；tau50ns、dt25ns，700ns窗口；偶数只决定12组边界，奇数独立验证。
// maxEntriesPerRegion=0全量，正数作小样本；不加噪声、不做电荷或残差修正。
void garfield_sample_library_signal_analysis_AIinit(int max_entries_per_region = 0, const char* output_file = "",
                                                    const char* input_file = "data/sim/samplelibrary_avalanche.root") {
    // ===== 1. 单次读库、构建H、共用峰值与积分观测 =====
    SignalLibrary data;
    if (!read_signal_library(input_file, max_entries_per_region, data)) {
        std::cerr << "Cannot prepare signal observables\n";
        return;
    }
    const TString output_path = *output_file ? output_file
                                            : "result/sim/microtpc/charge/study/sample_library_residual/tau50ns/dt25ns/"
                                              "cut_1percent/merged/signal_analysis.root";
    gSystem->mkdir(gSystem->DirName(output_path.Data()), true);
    TFile file_output(output_path.Data(), "RECREATE");
    if (file_output.IsZombie())
        return;
    // ===== 2. X/Y、逐条/总波形分别处理；峰值和积分共用同一套12组GLS =====
    for (int direction = 0; direction < 2; ++direction) {
        for (int i_total = 0; i_total < 2; ++i_total) {
            const TString prefix = i_total ? "total_signal_" : "signal_";
            for (int region = -1; region < 4; ++region) {
                const TString path = region < 0 ? "" : Form("position_quadrants/region%d/", region);
                for (int i_quantity = 0; i_quantity < 2; ++i_quantity) {
                    const TString name = path + prefix + (i_quantity == 0 ? "peak" : "integral") + "_vs_avalanche_" + char('X' + direction);
                    file_output.mkdir(name, "", true);
                    auto* dir_output = file_output.GetDirectory(name);
                    draw_signal_charge(data, *dir_output, direction, i_total, region, i_quantity == 1, input_file);
                }
            }
            file_output.mkdir(prefix + "peak_vs_integral_" + char('X' + direction));
            auto* paired = file_output.GetDirectory(prefix + "peak_vs_integral_" + char('X' + direction));
            draw_peak_integral(data, *paired, direction, i_total);
        }
        file_output.mkdir(Form("neighbor_central_ratios_%c", 'X' + direction));
        auto* ratios = file_output.GetDirectory(Form("neighbor_central_ratios_%c", 'X' + direction));
        draw_neighbor_ratios(data, *ratios, direction);
    }
    // ===== 3. 同ROOT内汇总四区并叠线，不再通过中间ROOT配对 =====
    for (int i_total = 0; i_total < 2; ++i_total) {
        for (int i_integral = 0; i_integral < 2; ++i_integral)
            draw_position_comparisons(file_output, i_total, i_integral);
    }
    overlay_signal_regions(file_output);

    // ===== 4. 保存一份同源特征，删除已用于汇总的重复观测树和画布 =====
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        for (int i_total = 0; i_total < 2; ++i_total) {
            const TString prefix = i_total ? "total_signal_" : "signal_";
            for (int region = -1; region < 4; ++region) {
                const TString path = region < 0 ? "" : Form("position_quadrants/region%d/", region);
                for (int i_quantity = 0; i_quantity < 2; ++i_quantity) {
                    const TString kind = i_quantity == 0 ? "peak" : "integral";
                    auto* dir_target = file_output.GetDirectory(path + prefix + kind + "_vs_avalanche_" + char('X' + i_axis));
                    dir_target->Delete(i_quantity == 0 ? "signal_peaks;*" : "signal_integrals;*");
                    // 四区原始密度图已包含在主目录的channel_N_quadrants总画布中。
                    if (region >= 0)
                        dir_target->Delete("signal_" + kind + "_vs_avalanche;*");
                }
            }
            file_output.GetDirectory(prefix + "peak_vs_integral_" + char('X' + i_axis))->Delete("signal_peak_integral;*");
        }
    }
    auto* dir_quadrants = file_output.GetDirectory("position_quadrants");
    for (const char* kind : {"strip_peak", "total_peak", "strip_integral", "total_integral"})
        dir_quadrants->Delete(TString(kind) + "_quadrants;*");
    file_output.cd();
    SignalFeatures row;
    std::array<double, 11> peak_value{}, integral_value{};
    std::array<bool, 11> accepted{};
    TTree t_features("signal_features", "One shared odd-source observation for all correlations; arrays0..7 strips,8..10 totals");
    t_features.SetAutoSave(0);
    t_features.Branch("source_entry", &row.source);
    t_features.Branch("ne", &row.ne);
    t_features.Branch("position_region", &row.region);
    t_features.Branch("x0_cm", &row.x0);
    t_features.Branch("y0_cm", &row.y0);
    t_features.Branch("peak", peak_value.data(), "peak[11]/D");
    t_features.Branch("integral", integral_value.data(), "integral[11]/D");
    t_features.Branch("accepted", accepted.data(), "accepted[11]/O");
    for (const auto& source : data.vec_records) {
        if (source.source % 2 == 0)
            continue;
        row = source;
        // 只在导出时拼接：0..7为逐条，8/9/10为X中心总/X跨条总/Y总；不含重建值或逐条电荷真值。
        std::copy(source.strip_peak.begin(), source.strip_peak.end(), peak_value.begin());
        std::copy(source.total_peak.begin(), source.total_peak.end(), peak_value.begin() + 8);
        std::copy(source.strip_integral.begin(), source.strip_integral.end(), integral_value.begin());
        std::copy(source.total_integral.begin(), source.total_integral.end(), integral_value.begin() + 8);
        std::copy(source.strip_accepted.begin(), source.strip_accepted.end(), accepted.begin());
        std::fill(accepted.begin() + 8, accepted.end(), true);
        t_features.Fill();
    }
    t_features.Write("", TObject::kOverwrite);
    data.mat_h.Write("H");
    TParameter<int>("max_entries_per_region", max_entries_per_region).Write();
    TNamed("input_file", input_file).Write();
    TNamed("definition",
           "Single raw-library pass for peak, signed integral and ne; tau50ns dt25ns, no noise. Even-source12 ne quantiles per position "
           "region; odd-source validation. Each neighbor independently I_neighbor/I_center>0.01, central/between/total unchanged. X center "
           "triplet and between pair separate. One ROOT contains correlation directories, ratios and four-region overlays; GLS group SEM "
           "and individual OLS retain original definitions. Sparse regions skip unavailable fits.")
        .Write();
    std::cout << "Saved " << output_path << '\n';
}
