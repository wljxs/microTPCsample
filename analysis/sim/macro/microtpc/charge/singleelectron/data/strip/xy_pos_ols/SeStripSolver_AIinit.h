#ifndef SE_STRIP_SOLVER_AIINIT_H
#define SE_STRIP_SOLVER_AIINIT_H

#include "SeStripTemplate_AIinit.h"

#include <TDirectory.h>
#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

namespace SeStrip {
// 单电子验证事例：event 编号、真发射层、入射电子数 ne 与初始/终点真值位置（mm）、5 条 28 点波形。
struct SeValidationEvent {
    int event = 0;                 // 事例编号
    int layer = 0;                 // 真发射层 l=0..4
    int ne = 0;                    // 入射电子数 ne（e）
    double x0 = 0.;                // 初始 X 位置真值（mm）
    double y0 = 0.;                // 初始 Y 位置真值（mm）
    double xe1 = 0.;               // X 漂移终点位置真值（mm）
    double ye1 = 0.;               // Y 漂移终点位置真值（mm）
    double arr_x_wave[kStrips][kSamples]{};  // X 排列 5 条×28 点 25 ns 波形（无量纲）
    double arr_y_wave[kStrips][kSamples]{};  // Y 排列 5 条×28 点 25 ns 波形（无量纲）
};

// 绑定 data/validation 的必需分支地址；其余分支关闭读取。
inline void bind_se_validation_event(TTree& t_validation, SeValidationEvent& event_data) {
    t_validation.SetBranchStatus("*", 0);
    for (const char* name : {"event", "layer", "ne", "x0", "y0", "xe1", "ye1", "x_wave", "y_wave"})
        t_validation.SetBranchStatus(name, 1);
    t_validation.SetBranchAddress("event", &event_data.event);
    t_validation.SetBranchAddress("layer", &event_data.layer);
    t_validation.SetBranchAddress("ne", &event_data.ne);
    t_validation.SetBranchAddress("x0", &event_data.x0);
    t_validation.SetBranchAddress("y0", &event_data.y0);
    t_validation.SetBranchAddress("xe1", &event_data.xe1);
    t_validation.SetBranchAddress("ye1", &event_data.ye1);
    t_validation.SetBranchAddress("x_wave", &event_data.arr_x_wave[0][0]);
    t_validation.SetBranchAddress("y_wave", &event_data.arr_y_wave[0][0]);
}

// 判断一条 28 点波形是否含非零采样（j=0..27）。
inline bool is_nonzero_wave(const double wave[kSamples]) {
    for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
        if (wave[i_sample] != 0.)
            return true;
    }
    return false;
}

// 单读出条解算输出：五层重建电荷（e）、相对波形残差平方（无量纲）与波形是否非零。
struct SeStripFit {
    TVectorD vec_charge;          // 五层重建电荷（e），长度 5
    double ratio_squared = 0.;    // ||w-Aq||²/||w||²（j=1..27，无量纲）
    bool has_ratio = false;       // ||w||>0 时为 true
};

// 单读出条用 M 解五层电荷，并用 A 计算 j=1..27 相对波形残差平方。
inline SeStripFit solve_se_strip(const TMatrixD& mat_model_m, const TMatrixD& mat_model_a,
                                 const double wave[kSamples]) {
    TVectorD vec_wave(kSamples);
    for (int i_sample = 0; i_sample < kSamples; ++i_sample)
        vec_wave(i_sample) = wave[i_sample];
    const TVectorD vec_strip_charge = mat_model_m * vec_wave;
    const TVectorD vec_predicted = mat_model_a * vec_strip_charge;
    double residual_squared = 0.;
    double wave_squared = 0.;
    for (int i_sample = 1; i_sample < kSamples; ++i_sample) {
        residual_squared += (vec_wave(i_sample) - vec_predicted(i_sample)) *
                            (vec_wave(i_sample) - vec_predicted(i_sample));
        wave_squared += vec_wave(i_sample) * vec_wave(i_sample);
    }
    SeStripFit fit;
    fit.vec_charge.ResizeTo(vec_strip_charge);
    fit.vec_charge = vec_strip_charge;
    if (wave_squared > 0.) {
        fit.ratio_squared = residual_squared / wave_squared;
        fit.has_ratio = true;
    }
    return fit;
}

// 单个方向的事例重建结果：signed/clipped 质心（mm）、有效标记、五层电荷（e）、
// 事例相对波形残差（无量纲）与稀疏格回退标记。
struct SeStripReco {
    double signed_pos_mm = 0.;   // signed 质心（mm）
    double clipped_pos_mm = 0.;  // clipped 质心（mm）
    bool is_signed_valid = false;   // signed 分母 |Σq_s|>1e-12
    bool is_clipped_valid = false;  // clipped 分母 Σmax(q_s,0)>1e-12
    double arr_charge[kLayers]{};   // 五层重建电荷（e）
    double relative_residual = 0.;  // 事例参与条相对波形残差 RMS（无量纲）
    bool is_fallback = false;       // 本方向是否使用稀疏格回退
};

// 方向内逐条累积 signed/clipped 质心分子分母、五层电荷与相对波形残差平方和。
struct SeCentroidAccumulator {
    double signed_denominator = 0.;   // Σ q_s（e）
    double signed_numerator = 0.;     // Σ q_s*x_s（e·mm）
    double clipped_denominator = 0.;  // Σ max(q_s,0)（e）
    double clipped_numerator = 0.;    // Σ max(q_s,0)*x_s（e·mm）
    double ratio_squared_sum = 0.;    // Σ (||w-Aq||/||w||)²（无量纲）
    int ratio_count = 0;              // ||w||>0 的参与条数
    double arr_layer_charge[kLayers]{};  // Σ_s q_s[l]（e）

    // 按条权重（e）与条中心（mm）累加 signed/clipped 质心。
    void add_weight(double weight, double center_mm) {
        signed_denominator += weight;
        signed_numerator += weight * center_mm;
        const double clipped_weight = std::max(0., weight);
        clipped_denominator += clipped_weight;
        clipped_numerator += clipped_weight * center_mm;
    }

    // 累加单条解算结果：五层电荷、发射层质心权重与相对波形残差。
    void add_strip(const SeStripFit& fit, int emit_layer, double center_mm) {
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            arr_layer_charge[i_layer] += fit.vec_charge(i_layer);
        add_weight(fit.vec_charge(emit_layer), center_mm);
        if (fit.has_ratio) {
            ratio_squared_sum += fit.ratio_squared;
            ++ratio_count;
        }
    }

    // 按阈值判定 signed/clipped 有效性并生成事例方向结果。
    SeStripReco finish(bool is_fallback) const {
        SeStripReco reco;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            reco.arr_charge[i_layer] = arr_layer_charge[i_layer];
        reco.is_signed_valid = std::abs(signed_denominator) > kPositionThreshold;
        reco.is_clipped_valid = clipped_denominator > kPositionThreshold;
        if (reco.is_signed_valid)
            reco.signed_pos_mm = signed_numerator / signed_denominator;
        if (reco.is_clipped_valid)
            reco.clipped_pos_mm = clipped_numerator / clipped_denominator;
        reco.relative_residual = ratio_count > 0 ? std::sqrt(ratio_squared_sum / ratio_count) : 0.;
        reco.is_fallback = is_fallback;
        return reco;
    }
};

// 逐事例结果累积：位置残差（μm）、Emit/Crosstalk/Total 电荷残差（e）、
// 参与条相对波形残差与稀疏回退事例数。
struct SeValidationStats {
    std::vector<double> residual_initial[2][2][kLayers];
    std::vector<double> residual_initial_all[2][2];
    std::vector<double> residual_endpoint[2][2];
    std::vector<double> emit_residual[2];
    std::vector<double> crosstalk_residual[2];
    std::vector<double> total_residual[2];
    Long64_t layer_count[kLayers]{};
    double strip_ratio_squared[2]{};
    Long64_t strip_ratio_count[2]{};
    Long64_t fallback_event_count[2]{};
    Long64_t validation_count = 0;
};

// 把单条解算结果加入事例方向累积，并更新全体验证集相对波形残差统计。
inline void collect_se_strip(SeValidationStats& stats, int direction,
                             SeCentroidAccumulator& accumulator, const SeStripFit& fit,
                             int emit_layer, double center_mm) {
    accumulator.add_strip(fit, emit_layer, center_mm);
    if (fit.has_ratio) {
        stats.strip_ratio_squared[direction] += fit.ratio_squared;
        stats.strip_ratio_count[direction] += 1;
    }
}

// 单事例重建电荷相对 ne 的残差（e）：Emit=q[emit_layer]-ne，Crosstalk 为四个非发射层各自电荷，
// Total=Σ_l q[l]-ne。
struct SeChargeTerms {
    double emit = 0.;                     // 发射层电荷 - ne（e）
    double crosstalk[kLayers - 1]{};      // 四个非发射层各自重建电荷（e）
    double total = 0.;                    // 五层总电荷 - ne（e）
};

inline SeChargeTerms compute_se_charge_terms(const double charge[kLayers], int emit_layer, int ne) {
    SeChargeTerms terms;
    int crosstalk_index = 0;
    double reconstructed_total = 0.;
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        reconstructed_total += charge[i_layer];
        if (i_layer == emit_layer)
            terms.emit = charge[i_layer] - ne;
        else
            terms.crosstalk[crosstalk_index++] = charge[i_layer];
    }
    terms.total = reconstructed_total - ne;
    return terms;
}

// 记录一个验证事例的 X/Y signed/clipped 位置残差（μm）、电荷残差（e）与回退计数。
inline void record_se_event(SeValidationStats& stats, const SeValidationEvent& event_data,
                            const SeStripReco reco[2], bool record_charge) {
    ++stats.layer_count[event_data.layer];
    ++stats.validation_count;
    const double truth_initial[2] = {event_data.x0, event_data.y0};
    const double truth_end[2] = {event_data.xe1, event_data.ye1};
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        if (reco[i_dir].is_fallback)
            ++stats.fallback_event_count[i_dir];
        const double arr_pos[2] = {reco[i_dir].signed_pos_mm,
                                   reco[i_dir].clipped_pos_mm};
        const bool arr_valid[2] = {reco[i_dir].is_signed_valid, reco[i_dir].is_clipped_valid};
        for (int i_mode = 0; i_mode < 2; ++i_mode) {
            if (!arr_valid[i_mode])
                continue;
            const double residual = (arr_pos[i_mode] - truth_initial[i_dir]) * 1000.;
            stats.residual_initial[i_dir][i_mode][event_data.layer].push_back(residual);
            stats.residual_initial_all[i_dir][i_mode].push_back(residual);
            stats.residual_endpoint[i_dir][i_mode].push_back(
                (arr_pos[i_mode] - truth_end[i_dir]) * 1000.);
        }
        if (record_charge) {
            const SeChargeTerms terms =
                compute_se_charge_terms(reco[i_dir].arr_charge, event_data.layer, event_data.ne);
            stats.emit_residual[i_dir].push_back(terms.emit);
            for (int i_layer = 0; i_layer < kLayers - 1; ++i_layer)
                stats.crosstalk_residual[i_dir].push_back(terms.crosstalk[i_layer]);
            stats.total_residual[i_dir].push_back(terms.total);
        }
    }
}

// 样本统计量：均值、样本标准差（N-1）与 RMSE（与样本同单位）。
struct SeMoments {
    double bias = 0.;
    double stddev = 0.;
    double rmse = 0.;
};

inline SeMoments compute_se_moments(const std::vector<double>& vec_values) {
    SeMoments moments;
    const size_t n_values = vec_values.size();
    if (n_values == 0)
        return moments;
    double sum = 0.;
    for (double value : vec_values)
        sum += value;
    moments.bias = sum / n_values;
    double sum_squared = 0.;
    double sum_centered = 0.;
    for (double value : vec_values) {
        sum_squared += value * value;
        sum_centered += (value - moments.bias) * (value - moments.bias);
    }
    moments.stddev = n_values > 1 ? std::sqrt(sum_centered / (n_values - 1)) : 0.;
    moments.rmse = std::sqrt(sum_squared / n_values);
    return moments;
}

// 写出方法 data/summary 位置统计树（direction、weight_mode、truth_kind、layer 与 Bias/SD/RMSE μm）。
inline void write_se_position_summary(TDirectory* dir_data, const char* method_name,
                                      const SeValidationStats& stats) {
    dir_data->cd();
    TTree t_summary("summary", TString::Format(
        "%s 位置统计；layer=-1 为总计；truth_kind=0 为 x0/y0，1 为 xe1/ye1", method_name).Data());
    int direction = 0;
    int weight_mode = 0;
    int truth_kind = 0;
    int layer = 0;
    int count = 0;
    int valid_count = 0;
    double bias = 0.;
    double stddev = 0.;
    double rmse = 0.;
    t_summary.Branch("direction", &direction);
    t_summary.Branch("weight_mode", &weight_mode);
    t_summary.Branch("truth_kind", &truth_kind);
    t_summary.Branch("layer", &layer);
    t_summary.Branch("count", &count);
    t_summary.Branch("valid_count", &valid_count);
    t_summary.Branch("bias_um", &bias);
    t_summary.Branch("std_um", &stddev);
    t_summary.Branch("rmse_um", &rmse);
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        for (int i_mode = 0; i_mode < 2; ++i_mode) {
            direction = i_dir;
            weight_mode = i_mode;
            truth_kind = 0;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                layer = i_layer;
                count = static_cast<int>(stats.layer_count[i_layer]);
                valid_count = static_cast<int>(stats.residual_initial[i_dir][i_mode][i_layer].size());
                const SeMoments moments = compute_se_moments(stats.residual_initial[i_dir][i_mode][i_layer]);
                bias = moments.bias;
                stddev = moments.stddev;
                rmse = moments.rmse;
                t_summary.Fill();
            }
            layer = -1;
            count = static_cast<int>(stats.validation_count);
            valid_count = static_cast<int>(stats.residual_initial_all[i_dir][i_mode].size());
            const SeMoments all_moments = compute_se_moments(stats.residual_initial_all[i_dir][i_mode]);
            bias = all_moments.bias;
            stddev = all_moments.stddev;
            rmse = all_moments.rmse;
            t_summary.Fill();
            truth_kind = 1;
            layer = -1;
            valid_count = static_cast<int>(stats.residual_endpoint[i_dir][i_mode].size());
            const SeMoments end_moments = compute_se_moments(stats.residual_endpoint[i_dir][i_mode]);
            bias = end_moments.bias;
            stddev = end_moments.stddev;
            rmse = end_moments.rmse;
            t_summary.Fill();
        }
    }
    t_summary.Write();
}

// 写出方法 data/charge_summary 电荷统计树（direction、metric 0/1/2 与 Bias/SD/RMSE e）。
inline void write_se_charge_summary(TDirectory* dir_data, const char* method_name,
                                    const SeValidationStats& stats) {
    dir_data->cd();
    TTree t_charge_summary("charge_summary", TString::Format(
        "%s 五层电荷统计；metric 0=Emit,1=Crosstalk,2=Total", method_name).Data());
    int direction = 0;
    int metric = 0;
    int count = 0;
    double bias = 0.;
    double stddev = 0.;
    double rmse = 0.;
    t_charge_summary.Branch("direction", &direction);
    t_charge_summary.Branch("metric", &metric);
    t_charge_summary.Branch("count", &count);
    t_charge_summary.Branch("bias_e", &bias);
    t_charge_summary.Branch("std_e", &stddev);
    t_charge_summary.Branch("rmse_e", &rmse);
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        for (int i_metric = 0; i_metric < 3; ++i_metric) {
            const std::vector<double>& vec_values =
                i_metric == 0 ? stats.emit_residual[i_dir]
                              : (i_metric == 1 ? stats.crosstalk_residual[i_dir]
                                               : stats.total_residual[i_dir]);
            direction = i_dir;
            metric = i_metric;
            count = static_cast<int>(vec_values.size());
            const SeMoments moments = compute_se_moments(vec_values);
            bias = moments.bias;
            stddev = moments.stddev;
            rmse = moments.rmse;
            t_charge_summary.Fill();
        }
    }
    t_charge_summary.Write();
}

// 写出方法 data/fit_summary 相对波形残差 RMS 树（direction、strip_count、relative_residual_rms）。
inline void write_se_fit_summary(TDirectory* dir_data, const char* method_name,
                                 const SeValidationStats& stats) {
    dir_data->cd();
    TTree t_fit_summary("fit_summary", TString::Format("%s 相对波形残差 RMS", method_name).Data());
    int direction = 0;
    Long64_t strip_count = 0;
    double relative_residual_rms = 0.;
    t_fit_summary.Branch("direction", &direction);
    t_fit_summary.Branch("strip_count", &strip_count);
    t_fit_summary.Branch("relative_residual_rms", &relative_residual_rms);
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        direction = i_dir;
        strip_count = stats.strip_ratio_count[i_dir];
        relative_residual_rms = stats.strip_ratio_count[i_dir] > 0
                                    ? std::sqrt(stats.strip_ratio_squared[i_dir] /
                                                stats.strip_ratio_count[i_dir])
                                    : 0.;
        t_fit_summary.Fill();
    }
    t_fit_summary.Write();
}

// 逐事例输出字段：signed/clipped 位置（mm）、有效与回退标记、五层电荷（e）与相对残差。
struct SeEventResult {
    int x_valid_signed = 0;
    int x_valid_clipped = 0;
    int y_valid_signed = 0;
    int y_valid_clipped = 0;
    int fallback_x = 0;
    int fallback_y = 0;
    double x_reco_signed = 0.;
    double x_reco_clipped = 0.;
    double y_reco_signed = 0.;
    double y_reco_clipped = 0.;
    double arr_charge_x[kLayers]{};
    double arr_charge_y[kLayers]{};
    double relative_residual_x = 0.;
    double relative_residual_y = 0.;
};

// 由事例方向重建结果填写输出字段；with_charge=false 时电荷与残差保持零。
inline void update_se_event_result(SeEventResult& result, const SeStripReco reco[2],
                                   bool with_charge) {
    result.x_reco_signed = reco[0].signed_pos_mm;
    result.x_reco_clipped = reco[0].clipped_pos_mm;
    result.y_reco_signed = reco[1].signed_pos_mm;
    result.y_reco_clipped = reco[1].clipped_pos_mm;
    result.x_valid_signed = reco[0].is_signed_valid ? 1 : 0;
    result.x_valid_clipped = reco[0].is_clipped_valid ? 1 : 0;
    result.y_valid_signed = reco[1].is_signed_valid ? 1 : 0;
    result.y_valid_clipped = reco[1].is_clipped_valid ? 1 : 0;
    result.fallback_x = reco[0].is_fallback ? 1 : 0;
    result.fallback_y = reco[1].is_fallback ? 1 : 0;
    if (with_charge) {
        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
            result.arr_charge_x[i_layer] = reco[0].arr_charge[i_layer];
            result.arr_charge_y[i_layer] = reco[1].arr_charge[i_layer];
        }
        result.relative_residual_x = reco[0].relative_residual;
        result.relative_residual_y = reco[1].relative_residual;
    }
}

// 绑定方法 events 树的输入真值、位置、有效/回退标记与电荷残差分支。
inline void bind_se_event_result_branches(TTree& t_results, SeValidationEvent& event_data,
                                          SeEventResult& result, bool with_fallback, bool with_charge) {
    t_results.Branch("event", &event_data.event);
    t_results.Branch("layer", &event_data.layer);
    t_results.Branch("ne", &event_data.ne);
    t_results.Branch("x0_mm", &event_data.x0);
    t_results.Branch("y0_mm", &event_data.y0);
    t_results.Branch("xe1_mm", &event_data.xe1);
    t_results.Branch("ye1_mm", &event_data.ye1);
    t_results.Branch("x_reco_signed_mm", &result.x_reco_signed);
    t_results.Branch("x_reco_clipped_mm", &result.x_reco_clipped);
    t_results.Branch("y_reco_signed_mm", &result.y_reco_signed);
    t_results.Branch("y_reco_clipped_mm", &result.y_reco_clipped);
    t_results.Branch("x_valid_signed", &result.x_valid_signed);
    t_results.Branch("x_valid_clipped", &result.x_valid_clipped);
    t_results.Branch("y_valid_signed", &result.y_valid_signed);
    t_results.Branch("y_valid_clipped", &result.y_valid_clipped);
    if (with_fallback) {
        t_results.Branch("fallback_X", &result.fallback_x);
        t_results.Branch("fallback_Y", &result.fallback_y);
    }
    if (with_charge) {
        t_results.Branch("charge_X", result.arr_charge_x, "charge_X[5]/D");
        t_results.Branch("charge_Y", result.arr_charge_y, "charge_Y[5]/D");
        t_results.Branch("relative_residual_X", &result.relative_residual_x);
        t_results.Branch("relative_residual_Y", &result.relative_residual_y);
    }
}

// 写出方法元数据头：failed 状态、方法名、输入文件与定义文本；response_file 可为空。
inline void begin_se_method_data(TDirectory* dir_data, const char* method_name,
                                 const char* prepared_file, const char* response_file,
                                 const char* definition) {
    dir_data->cd();
    TNamed("solve_status", "failed").Write();
    TNamed("method_name", method_name).Write();
    TNamed("prepared_file", prepared_file).Write();
    if (response_file != nullptr)
        TNamed("response_file", response_file).Write();
    TNamed("definition", definition).Write();
}

// 写出验证事例数、电荷/回退计数，检查写入错误并置 success。
inline bool write_se_method_tail(TFile& file_out, TDirectory* dir_data, const char* method_name,
                                 const char* output_file, Long64_t validation_count,
                                 int has_charge, Long64_t fallback_x, Long64_t fallback_y) {
    dir_data->cd();
    TParameter<Long64_t>("validation_count", validation_count).Write();
    TParameter<int>("has_charge", has_charge).Write();
    TParameter<Long64_t>("fallback_count_X", fallback_x).Write();
    TParameter<Long64_t>("fallback_count_Y", fallback_y).Write();
    if (file_out.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存 " << method_name << " 输出：" << output_file << '\n';
        return false;
    }
    dir_data->cd();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
    return true;
}
}  // namespace SeStrip

#endif
