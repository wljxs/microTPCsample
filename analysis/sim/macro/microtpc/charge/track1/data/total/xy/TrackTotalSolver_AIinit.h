#ifndef TRACK_TOTAL_SOLVER_AIINIT_H
#define TRACK_TOTAL_SOLVER_AIINIT_H

#include "TrackTotalTemplate_AIinit.h"
#include "../../../../../../../pubilc/MatrixUtils.h"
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

namespace TrackTotalOls {
// 径迹观测输入：event、五层真值电荷（e）、直线参数 kx/bx/ky/by（无量纲/mm）、
// 径迹中点坐标（mm）与 28 点 X 总波形（单位电子）。
struct TotalObservation {
    int event = 0;                              // 事例编号
    Long64_t truth[kLayers]{};                  // tier_avalanche_ne 五层真值电荷（e）
    double kx = 0.;                             // x=kx*z+bx 斜率（无量纲）
    double bx = 0.;                             // x=kx*z+bx 截距（mm）
    double ky = 0.;                             // y=ky*z+by 斜率（无量纲）
    double by = 0.;                             // y=ky*z+by 截距（mm）
    double track_mid_x = 0.;                      // 径迹中点 X（mm）
    double track_mid_y = 0.;                      // 径迹中点 Y（mm）
    std::vector<double>* observed = nullptr;    // 28 点 X 总波形（单位电子）
};

// 逐径迹输出字段：五层真值与重建电荷（e）、总电荷与残差（e）及 fallback 标记。
struct TotalEvent {
    double q_true[kLayers]{};     // 五层真值电荷（e）
    double q_reco[kLayers]{};     // 五层重建电荷（e）
    double residual[kLayers]{};  // 重建减真值电荷（e）
    double q_true_total = 0.;      // 真值总电荷（e）
    double q_reco_total = 0.;      // 重建总电荷（e）
    double residual_total = 0.;   // 总残差（e）
    int fallback = 0;            // 1 表示该事例存在稀疏落点回退
};

// 启用观测树必要分支并绑定地址（五层真值、直线参数、中点与总波形）。
inline void bind_total_observation(TTree& observations, TotalObservation& input) {
    observations.SetBranchStatus("*", 0);
    for (const char* name : {"event", "tier_avalanche_ne", "kx", "bx", "ky", "by",
                             "track_mid_x", "track_mid_y", "observed"})
        observations.SetBranchStatus(name, 1);
    observations.SetBranchAddress("event", &input.event);
    observations.SetBranchAddress("tier_avalanche_ne", input.truth);
    observations.SetBranchAddress("kx", &input.kx);
    observations.SetBranchAddress("bx", &input.bx);
    observations.SetBranchAddress("ky", &input.ky);
    observations.SetBranchAddress("by", &input.by);
    observations.SetBranchAddress("track_mid_x", &input.track_mid_x);
    observations.SetBranchAddress("track_mid_y", &input.track_mid_y);
    observations.SetBranchAddress("observed", &input.observed);
}

// 绑定输出 charges 树 10 个分支，顺序与名称保持旧口径。
inline void bind_total_charges(TTree& charges, TotalObservation& input, TotalEvent& output) {
    charges.Branch("event", &input.event);
    charges.Branch("track_mid_x", &input.track_mid_x);
    charges.Branch("track_mid_y", &input.track_mid_y);
    charges.Branch("q_true", output.q_true, "q_true[5]/D");
    charges.Branch("q_reco", output.q_reco, "q_reco[5]/D");
    charges.Branch("q_true_total", &output.q_true_total);
    charges.Branch("q_reco_total", &output.q_reco_total);
    charges.Branch("residual", output.residual, "residual[5]/D");
    charges.Branch("residual_total", &output.residual_total);
    charges.Branch("fallback", &output.fallback);
}

// 将观测树的 28 点 std::vector<double> 总波形复制为 TVectorD（单位电子）。
inline TVectorD build_total_observed(const std::vector<double>& observed) {
    TVectorD observed_vec(kSamples);
    for (int i_sample = 0; i_sample < kSamples; ++i_sample)
        observed_vec(i_sample) = observed[i_sample];
    return observed_vec;
}

// 填真值五层电荷、总电荷与 truthMat（行=entry，列 0..4 层、5 总和，单位 e）。
inline void record_total_truth(const TotalObservation& input, Long64_t entry, TotalEvent& output,
                             TMatrixD& truth_mat) {
    output.q_true_total = 0.;
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        output.q_true[i_layer] = static_cast<double>(input.truth[i_layer]);
        output.q_true_total += output.q_true[i_layer];
        truth_mat(entry, i_layer) = output.q_true[i_layer];
    }
    truth_mat(entry, kLayers) = output.q_true_total;
}

// 填重建五层电荷、残差、总电荷与 recoMat（行=entry，列 0..4 层、5 总和，单位 e）。
inline void record_total_reco(const TVectorD& q, Long64_t entry, TotalEvent& output,
                            TMatrixD& reco_mat) {
    output.q_reco_total = 0.;
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        output.q_reco[i_layer] = q(i_layer);
        output.residual[i_layer] = output.q_reco[i_layer] - output.q_true[i_layer];
        output.q_reco_total += output.q_reco[i_layer];
        reco_mat(entry, i_layer) = output.q_reco[i_layer];
    }
    output.residual_total = output.q_reco_total - output.q_true_total;
    reco_mat(entry, kLayers) = output.q_reco_total;
}

// 用 VwaveOLS（j=1..27 权重 1、j=0 权重 0）经 SimAnalysis::Whiten 求纯 OLS 重建电荷（e）。
inline TVectorD solve_total_ols(const TMatrixD& matrix_a, const TVectorD& observed) {
    TMatrixD v_wave(kSamples, kSamples);
    for (int time = 1; time < kSamples; ++time)
        v_wave(time, time) = 1.;
    return SimAnalysis::Whiten(matrix_a, v_wave).M * observed;
}

// 层内 100 均匀中点路径平均 A(28×5)：逐点折叠落格取 cellA[ix][iy] 第 l 列并平均；
// 任一点稀疏则置 fallback=true；返回 A_track（单位电子响应）。
inline TMatrixD build_seg_a(const TotalCellGrid& grid, const TVectorD& vec_tier_lower,
                          const TVectorD& vec_tier_upper, const TotalObservation& input,
                          bool& is_fallback) {
    is_fallback = false;
    TMatrixD a_seg(kSamples, kLayers);
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        const double z_low = vec_tier_lower(i_layer);
        const double z_high = vec_tier_upper(i_layer);
        const TMatrixD* first_a = nullptr;
        for (int step = 0; step < kSegments; ++step) {
            const double z = z_low + (step + 0.5) / kSegments * (z_high - z_low);
            const double x = input.kx * z + input.bx;
            const double y = input.ky * z + input.by;
            const TotalCellPoint point = locate_total_cell(grid, x, y);
            if (grid.mat_cell_sparse[point.i_x][point.i_y] > 0.5)
                is_fallback = true;
            const TMatrixD& matrix_a = grid.mat_cell_a[point.i_x][point.i_y];
            if (step == 0) {
                first_a = &matrix_a;
                continue;
            }
            for (int i_sample = 0; i_sample < kSamples; ++i_sample)
                a_seg(i_sample, i_layer) += matrix_a(i_sample, i_layer) - (*first_a)(i_sample, i_layer);
        }
        for (int i_sample = 0; i_sample < kSamples; ++i_sample)
            a_seg(i_sample, i_layer) = (*first_a)(i_sample, i_layer) + a_seg(i_sample, i_layer) / kSegments;
    }
    return a_seg;
}

// 层内 100 均匀中点按 z 落子桶，直接取原样响应列平均为 A_track(28×5)；
// 空桶回退 globalAZbin 对应列并置 fallback=true；返回 A_track（单位电子响应）。
inline TMatrixD build_seg_zbin_a(const TotalZbinGrid& grid, const TotalObservation& input,
                              bool& is_fallback) {
    is_fallback = false;
    TMatrixD a_zbin(kSamples, kLayers);
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        const double z_low = grid.vec_tier_lower(i_layer);
        const double z_high = grid.vec_tier_upper(i_layer);
        for (int step = 0; step < kSegments; ++step) {
            const double z = z_low + (step + 0.5) / kSegments * (z_high - z_low);
            const double x = input.kx * z + input.bx;
            const double y = input.ky * z + input.by;
            const TotalCellPoint point = locate_total_cell(grid, x, y);
            const int iz = std::clamp(
                static_cast<int>(std::floor((z - z_low) / (z_high - z_low) * grid.nz_sub)),
                0, grid.nz_sub - 1);
            const int column = i_layer * grid.nz_sub + iz;
            const bool is_sparse = grid.mat_cell_zbin_sparse[point.i_x][point.i_y][column] > 0.5;
            if (is_sparse)
                is_fallback = true;
            const TMatrixD& matrix =
                is_sparse ? grid.mat_global_a_zbin : grid.mat_cell_a_zbin[point.i_x][point.i_y];
            for (int i_sample = 0; i_sample < kSamples; ++i_sample)
                a_zbin(i_sample, i_layer) += matrix(i_sample, column) / kSegments;
        }
    }
    return a_zbin;
}

// 层内 100 均匀中点按 Δt=(z-tierCenter)*dtDz 在 5 ns 样条模板上时移求值并平均为 A_track；
// 稀疏格回退 globalA5ns 并置 fallback=true；返回 A_track（单位电子响应）。
inline TMatrixD build_seg_zcubic_a(const TotalZcubicGrid& grid, const TVectorD& vec_tier_lower,
                                const TVectorD& vec_tier_upper, const TotalObservation& input,
                                bool& is_fallback) {
    is_fallback = false;
    TMatrixD a_cubic(kSamples, kLayers);
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        const double z_low = vec_tier_lower(i_layer);
        const double z_high = vec_tier_upper(i_layer);
        const double center = grid.vec_tier_center(i_layer);
        const double shift_per_z = grid.vec_dt_dz(i_layer);
        for (int step = 0; step < kSegments; ++step) {
            const double z = z_low + (step + 0.5) / kSegments * (z_high - z_low);
            const double x = input.kx * z + input.bx;
            const double y = input.ky * z + input.by;
            const TotalCellPoint point = locate_total_cell(grid, x, y);
            const bool is_sparse = grid.mat_cell_sparse[point.i_x][point.i_y] > 0.5;
            if (is_sparse)
                is_fallback = true;
            const TMatrixD& a = is_sparse ? grid.mat_global_a5ns : grid.mat_cell_a5ns[point.i_x][point.i_y];
            const TMatrixD& second =
                is_sparse ? grid.mat_global_second : grid.mat_cell_second[point.i_x][point.i_y];
            const double delta_t = (z - center) * shift_per_z;
            for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
                const double source = 5. * i_sample - delta_t / kDt5ns;
                double value = 0.;
                if (source >= 0. && source <= kSamples5ns - 1) {
                    const int lower = static_cast<int>(source);
                    if (lower >= kSamples5ns - 1) {
                        value = a(kSamples5ns - 1, i_layer);
                    } else {
                        const double fraction = source - lower;
                        const double remaining = 1. - fraction;
                        const double m_lower = second(lower, i_layer);
                        const double m_upper = second(lower + 1, i_layer);
                        value = m_lower * remaining * remaining * remaining / 6. +
                                m_upper * fraction * fraction * fraction / 6. +
                                (a(lower, i_layer) - m_lower / 6.) * remaining +
                                (a(lower + 1, i_layer) - m_upper / 6.) * fraction;
                    }
                }
                a_cubic(i_sample, i_layer) += value / kSegments;
            }
        }
    }
    return a_cubic;
}

// 写出方法元数据初始块（solve_status=failed 供中断识别）。
inline void begin_total_method_data(TDirectory* data, const char* method_name,
                                 const char* prepared_file, const char* response_file,
                                 const char* definition) {
    data->cd();
    TNamed("solve_status", "failed").Write();
    TNamed("method_name", method_name).Write();
    TNamed("prepared_file", prepared_file).Write();
    TNamed("response_file", response_file).Write();
    TNamed("definition", definition).Write();
}

// 写出 charges 树与 6 行 summary（5 层 + layer=-1 总电荷，Bias/Std/RMSE 单位 e）。
inline void write_total_charges_and_summary(TDirectory* data, TTree& charges,
                                        const TMatrixD& reco_mat, const TMatrixD& truth_mat,
                                        Long64_t count, int method_id, int fallback_count,
                                        const char* summary_title) {
    data->cd();
    charges.Write();
    data->cd();
    TTree summary("summary", summary_title);
    int method = method_id;
    int i_layer = 0;
    int summary_count = 0;
    int summary_fallback = 0;
    double bias = 0.;
    double standard_deviation = 0.;
    double rmse = 0.;
    summary.Branch("method", &method);
    summary.Branch("layer", &i_layer);
    summary.Branch("count", &summary_count);
    summary.Branch("bias", &bias);
    summary.Branch("std", &standard_deviation);
    summary.Branch("rmse", &rmse);
    summary.Branch("fallback_count", &summary_fallback);
    double biases[kLayers + 1]{};
    double standard_deviations[kLayers + 1]{};
    double rmses[kLayers + 1]{};
    if (count >= 2) {
        const auto stats = SimAnalysis::SummarizeErrors(reco_mat, truth_mat);
        for (int i_group = 0; i_group <= kLayers; ++i_group) {
            biases[i_group] = stats.bias(i_group);
            standard_deviations[i_group] = stats.stddev(i_group);
            rmses[i_group] = stats.rmse(i_group);
        }
    } else if (count == 1) {
        for (int i_group = 0; i_group <= kLayers; ++i_group) {
            biases[i_group] = reco_mat(0, i_group) - truth_mat(0, i_group);
            standard_deviations[i_group] = 0.;
            rmses[i_group] = std::abs(biases[i_group]);
        }
    }
    for (int i_group = 0; i_group <= kLayers; ++i_group) {
        i_layer = i_group < kLayers ? i_group : -1;
        summary_count = static_cast<int>(count);
        bias = biases[i_group];
        standard_deviation = standard_deviations[i_group];
        rmse = rmses[i_group];
        summary_fallback = fallback_count;
        summary.Fill();
    }
    summary.Write();
}

// 检查写错误后置 solve_status=success。
inline bool finish_total_output(TFile& output, TDirectory* data, const char* output_file) {
    data->cd();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存径迹重建输出：" << output_file << '\n';
        return false;
    }
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
    return true;
}
}  // namespace TrackTotalOls

#endif
