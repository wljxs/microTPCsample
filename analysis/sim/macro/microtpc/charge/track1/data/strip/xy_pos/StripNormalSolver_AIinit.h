#ifndef TRACK1_STRIP_OLS_STRIP_NORMAL_SOLVER_AIINIT_H
#define TRACK1_STRIP_OLS_STRIP_NORMAL_SOLVER_AIINIT_H

#include "StripNormalTemplate_AIinit.h"
#include "../../../../../../../pubilc/MatrixUtils.h"
#include <TDecompSVD.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <utility>
#include <vector>

namespace Track1StripOls {
constexpr int kMaxStrips = 32;
constexpr double kPositionDenominator = 1e-12;
constexpr double kDampingAlpha = 0.5;
constexpr double kStopThresholdMm = 0.0005;
constexpr int kMaxIterations = 10;

inline double QuietNaN() {
    return std::numeric_limits<double>::quiet_NaN();
}

// 单方向条级重建结果：层位置（mm）、层电荷（e）与条级五层总电荷质心 track（mm）。
struct NormalTrackReco {
    double layer_pos[kNLayers]{};      // 层位置（mm；无效层为 quiet_NaN）
    double layer_charge[kNLayers]{};   // 层电荷（e；无参与条时为 0）
    double track = 0.;                // 条级总电荷质心 track（mm；无效为 quiet_NaN）
    bool is_track_valid = false;          // track 分母 >1e-12 的有效标记
};

// 双方向盲迭代结果：result[0]=X、result[1]=Y；unconverged 为停止最后一步是否未达阈值。
struct NormalIterReco {
    NormalTrackReco result[2];        // X/Y 单方向重建结果（位置 mm、电荷 e）
    bool is_unconverged = false;         // 最后一步 max(step_X,step_Y)>=0.0005 mm
};

// 单方向参与条累加器：累计层电荷、层位置与条总电荷质心的 clipped 权重和。
struct NormalAccumulator {
    double layer_charge[kNLayers]{};       // 层电荷和（e）
    double layer_denominator[kNLayers]{};  // 层位置权重和（e）
    double layer_numerator[kNLayers]{};    // 层位置权重乘条中心（e*mm）
    double track_denominator = 0.;         // track 权重和（e）
    double track_numerator = 0.;           // track 权重乘条中心（e*mm）

    // 累加单条五层电荷 q_s(l)：层与条总电荷按 max(.,0) 加权条中心（mm）。
    void add_strip(const TVectorD& strip_charge, double center_mm) {
        for (int i_layer = 0; i_layer < kNLayers; ++i_layer) {
            const double q = strip_charge(i_layer);
            layer_charge[i_layer] += q;
            const double weight = std::max(0., q);
            layer_denominator[i_layer] += weight;
            layer_numerator[i_layer] += weight * center_mm;
        }
        double strip_total = 0.;
        for (int i_layer = 0; i_layer < kNLayers; ++i_layer)
            strip_total += strip_charge(i_layer);
        const double strip_weight = std::max(strip_total, 0.);
        track_denominator += strip_weight;
        track_numerator += strip_weight * center_mm;
    }

    // 收盘得单方向结果：分母 >1e-12 才计算质心，其余位置写 NaN。
    NormalTrackReco finish() const {
        NormalTrackReco result;
        for (int i_layer = 0; i_layer < kNLayers; ++i_layer) {
            result.layer_pos[i_layer] = QuietNaN();
            result.layer_charge[i_layer] = layer_charge[i_layer];
            if (layer_denominator[i_layer] > kPositionDenominator)
                result.layer_pos[i_layer] = layer_numerator[i_layer] / layer_denominator[i_layer];
        }
        result.track = QuietNaN();
        result.is_track_valid = track_denominator > kPositionDenominator;
        if (result.is_track_valid)
            result.track = track_numerator / track_denominator;
        return result;
    }
};

// 全 NaN/零电荷的默认单方向结果，用于初值无效或重建失败时输出。
inline NormalTrackReco empty_normal_track_reco() {
    NormalTrackReco result;
    for (int i_layer = 0; i_layer < kNLayers; ++i_layer) {
        result.layer_pos[i_layer] = QuietNaN();
        result.layer_charge[i_layer] = 0.;
    }
    result.track = QuietNaN();
    result.is_track_valid = false;
    return result;
}

// 检查 28 点波形是否存在非零采样；global 方法仅对非零条求解。
inline bool is_nonzero_wave(const double wave[kNSamples]) {
    for (int i_sample = 0; i_sample < kNSamples; ++i_sample) {
        if (wave[i_sample] != 0.)
            return true;
    }
    return false;
}

// 取 j=1..27 波形并对 M(5×27) 做 OLS 乘法，返回五层电荷（e）。
inline TVectorD solve_normal_ols_strip(const TMatrixD& matrix_m, const double wave[kNSamples]) {
    TVectorD wave27(kSignalSamples);
    for (int i_sample = 1; i_sample < kNSamples; ++i_sample)
        wave27(i_sample - 1) = wave[i_sample];
    return matrix_m * wave27;
}

// 取 j=1..27 波形并用 NNLS 解 A(27×5) 五层非负电荷，返回五层电荷（e）。
inline TVectorD solve_normal_nnls_strip(const TMatrixD& mat_matrix_a27, const double wave[kNSamples]) {
    TVectorD wave27(kSignalSamples);
    for (int i_sample = 1; i_sample < kNSamples; ++i_sample)
        wave27(i_sample - 1) = wave[i_sample];
    return SimAnalysis::SolveNNLSLawHanson(wave27, mat_matrix_a27).first;
}

// 对插值 A(27×5) 用 TDecompSVD 解无权最小二乘；返回 (求解是否成功, 五层电荷 e)。
inline std::pair<bool, TVectorD> solve_normal_interp_ols_strip(const TMatrixD& mat_matrix_a27,
                                                           const double wave[kNSamples]) {
    TVectorD wave27(kSignalSamples);
    for (int i_sample = 1; i_sample < kNSamples; ++i_sample)
        wave27(i_sample - 1) = wave[i_sample];
    TDecompSVD decomposition(mat_matrix_a27);
    TVectorD strip_charge(kNLayers);
    Bool_t is_solve_ok = false;
    if (decomposition.Decompose()) {
        TVectorD solution = decomposition.Solve(wave27, is_solve_ok);
        if (is_solve_ok)
            strip_charge = solution;
    }
    return {is_solve_ok, strip_charge};
}

// 真值选条：返回 |u-u_s|<duHalf 的全部条号 s（升序），不补最近条。
inline std::vector<int> select_truth_strips(double u_mm, int n_strips, double pitch_mm,
                                          double du_half_mm) {
    std::vector<int> strips;
    for (int i_strip = 0; i_strip < n_strips; ++i_strip) {
        const double center = (i_strip + 0.5) * pitch_mm;
        if (std::abs(u_mm - center) < du_half_mm)
            strips.push_back(i_strip);
    }
    return strips;
}

// 盲迭代选条：优先 |u-u_s|<duHalf 的全部条，空集时取距 u 最近单条。
inline std::vector<int> select_iter_strips(double u_mm, int n_strips, double pitch_mm,
                                         double du_half_mm) {
    std::vector<int> strips = select_truth_strips(u_mm, n_strips, pitch_mm, du_half_mm);
    if (strips.empty()) {
        int nearest = 0;
        double best_distance = std::abs(u_mm - 0.5 * pitch_mm);
        for (int i_strip = 1; i_strip < n_strips; ++i_strip) {
            const double distance = std::abs(u_mm - (i_strip + 0.5) * pitch_mm);
            if (distance < best_distance) {
                best_distance = distance;
                nearest = i_strip;
            }
        }
        strips.push_back(nearest);
    }
    return strips;
}

// global OLS：每条非零波形条用全局 M(5×27) 解五层电荷并累加层/track 质心。
inline NormalTrackReco solve_global_ols(const TMatrixD& mat_global_m,
                                      const double (*wave)[kNSamples], int n_strips,
                                      double pitch_mm) {
    NormalAccumulator accumulator;
    for (int i_strip = 0; i_strip < n_strips; ++i_strip) {
        if (!is_nonzero_wave(wave[i_strip]))
            continue;
        const TVectorD strip_charge = solve_normal_ols_strip(mat_global_m, wave[i_strip]);
        accumulator.add_strip(strip_charge, (i_strip + 0.5) * pitch_mm);
    }
    return accumulator.finish();
}

// global NNLS：每条非零波形条用全局 A(27×5) 解五层非负电荷并累加层/track 质心。
inline NormalTrackReco solve_global_nnls(const TMatrixD& mat_global_a27,
                                       const double (*wave)[kNSamples], int n_strips,
                                       double pitch_mm) {
    NormalAccumulator accumulator;
    for (int i_strip = 0; i_strip < n_strips; ++i_strip) {
        if (!is_nonzero_wave(wave[i_strip]))
            continue;
        const TVectorD strip_charge = solve_normal_nnls_strip(mat_global_a27, wave[i_strip]);
        accumulator.add_strip(strip_charge, (i_strip + 0.5) * pitch_mm);
    }
    return accumulator.finish();
}

// 硬格 OLS：对给定条按 u/v（mm）折叠查 cellM[iu][iv](5×27) 解电荷并累加。
inline NormalTrackReco solve_hard_cell_ols(const StripNormalTemplate& grid,
                                        const std::vector<int>& strips, double u_mm, double v_mm,
                                        const double (*wave)[kNSamples], double pitch_mm) {
    const int iv = normal_fold_v_index(grid, v_mm);
    NormalAccumulator accumulator;
    for (int i_strip : strips) {
        const double center = (i_strip + 0.5) * pitch_mm;
        const int iu = normal_du_cell_index(grid, u_mm - center);
        const TVectorD strip_charge = solve_normal_ols_strip(grid.mat_cell_m[iu][iv], wave[i_strip]);
        accumulator.add_strip(strip_charge, center);
    }
    return accumulator.finish();
}

// 硬格 NNLS：对给定条按 u/v（mm）折叠查 cellA[iu][iv](27×5) 解非负电荷并累加。
inline NormalTrackReco solve_hard_cell_nnls(const StripNormalTemplate& grid,
                                         const std::vector<int>& strips, double u_mm, double v_mm,
                                         const double (*wave)[kNSamples], double pitch_mm) {
    const int iv = normal_fold_v_index(grid, v_mm);
    NormalAccumulator accumulator;
    for (int i_strip : strips) {
        const double center = (i_strip + 0.5) * pitch_mm;
        const int iu = normal_du_cell_index(grid, u_mm - center);
        const TVectorD strip_charge = solve_normal_nnls_strip(grid.mat_cell_a[iu][iv], wave[i_strip]);
        accumulator.add_strip(strip_charge, center);
    }
    return accumulator.finish();
}

// 插值 OLS：对给定条用 EvalInterpA25ns 的 A_interp 做 TDecompSVD 无权最小二乘。
inline NormalTrackReco solve_interp_ols(const StripNormalTemplate& grid,
                                      const std::vector<int>& strips, double u_mm, double v_mm,
                                      const double (*wave)[kNSamples], double pitch_mm) {
    NormalAccumulator accumulator;
    for (int i_strip : strips) {
        const double center = (i_strip + 0.5) * pitch_mm;
        const TMatrixD matrix_a = eval_interp_a25ns(grid, u_mm - center, v_mm);
        const std::pair<bool, TVectorD> solved = solve_normal_interp_ols_strip(matrix_a, wave[i_strip]);
        if (!solved.first)
            continue;
        accumulator.add_strip(solved.second, center);
    }
    return accumulator.finish();
}

// 插值 NNLS：对给定条用 EvalInterpA25ns 的 A_interp 解五层非负电荷并累加。
inline NormalTrackReco solve_interp_nnls(const StripNormalTemplate& grid,
                                       const std::vector<int>& strips, double u_mm, double v_mm,
                                       const double (*wave)[kNSamples], double pitch_mm) {
    NormalAccumulator accumulator;
    for (int i_strip : strips) {
        const double center = (i_strip + 0.5) * pitch_mm;
        const TMatrixD matrix_a = eval_interp_a25ns(grid, u_mm - center, v_mm);
        const TVectorD strip_charge = solve_normal_nnls_strip(matrix_a, wave[i_strip]);
        accumulator.add_strip(strip_charge, center);
    }
    return accumulator.finish();
}

// 盲迭代主循环：global 初值有效时按阻尼 alpha=0.5 更新双方向估计，
// max(step_X,step_Y)<0.0005 mm 或满 10 次后在最终估计处求解输出；初值无效返回空结果。
template <typename InitialSolve, typename StepSolve>
inline NormalIterReco run_normal_damping_iteration(const double (*x_wave)[kNSamples],
                                                const double (*y_wave)[kNSamples],
                                                InitialSolve is_solve_initial,
                                                StepSolve is_solve_step) {
    NormalIterReco output;
    output.result[0] = empty_normal_track_reco();
    output.result[1] = empty_normal_track_reco();
    output.is_unconverged = false;
    double estimate[2] = {0., 0.};
    bool is_estimate_valid[2] = {false, false};
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        const double (*wave)[kNSamples] = i_dir == 0 ? x_wave : y_wave;
        const NormalTrackReco initial = is_solve_initial(i_dir, wave);
        if (initial.is_track_valid) {
            is_estimate_valid[i_dir] = true;
            estimate[i_dir] = initial.track;
        }
    }
    if (!is_estimate_valid[0] || !is_estimate_valid[1])
        return output;
    int iteration_used = 0;
    double iteration_delta[2] = {0., 0.};
    bool is_final_solve = false;
    while (true) {
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            const double (*wave)[kNSamples] = i_dir == 0 ? x_wave : y_wave;
            const double u_estimate = i_dir == 0 ? estimate[0] : estimate[1];
            const double v_estimate = i_dir == 0 ? estimate[1] : estimate[0];
            output.result[i_dir] = is_solve_step(i_dir, u_estimate, v_estimate, wave);
        }
        if (is_final_solve)
            break;
        double step[2] = {0., 0.};
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            if (!output.result[i_dir].is_track_valid)
                continue;
            const double next_estimate = kDampingAlpha * estimate[i_dir] +
                                        (1. - kDampingAlpha) * output.result[i_dir].track;
            step[i_dir] = std::abs(next_estimate - estimate[i_dir]);
            estimate[i_dir] = next_estimate;
        }
        iteration_delta[0] = step[0];
        iteration_delta[1] = step[1];
        ++iteration_used;
        if (std::max(step[0], step[1]) < kStopThresholdMm ||
            iteration_used >= kMaxIterations) {
            is_final_solve = true;
        }
    }
    if (std::max(iteration_delta[0], iteration_delta[1]) >= kStopThresholdMm)
        output.is_unconverged = true;
    return output;
}

// 硬格 OLS 盲迭代：global M 初值 + 每次按估计位置选条查 cellM[iu][iv]。
inline NormalIterReco solve_iter_hard_cell_ols(const TMatrixD* mat_global_m,
                                           const StripNormalTemplate* grids,
                                           const double (*x_wave)[kNSamples],
                                           const double (*y_wave)[kNSamples], int n_strips,
                                           double pitch_mm) {
    const auto is_solve_initial = [&](int i_dir, const double (*wave)[kNSamples]) {
        return solve_global_ols(mat_global_m[i_dir], wave, n_strips, pitch_mm);
    };
    const auto is_solve_step = [&](int i_dir, double u_estimate, double v_estimate,
                               const double (*wave)[kNSamples]) {
        const StripNormalTemplate& grid = grids[i_dir];
        const std::vector<int> strips =
            select_iter_strips(u_estimate, n_strips, pitch_mm, normal_du_half_mm(grid));
        return solve_hard_cell_ols(grid, strips, u_estimate, v_estimate, wave, pitch_mm);
    };
    return run_normal_damping_iteration(x_wave, y_wave, is_solve_initial, is_solve_step);
}

// 硬格 NNLS 盲迭代：global A 初值 + 每次按估计位置选条查 cellA[iu][iv]。
inline NormalIterReco solve_iter_hard_cell_nnls(const TMatrixD* mat_global_a27,
                                            const StripNormalTemplate* grids,
                                            const double (*x_wave)[kNSamples],
                                            const double (*y_wave)[kNSamples], int n_strips,
                                            double pitch_mm) {
    const auto is_solve_initial = [&](int i_dir, const double (*wave)[kNSamples]) {
        return solve_global_nnls(mat_global_a27[i_dir], wave, n_strips, pitch_mm);
    };
    const auto is_solve_step = [&](int i_dir, double u_estimate, double v_estimate,
                               const double (*wave)[kNSamples]) {
        const StripNormalTemplate& grid = grids[i_dir];
        const std::vector<int> strips =
            select_iter_strips(u_estimate, n_strips, pitch_mm, normal_du_half_mm(grid));
        return solve_hard_cell_nnls(grid, strips, u_estimate, v_estimate, wave, pitch_mm);
    };
    return run_normal_damping_iteration(x_wave, y_wave, is_solve_initial, is_solve_step);
}

// 插值 OLS 盲迭代：global M 初值 + 每次按估计位置选条做 Δu 线性插值 A SVD 求解。
inline NormalIterReco solve_iter_interp_ols(const TMatrixD* mat_global_m,
                                         const StripNormalTemplate* grids,
                                         const double (*x_wave)[kNSamples],
                                         const double (*y_wave)[kNSamples], int n_strips,
                                         double pitch_mm) {
    const auto is_solve_initial = [&](int i_dir, const double (*wave)[kNSamples]) {
        return solve_global_ols(mat_global_m[i_dir], wave, n_strips, pitch_mm);
    };
    const auto is_solve_step = [&](int i_dir, double u_estimate, double v_estimate,
                               const double (*wave)[kNSamples]) {
        const StripNormalTemplate& grid = grids[i_dir];
        const std::vector<int> strips =
            select_iter_strips(u_estimate, n_strips, pitch_mm, normal_du_half_mm(grid));
        return solve_interp_ols(grid, strips, u_estimate, v_estimate, wave, pitch_mm);
    };
    return run_normal_damping_iteration(x_wave, y_wave, is_solve_initial, is_solve_step);
}

// 插值 NNLS 盲迭代：global A 初值 + 每次按估计位置选条做 Δu 线性插值 A NNLS 求解。
inline NormalIterReco solve_iter_interp_nnls(const TMatrixD* mat_global_a27,
                                          const StripNormalTemplate* grids,
                                          const double (*x_wave)[kNSamples],
                                          const double (*y_wave)[kNSamples], int n_strips,
                                          double pitch_mm) {
    const auto is_solve_initial = [&](int i_dir, const double (*wave)[kNSamples]) {
        return solve_global_nnls(mat_global_a27[i_dir], wave, n_strips, pitch_mm);
    };
    const auto is_solve_step = [&](int i_dir, double u_estimate, double v_estimate,
                               const double (*wave)[kNSamples]) {
        const StripNormalTemplate& grid = grids[i_dir];
        const std::vector<int> strips =
            select_iter_strips(u_estimate, n_strips, pitch_mm, normal_du_half_mm(grid));
        return solve_interp_nnls(grid, strips, u_estimate, v_estimate, wave, pitch_mm);
    };
    return run_normal_damping_iteration(x_wave, y_wave, is_solve_initial, is_solve_step);
}

// 仅启用并绑定 event、x_wave/y_wave（不读取真值分支）。
inline void bind_normal_wave_inputs(TTree& events, int& event, double (*x_wave)[kNSamples],
                                 double (*y_wave)[kNSamples]) {
    events.SetBranchStatus("*", 0);
    for (const char* name : {"event", "x_wave", "y_wave"})
        events.SetBranchStatus(name, 1);
    events.SetBranchAddress("event", &event);
    events.SetBranchAddress("x_wave", &x_wave[0][0]);
    events.SetBranchAddress("y_wave", &y_wave[0][0]);
}

// 在已禁用全分支后启用并绑定真值 track_x0/track_y0。
inline void bind_normal_truth_inputs(TTree& events, double& track_x0, double& track_y0) {
    for (const char* name : {"track_x0", "track_y0"})
        events.SetBranchStatus(name, 1);
    events.SetBranchAddress("track_x0", &track_x0);
    events.SetBranchAddress("track_y0", &track_y0);
}

// 写出 7 Branch 核心事件树：event、x/y_layer_mm[5]、x/y_charge_layer[5]、x/y_track_mm。
inline void bind_normal_event_branches(TTree& events, int& event, NormalTrackReco reco[2]) {
    events.Branch("event", &event);
    events.Branch("x_layer_mm", reco[0].layer_pos, "x_layer_mm[5]/D");
    events.Branch("y_layer_mm", reco[1].layer_pos, "y_layer_mm[5]/D");
    events.Branch("x_charge_layer", reco[0].layer_charge, "x_charge_layer[5]/D");
    events.Branch("y_charge_layer", reco[1].layer_charge, "y_charge_layer[5]/D");
    events.Branch("x_track_mm", &reco[0].track);
    events.Branch("y_track_mm", &reco[1].track);
}

// 写出解电荷方法的初始元数据（solve_status=failed、method_name、prepared_file、
// template_file 与 definition）。
inline void begin_normal_charge_method_data(TDirectory* data, const char* method_name,
                                        const char* prepared_file, const char* template_file,
                                        const char* definition) {
    data->cd();
    TNamed("solve_status", "failed").Write();
    TNamed("method_name", method_name).Write();
    TNamed("prepared_file", prepared_file).Write();
    TNamed("template_file", template_file).Write();
    TNamed("definition", definition).Write();
    data->cd();
}

// 检查写出错误并写 success；日志沿用方法名（失败返回 false）。
inline bool finish_normal_output(TFile& output, TDirectory* data, const char* method_name,
                               const char* output_file) {
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存 " << method_name << " 输出：" << output_file << '\n';
        return false;
    }
    data->cd();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
    return true;
}

// 写非迭代方法的 count/has_layers=1/has_charge=1 与 success。
inline bool write_normal_method_tail(TFile& output, TDirectory* data, const char* method_name,
                                  const char* output_file, Long64_t count) {
    data->cd();
    TParameter<Long64_t>("count", count).Write();
    TParameter<int>("has_layers", 1).Write();
    TParameter<int>("has_charge", 1).Write();
    return finish_normal_output(output, data, method_name, output_file);
}

// 写盲迭代方法的 count/has_layers=1/has_charge=1/iter_unconverged_count 与 success。
inline bool write_normal_iter_tail(TFile& output, TDirectory* data, const char* method_name,
                                const char* output_file, Long64_t count,
                                Long64_t iter_unconverged_count) {
    data->cd();
    TParameter<Long64_t>("count", count).Write();
    TParameter<int>("has_layers", 1).Write();
    TParameter<int>("has_charge", 1).Write();
    TParameter<Long64_t>("iter_unconverged_count", iter_unconverged_count).Write();
    return finish_normal_output(output, data, method_name, output_file);
}
}  // namespace Track1StripOls

#endif
