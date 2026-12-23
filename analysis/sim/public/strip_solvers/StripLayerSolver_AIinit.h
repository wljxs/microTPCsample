#ifndef TRACK1_STRIP_SEG_STRIP_LAYER_SOLVER_AIINIT_H
#define TRACK1_STRIP_SEG_STRIP_LAYER_SOLVER_AIINIT_H

#include "../MatrixUtils.h"
#include "StripLayerTemplate_AIinit.h"
#include "StripSubZTemplate_AIinit.h"
#include "../../track/strip_reco/data/xy_pos_seg/TrackLineFit_AIinit.h"

#include <TMatrixD.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>

namespace Track1StripSeg {
constexpr int kNLayers = 5;
constexpr int kNSamples = 28;
constexpr int kSignalSamples = 27;
constexpr double kZRef = 2.5;
constexpr double kDuHalf = 0.40;
constexpr int kPathSamples = 20;
constexpr double kPositionDenominator = 1e-12;

// 单个方向的五层重建结果：pos 为层位置（mm，无效为 NaN），charge 为层电荷（e）。
struct LayerRecoResult {
    double pos[kNLayers];
    double charge[kNLayers];
};

// 非 z 细分路径求解使用层模板；子 z 桶路径求解使用子 z 模板并传入当前 z。
inline TVectorD eval_segment_template25ns(const StripLayerTemplate& table, double du, double v,
                                        int i_layer, double) {
    return eval_layer_template25ns(table, du, v, i_layer);
}

inline TVectorD eval_segment_template25ns(const StripSubZTemplate& table, double du, double v,
                                        int i_layer, double z) {
    return eval_sub_z_template25ns(table, du, v, i_layer, z);
}

// global_nnls：每条非零波形条用 27×5 全局模板解五层非负电荷；
// 层位置为条中心 (strip+0.5)*pitch 按 max(q,0) 的质心，无效层写 NaN。
inline LayerRecoResult SolveGlobalNNLS(const double wave[][kNSamples], int n_strips,
                                       double pitch, const TMatrixD& mat_global_a27) {
    LayerRecoResult result{};
    double layer_denominator[kNLayers]{};
    double layer_numerator[kNLayers]{};
    for (int i_strip = 0; i_strip < n_strips; ++i_strip) {
        bool is_nonzero = false;
        for (int i_sample = 0; i_sample < kNSamples; ++i_sample) {
            if (wave[i_strip][i_sample] != 0.)
                is_nonzero = true;
        }
        if (!is_nonzero)
            continue;
        TVectorD wave27(kSignalSamples);
        for (int i_sample = 1; i_sample < kNSamples; ++i_sample)
            wave27(i_sample - 1) = wave[i_strip][i_sample];
        const auto nnls = SimAnalysis::SolveNNLSLawHanson(wave27, mat_global_a27);
        const TVectorD& strip_charge = nnls.first;
        const double center = (i_strip + 0.5) * pitch;
        for (int i_layer = 0; i_layer < kNLayers; ++i_layer) {
            const double q = strip_charge(i_layer);
            result.charge[i_layer] += q;
            const double weight = std::max(0., q);
            layer_denominator[i_layer] += weight;
            layer_numerator[i_layer] += weight * center;
        }
    }
    const double nan = QuietNaN();
    for (int i_layer = 0; i_layer < kNLayers; ++i_layer) {
        result.pos[i_layer] = layer_denominator[i_layer] > kPositionDenominator
                                ? layer_numerator[i_layer] / layer_denominator[i_layer]
                                : nan;
    }
    return result;
}

// 路径平均 NNLS：沿每层 20 个 z 中点，对条模板按 f_A=1-|Δu|/0.40 加权平均后解 NNLS；
// 层电荷累加 q，层位置为条中心按 max(q,0) 的质心；未活跃层位置 NaN、电荷 0。
template <typename Table>
inline LayerRecoResult solve_path_segment_nnls(const Table& table, const TrackLine& u_line,
                                            const TrackLine& v_line,
                                            const double wave[][kNSamples], int n_strips,
                                            double pitch) {
    LayerRecoResult result{};
    const double intercept_u = u_line.mid - u_line.slope * kZRef;
    const double intercept_v = v_line.mid - v_line.slope * kZRef;
    double layer_denominator[kNLayers]{};
    double layer_numerator[kNLayers]{};
    for (int i_strip = 0; i_strip < n_strips; ++i_strip) {
        bool is_nonzero = false;
        for (int i_sample = 0; i_sample < kNSamples; ++i_sample) {
            if (wave[i_strip][i_sample] != 0.)
                is_nonzero = true;
        }
        if (!is_nonzero)
            continue;
        const double center = (i_strip + 0.5) * pitch;
        double column[kNLayers][kSignalSamples]{};
        double weight_sum[kNLayers]{};
        for (int i_layer = 0; i_layer < kNLayers; ++i_layer) {
            for (int i_sample = 0; i_sample < kPathSamples; ++i_sample) {
                const double z = table.vec_tier_lower[i_layer] +
                                 (i_sample + 0.5) *
                                     (table.vec_tier_upper[i_layer] - table.vec_tier_lower[i_layer]) /
                                     kPathSamples;
                const double sub_u = u_line.slope * z + intercept_u;
                const double v = v_line.slope * z + intercept_v;
                const double delta_u = sub_u - center;
                if (!(std::abs(delta_u) < kDuHalf))
                    continue;
                const double f_a = 1. - std::abs(delta_u) / kDuHalf;
                weight_sum[i_layer] += f_a;
                const TVectorD unit = eval_segment_template25ns(table, delta_u, v, i_layer, z);
                for (int i_sample = 0; i_sample < kSignalSamples; ++i_sample)
                    column[i_layer][i_sample] += f_a * unit(i_sample);
            }
            if (weight_sum[i_layer] > 0.) {
                for (int i_sample = 0; i_sample < kSignalSamples; ++i_sample)
                    column[i_layer][i_sample] /= weight_sum[i_layer];
            }
        }
        int active_layers[kNLayers]{};
        int active_count = 0;
        for (int i_layer = 0; i_layer < kNLayers; ++i_layer) {
            if (weight_sum[i_layer] > 0.)
                active_layers[active_count++] = i_layer;
        }
        if (active_count == 0)
            continue;
        TMatrixD matrix_a(kSignalSamples, active_count);
        for (int idx = 0; idx < active_count; ++idx) {
            const int i_layer = active_layers[idx];
            for (int i_sample = 0; i_sample < kSignalSamples; ++i_sample)
                matrix_a(i_sample, idx) = column[i_layer][i_sample];
        }
        TVectorD wave27(kSignalSamples);
        for (int i_sample = 1; i_sample < kNSamples; ++i_sample)
            wave27(i_sample - 1) = wave[i_strip][i_sample];
        const auto nnls = SimAnalysis::SolveNNLSLawHanson(wave27, matrix_a);
        const TVectorD& strip_charge = nnls.first;
        for (int idx = 0; idx < active_count; ++idx) {
            const int i_layer = active_layers[idx];
            const double q = strip_charge(idx);
            result.charge[i_layer] += q;
            const double weight = std::max(0., q);
            layer_denominator[i_layer] += weight;
            layer_numerator[i_layer] += weight * center;
        }
    }
    const double nan = QuietNaN();
    for (int i_layer = 0; i_layer < kNLayers; ++i_layer) {
        result.pos[i_layer] = layer_denominator[i_layer] > kPositionDenominator
                                ? layer_numerator[i_layer] / layer_denominator[i_layer]
                                : nan;
    }
    return result;
}

// 非 z 细分层模板路径平均 NNLS（层界取模板全精度值）。
inline LayerRecoResult solve_layer_segment_nnls(const StripLayerTemplate& table,
                                             const TrackLine& u_line, const TrackLine& v_line,
                                             const double wave[][kNSamples], int n_strips,
                                             double pitch) {
    return solve_path_segment_nnls(table, u_line, v_line, wave, n_strips, pitch);
}

// 子 z 桶模板路径平均 NNLS（层界与子桶列取模板 8 位圆整界与 layer*10+iz）。
inline LayerRecoResult solve_sub_z_segment_nnls(const StripSubZTemplate& table,
                                            const TrackLine& u_line, const TrackLine& v_line,
                                            const double wave[][kNSamples], int n_strips,
                                            double pitch) {
    return solve_path_segment_nnls(table, u_line, v_line, wave, n_strips, pitch);
}

// 零真值盲迭代：global NNLS 得初值，再沿当前直线两方向 Gauss-Seidel 做路径平均 NNLS，
// 阻尼 0.5 更新直线，最多 10 轮；候选均有效且 max(|Δmid|)<0.0005、
// max(|Δk|)*2.5<0.0005 判收敛；初值无效时返回 NaN/零结果与 converged=false，
// 否则最终直线再解路径输出层结果与 track 中点。
struct IterativePathResult {
    LayerRecoResult result[2];
    double track_mid[2];
    bool is_converged;
};

template <typename Table>
inline IterativePathResult solve_iterative_path_nnls(
    const Table tables[2], const TMatrixD mat_global_a27[2], const double layer_z[kNLayers],
    const double x_wave[][kNSamples], const double y_wave[][kNSamples], int n_strips,
    double pitch) {
    const int max_rounds = 10;
    const double damping = 0.5;
    const double step_threshold = 0.0005;
    const double nan = QuietNaN();
    IterativePathResult output{};
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        for (int i_layer = 0; i_layer < kNLayers; ++i_layer) {
            output.result[i_dir].pos[i_layer] = nan;
            output.result[i_dir].charge[i_layer] = 0.;
        }
        output.track_mid[i_dir] = nan;
    }
    TrackLine current[2] = {TrackLine{nan, 0., false}, TrackLine{nan, 0., false}};
    bool is_line_valid = true;
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        const double (*wave)[kNSamples] = i_dir == 0 ? x_wave : y_wave;
        const LayerRecoResult initial =
            SolveGlobalNNLS(wave, n_strips, pitch, mat_global_a27[i_dir]);
        const TrackLine fit = FitTrackLine(layer_z, initial.pos, initial.charge, kZRef);
        if (!fit.valid)
            is_line_valid = false;
        current[i_dir] = TrackLine{fit.mid, fit.slope, fit.valid};
    }
    output.is_converged = false;
    if (!is_line_valid)
        return output;
    for (int round = 0; round < max_rounds; ++round) {
        bool are_candidates_valid = true;
        double max_step_mid = 0.;
        double max_step_slope = 0.;
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            const double (*wave)[kNSamples] = i_dir == 0 ? x_wave : y_wave;
            const TrackLine u_line = current[i_dir];
            const TrackLine v_line = current[1 - i_dir];
            const LayerRecoResult candidate_result = solve_path_segment_nnls(
                tables[i_dir], u_line, v_line, wave, n_strips, pitch);
            const TrackLine candidate =
                FitTrackLine(layer_z, candidate_result.pos, candidate_result.charge, kZRef);
            if (!candidate.valid) {
                are_candidates_valid = false;
                continue;
            }
            const double delta_mid = damping * (candidate.mid - current[i_dir].mid);
            const double delta_slope =
                damping * (candidate.slope - current[i_dir].slope);
            current[i_dir].mid += delta_mid;
            current[i_dir].slope += delta_slope;
            max_step_mid = std::max(max_step_mid, std::abs(delta_mid));
            max_step_slope = std::max(max_step_slope, std::abs(delta_slope));
        }
        if (are_candidates_valid && max_step_mid < step_threshold &&
            max_step_slope * kZRef < step_threshold) {
            output.is_converged = true;
            break;
        }
    }
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        const double (*wave)[kNSamples] = i_dir == 0 ? x_wave : y_wave;
        const TrackLine u_line = current[i_dir];
        const TrackLine v_line = current[1 - i_dir];
        output.result[i_dir] =
            solve_path_segment_nnls(tables[i_dir], u_line, v_line, wave, n_strips, pitch);
    }
    output.track_mid[0] = current[0].mid;
    output.track_mid[1] = current[1].mid;
    return output;
}
}  // namespace Track1StripSeg

#endif
