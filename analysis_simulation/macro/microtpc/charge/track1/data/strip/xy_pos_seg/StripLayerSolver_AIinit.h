#ifndef TRACK1_STRIP_SEG_STRIP_LAYER_SOLVER_AIINIT_H
#define TRACK1_STRIP_SEG_STRIP_LAYER_SOLVER_AIINIT_H

#include "../../../../../../../pubilc/MatrixUtils.h"
#include "StripLayerTemplate_AIinit.h"
#include "StripSubZTemplate_AIinit.h"
#include "TrackLineFit_AIinit.h"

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
inline TVectorD EvalSegmentTemplate25ns(const StripLayerTemplate& table, double du, double v,
                                        int layer, double) {
    return EvalLayerTemplate25ns(table, du, v, layer);
}

inline TVectorD EvalSegmentTemplate25ns(const StripSubZTemplate& table, double du, double v,
                                        int layer, double z) {
    return EvalSubZTemplate25ns(table, du, v, layer, z);
}

// global_nnls：每条非零波形条用 27×5 全局模板解五层非负电荷；
// 层位置为条中心 (strip+0.5)*pitch 按 max(q,0) 的质心，无效层写 NaN。
inline LayerRecoResult SolveGlobalNNLS(const double wave[][kNSamples], int nStrips,
                                       double pitch, const TMatrixD& globalA27) {
    LayerRecoResult result{};
    double layerDenominator[kNLayers]{};
    double layerNumerator[kNLayers]{};
    for (int strip = 0; strip < nStrips; ++strip) {
        bool nonzero = false;
        for (int sample = 0; sample < kNSamples; ++sample) {
            if (wave[strip][sample] != 0.)
                nonzero = true;
        }
        if (!nonzero)
            continue;
        TVectorD wave27(kSignalSamples);
        for (int sample = 1; sample < kNSamples; ++sample)
            wave27(sample - 1) = wave[strip][sample];
        const auto nnls = SimAnalysis::SolveNNLSLawHanson(wave27, globalA27);
        const TVectorD& stripCharge = nnls.first;
        const double center = (strip + 0.5) * pitch;
        for (int layer = 0; layer < kNLayers; ++layer) {
            const double q = stripCharge(layer);
            result.charge[layer] += q;
            const double weight = std::max(0., q);
            layerDenominator[layer] += weight;
            layerNumerator[layer] += weight * center;
        }
    }
    const double nan = QuietNaN();
    for (int layer = 0; layer < kNLayers; ++layer) {
        result.pos[layer] = layerDenominator[layer] > kPositionDenominator
                                ? layerNumerator[layer] / layerDenominator[layer]
                                : nan;
    }
    return result;
}

// 路径平均 NNLS：沿每层 20 个 z 中点，对条模板按 f_A=1-|Δu|/0.40 加权平均后解 NNLS；
// 层电荷累加 q，层位置为条中心按 max(q,0) 的质心；未活跃层位置 NaN、电荷 0。
template <typename Table>
inline LayerRecoResult SolvePathSegmentNNLS(const Table& table, const TrackLine& uLine,
                                            const TrackLine& vLine,
                                            const double wave[][kNSamples], int nStrips,
                                            double pitch) {
    LayerRecoResult result{};
    const double interceptU = uLine.mid - uLine.slope * kZRef;
    const double interceptV = vLine.mid - vLine.slope * kZRef;
    double layerDenominator[kNLayers]{};
    double layerNumerator[kNLayers]{};
    for (int strip = 0; strip < nStrips; ++strip) {
        bool nonzero = false;
        for (int sample = 0; sample < kNSamples; ++sample) {
            if (wave[strip][sample] != 0.)
                nonzero = true;
        }
        if (!nonzero)
            continue;
        const double center = (strip + 0.5) * pitch;
        double column[kNLayers][kSignalSamples]{};
        double weightSum[kNLayers]{};
        for (int layer = 0; layer < kNLayers; ++layer) {
            for (int m = 0; m < kPathSamples; ++m) {
                const double z = table.tierLower[layer] +
                                 (m + 0.5) *
                                     (table.tierUpper[layer] - table.tierLower[layer]) /
                                     kPathSamples;
                const double subU = uLine.slope * z + interceptU;
                const double v = vLine.slope * z + interceptV;
                const double deltaU = subU - center;
                if (!(std::abs(deltaU) < kDuHalf))
                    continue;
                const double fA = 1. - std::abs(deltaU) / kDuHalf;
                weightSum[layer] += fA;
                const TVectorD unit = EvalSegmentTemplate25ns(table, deltaU, v, layer, z);
                for (int j = 0; j < kSignalSamples; ++j)
                    column[layer][j] += fA * unit(j);
            }
            if (weightSum[layer] > 0.) {
                for (int j = 0; j < kSignalSamples; ++j)
                    column[layer][j] /= weightSum[layer];
            }
        }
        int activeLayers[kNLayers]{};
        int activeCount = 0;
        for (int layer = 0; layer < kNLayers; ++layer) {
            if (weightSum[layer] > 0.)
                activeLayers[activeCount++] = layer;
        }
        if (activeCount == 0)
            continue;
        TMatrixD matrixA(kSignalSamples, activeCount);
        for (int idx = 0; idx < activeCount; ++idx) {
            const int layer = activeLayers[idx];
            for (int j = 0; j < kSignalSamples; ++j)
                matrixA(j, idx) = column[layer][j];
        }
        TVectorD wave27(kSignalSamples);
        for (int sample = 1; sample < kNSamples; ++sample)
            wave27(sample - 1) = wave[strip][sample];
        const auto nnls = SimAnalysis::SolveNNLSLawHanson(wave27, matrixA);
        const TVectorD& stripCharge = nnls.first;
        for (int idx = 0; idx < activeCount; ++idx) {
            const int layer = activeLayers[idx];
            const double q = stripCharge(idx);
            result.charge[layer] += q;
            const double weight = std::max(0., q);
            layerDenominator[layer] += weight;
            layerNumerator[layer] += weight * center;
        }
    }
    const double nan = QuietNaN();
    for (int layer = 0; layer < kNLayers; ++layer) {
        result.pos[layer] = layerDenominator[layer] > kPositionDenominator
                                ? layerNumerator[layer] / layerDenominator[layer]
                                : nan;
    }
    return result;
}

// 非 z 细分层模板路径平均 NNLS（层界取模板全精度值）。
inline LayerRecoResult SolveLayerSegmentNNLS(const StripLayerTemplate& table,
                                             const TrackLine& uLine, const TrackLine& vLine,
                                             const double wave[][kNSamples], int nStrips,
                                             double pitch) {
    return SolvePathSegmentNNLS(table, uLine, vLine, wave, nStrips, pitch);
}

// 子 z 桶模板路径平均 NNLS（层界与子桶列取模板 8 位圆整界与 layer*10+iz）。
inline LayerRecoResult SolveSubZSegmentNNLS(const StripSubZTemplate& table,
                                            const TrackLine& uLine, const TrackLine& vLine,
                                            const double wave[][kNSamples], int nStrips,
                                            double pitch) {
    return SolvePathSegmentNNLS(table, uLine, vLine, wave, nStrips, pitch);
}

// 零真值盲迭代：global NNLS 得初值，再沿当前直线两方向 Gauss-Seidel 做路径平均 NNLS，
// 阻尼 0.5 更新直线，最多 10 轮；候选均有效且 max(|Δmid|)<0.0005、
// max(|Δk|)*2.5<0.0005 判收敛；初值无效时返回 NaN/零结果与 converged=false，
// 否则最终直线再解路径输出层结果与 track 中点。
struct IterativePathResult {
    LayerRecoResult result[2];
    double trackMid[2];
    bool converged;
};

template <typename Table>
inline IterativePathResult SolveIterativePathNNLS(
    const Table tables[2], const TMatrixD globalA27[2], const double layerZ[kNLayers],
    const double xWave[][kNSamples], const double yWave[][kNSamples], int nStrips,
    double pitch) {
    const int maxRounds = 10;
    const double damping = 0.5;
    const double stepThreshold = 0.0005;
    const double nan = QuietNaN();
    IterativePathResult output{};
    for (int direction = 0; direction < 2; ++direction) {
        for (int layer = 0; layer < kNLayers; ++layer) {
            output.result[direction].pos[layer] = nan;
            output.result[direction].charge[layer] = 0.;
        }
        output.trackMid[direction] = nan;
    }
    TrackLine current[2] = {TrackLine{nan, 0., false}, TrackLine{nan, 0., false}};
    bool lineValid = true;
    for (int direction = 0; direction < 2; ++direction) {
        const double (*wave)[kNSamples] = direction == 0 ? xWave : yWave;
        const LayerRecoResult initial =
            SolveGlobalNNLS(wave, nStrips, pitch, globalA27[direction]);
        const TrackLine fit = FitTrackLine(layerZ, initial.pos, initial.charge, kZRef);
        if (!fit.valid)
            lineValid = false;
        current[direction] = TrackLine{fit.mid, fit.slope, fit.valid};
    }
    output.converged = false;
    if (!lineValid)
        return output;
    for (int round = 0; round < maxRounds; ++round) {
        bool candidatesValid = true;
        double maxStepMid = 0.;
        double maxStepSlope = 0.;
        for (int direction = 0; direction < 2; ++direction) {
            const double (*wave)[kNSamples] = direction == 0 ? xWave : yWave;
            const TrackLine uLine = current[direction];
            const TrackLine vLine = current[1 - direction];
            const LayerRecoResult candidateResult = SolvePathSegmentNNLS(
                tables[direction], uLine, vLine, wave, nStrips, pitch);
            const TrackLine candidate =
                FitTrackLine(layerZ, candidateResult.pos, candidateResult.charge, kZRef);
            if (!candidate.valid) {
                candidatesValid = false;
                continue;
            }
            const double deltaMid = damping * (candidate.mid - current[direction].mid);
            const double deltaSlope =
                damping * (candidate.slope - current[direction].slope);
            current[direction].mid += deltaMid;
            current[direction].slope += deltaSlope;
            maxStepMid = std::max(maxStepMid, std::abs(deltaMid));
            maxStepSlope = std::max(maxStepSlope, std::abs(deltaSlope));
        }
        if (candidatesValid && maxStepMid < stepThreshold &&
            maxStepSlope * kZRef < stepThreshold) {
            output.converged = true;
            break;
        }
    }
    for (int direction = 0; direction < 2; ++direction) {
        const double (*wave)[kNSamples] = direction == 0 ? xWave : yWave;
        const TrackLine uLine = current[direction];
        const TrackLine vLine = current[1 - direction];
        output.result[direction] =
            SolvePathSegmentNNLS(tables[direction], uLine, vLine, wave, nStrips, pitch);
    }
    output.trackMid[0] = current[0].mid;
    output.trackMid[1] = current[1].mid;
    return output;
}
}  // namespace Track1StripSeg

#endif
