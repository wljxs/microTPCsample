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
    double layerPos[kNLayers]{};      // 层位置（mm；无效层为 quiet_NaN）
    double layerCharge[kNLayers]{};   // 层电荷（e；无参与条时为 0）
    double track = 0.;                // 条级总电荷质心 track（mm；无效为 quiet_NaN）
    bool trackValid = false;          // track 分母 >1e-12 的有效标记
};

// 双方向盲迭代结果：result[0]=X、result[1]=Y；unconverged 为停止最后一步是否未达阈值。
struct NormalIterReco {
    NormalTrackReco result[2];        // X/Y 单方向重建结果（位置 mm、电荷 e）
    bool unconverged = false;         // 最后一步 max(step_X,step_Y)>=0.0005 mm
};

// 单方向参与条累加器：累计层电荷、层位置与条总电荷质心的 clipped 权重和。
struct NormalAccumulator {
    double layerCharge[kNLayers]{};       // 层电荷和（e）
    double layerDenominator[kNLayers]{};  // 层位置权重和（e）
    double layerNumerator[kNLayers]{};    // 层位置权重乘条中心（e*mm）
    double trackDenominator = 0.;         // track 权重和（e）
    double trackNumerator = 0.;           // track 权重乘条中心（e*mm）

    // 累加单条五层电荷 q_s(l)：层与条总电荷按 max(.,0) 加权条中心（mm）。
    void AddStrip(const TVectorD& stripCharge, double centerMm) {
        for (int layer = 0; layer < kNLayers; ++layer) {
            const double q = stripCharge(layer);
            layerCharge[layer] += q;
            const double weight = std::max(0., q);
            layerDenominator[layer] += weight;
            layerNumerator[layer] += weight * centerMm;
        }
        double stripTotal = 0.;
        for (int layer = 0; layer < kNLayers; ++layer)
            stripTotal += stripCharge(layer);
        const double stripWeight = std::max(stripTotal, 0.);
        trackDenominator += stripWeight;
        trackNumerator += stripWeight * centerMm;
    }

    // 收盘得单方向结果：分母 >1e-12 才计算质心，其余位置写 NaN。
    NormalTrackReco Finish() const {
        NormalTrackReco result;
        for (int layer = 0; layer < kNLayers; ++layer) {
            result.layerPos[layer] = QuietNaN();
            result.layerCharge[layer] = layerCharge[layer];
            if (layerDenominator[layer] > kPositionDenominator)
                result.layerPos[layer] = layerNumerator[layer] / layerDenominator[layer];
        }
        result.track = QuietNaN();
        result.trackValid = trackDenominator > kPositionDenominator;
        if (result.trackValid)
            result.track = trackNumerator / trackDenominator;
        return result;
    }
};

// 全 NaN/零电荷的默认单方向结果，用于初值无效或重建失败时输出。
inline NormalTrackReco EmptyNormalTrackReco() {
    NormalTrackReco result;
    for (int layer = 0; layer < kNLayers; ++layer) {
        result.layerPos[layer] = QuietNaN();
        result.layerCharge[layer] = 0.;
    }
    result.track = QuietNaN();
    result.trackValid = false;
    return result;
}

// 检查 28 点波形是否存在非零采样；global 方法仅对非零条求解。
inline bool IsNonzeroWave(const double wave[kNSamples]) {
    for (int sample = 0; sample < kNSamples; ++sample) {
        if (wave[sample] != 0.)
            return true;
    }
    return false;
}

// 取 j=1..27 波形并对 M(5×27) 做 OLS 乘法，返回五层电荷（e）。
inline TVectorD SolveNormalOlsStrip(const TMatrixD& matrixM, const double wave[kNSamples]) {
    TVectorD wave27(kSignalSamples);
    for (int sample = 1; sample < kNSamples; ++sample)
        wave27(sample - 1) = wave[sample];
    return matrixM * wave27;
}

// 取 j=1..27 波形并用 NNLS 解 A(27×5) 五层非负电荷，返回五层电荷（e）。
inline TVectorD SolveNormalNnlsStrip(const TMatrixD& matrixA27, const double wave[kNSamples]) {
    TVectorD wave27(kSignalSamples);
    for (int sample = 1; sample < kNSamples; ++sample)
        wave27(sample - 1) = wave[sample];
    return SimAnalysis::SolveNNLSLawHanson(wave27, matrixA27).first;
}

// 对插值 A(27×5) 用 TDecompSVD 解无权最小二乘；返回 (求解是否成功, 五层电荷 e)。
inline std::pair<bool, TVectorD> SolveNormalInterpOlsStrip(const TMatrixD& matrixA27,
                                                           const double wave[kNSamples]) {
    TVectorD wave27(kSignalSamples);
    for (int sample = 1; sample < kNSamples; ++sample)
        wave27(sample - 1) = wave[sample];
    TDecompSVD decomposition(matrixA27);
    TVectorD stripCharge(kNLayers);
    Bool_t solveOk = false;
    if (decomposition.Decompose()) {
        TVectorD solution = decomposition.Solve(wave27, solveOk);
        if (solveOk)
            stripCharge = solution;
    }
    return {solveOk, stripCharge};
}

// 真值选条：返回 |u-u_s|<duHalf 的全部条号 s（升序），不补最近条。
inline std::vector<int> SelectTruthStrips(double uMm, int nStrips, double pitchMm,
                                          double duHalfMm) {
    std::vector<int> strips;
    for (int strip = 0; strip < nStrips; ++strip) {
        const double center = (strip + 0.5) * pitchMm;
        if (std::abs(uMm - center) < duHalfMm)
            strips.push_back(strip);
    }
    return strips;
}

// 盲迭代选条：优先 |u-u_s|<duHalf 的全部条，空集时取距 u 最近单条。
inline std::vector<int> SelectIterStrips(double uMm, int nStrips, double pitchMm,
                                         double duHalfMm) {
    std::vector<int> strips = SelectTruthStrips(uMm, nStrips, pitchMm, duHalfMm);
    if (strips.empty()) {
        int nearest = 0;
        double bestDistance = std::abs(uMm - 0.5 * pitchMm);
        for (int strip = 1; strip < nStrips; ++strip) {
            const double distance = std::abs(uMm - (strip + 0.5) * pitchMm);
            if (distance < bestDistance) {
                bestDistance = distance;
                nearest = strip;
            }
        }
        strips.push_back(nearest);
    }
    return strips;
}

// global OLS：每条非零波形条用全局 M(5×27) 解五层电荷并累加层/track 质心。
inline NormalTrackReco SolveGlobalOls(const TMatrixD& globalM,
                                      const double (*wave)[kNSamples], int nStrips,
                                      double pitchMm) {
    NormalAccumulator accumulator;
    for (int strip = 0; strip < nStrips; ++strip) {
        if (!IsNonzeroWave(wave[strip]))
            continue;
        const TVectorD stripCharge = SolveNormalOlsStrip(globalM, wave[strip]);
        accumulator.AddStrip(stripCharge, (strip + 0.5) * pitchMm);
    }
    return accumulator.Finish();
}

// global NNLS：每条非零波形条用全局 A(27×5) 解五层非负电荷并累加层/track 质心。
inline NormalTrackReco SolveGlobalNnls(const TMatrixD& globalA27,
                                       const double (*wave)[kNSamples], int nStrips,
                                       double pitchMm) {
    NormalAccumulator accumulator;
    for (int strip = 0; strip < nStrips; ++strip) {
        if (!IsNonzeroWave(wave[strip]))
            continue;
        const TVectorD stripCharge = SolveNormalNnlsStrip(globalA27, wave[strip]);
        accumulator.AddStrip(stripCharge, (strip + 0.5) * pitchMm);
    }
    return accumulator.Finish();
}

// 硬格 OLS：对给定条按 u/v（mm）折叠查 cellM[iu][iv](5×27) 解电荷并累加。
inline NormalTrackReco SolveHardCellOls(const StripNormalTemplate& grid,
                                        const std::vector<int>& strips, double uMm, double vMm,
                                        const double (*wave)[kNSamples], double pitchMm) {
    const int iv = NormalFoldVIndex(grid, vMm);
    NormalAccumulator accumulator;
    for (int strip : strips) {
        const double center = (strip + 0.5) * pitchMm;
        const int iu = NormalDuCellIndex(grid, uMm - center);
        const TVectorD stripCharge = SolveNormalOlsStrip(grid.cellM[iu][iv], wave[strip]);
        accumulator.AddStrip(stripCharge, center);
    }
    return accumulator.Finish();
}

// 硬格 NNLS：对给定条按 u/v（mm）折叠查 cellA[iu][iv](27×5) 解非负电荷并累加。
inline NormalTrackReco SolveHardCellNnls(const StripNormalTemplate& grid,
                                         const std::vector<int>& strips, double uMm, double vMm,
                                         const double (*wave)[kNSamples], double pitchMm) {
    const int iv = NormalFoldVIndex(grid, vMm);
    NormalAccumulator accumulator;
    for (int strip : strips) {
        const double center = (strip + 0.5) * pitchMm;
        const int iu = NormalDuCellIndex(grid, uMm - center);
        const TVectorD stripCharge = SolveNormalNnlsStrip(grid.cellA[iu][iv], wave[strip]);
        accumulator.AddStrip(stripCharge, center);
    }
    return accumulator.Finish();
}

// 插值 OLS：对给定条用 EvalInterpA25ns 的 A_interp 做 TDecompSVD 无权最小二乘。
inline NormalTrackReco SolveInterpOls(const StripNormalTemplate& grid,
                                      const std::vector<int>& strips, double uMm, double vMm,
                                      const double (*wave)[kNSamples], double pitchMm) {
    NormalAccumulator accumulator;
    for (int strip : strips) {
        const double center = (strip + 0.5) * pitchMm;
        const TMatrixD matrixA = EvalInterpA25ns(grid, uMm - center, vMm);
        const std::pair<bool, TVectorD> solved = SolveNormalInterpOlsStrip(matrixA, wave[strip]);
        if (!solved.first)
            continue;
        accumulator.AddStrip(solved.second, center);
    }
    return accumulator.Finish();
}

// 插值 NNLS：对给定条用 EvalInterpA25ns 的 A_interp 解五层非负电荷并累加。
inline NormalTrackReco SolveInterpNnls(const StripNormalTemplate& grid,
                                       const std::vector<int>& strips, double uMm, double vMm,
                                       const double (*wave)[kNSamples], double pitchMm) {
    NormalAccumulator accumulator;
    for (int strip : strips) {
        const double center = (strip + 0.5) * pitchMm;
        const TMatrixD matrixA = EvalInterpA25ns(grid, uMm - center, vMm);
        const TVectorD stripCharge = SolveNormalNnlsStrip(matrixA, wave[strip]);
        accumulator.AddStrip(stripCharge, center);
    }
    return accumulator.Finish();
}

// 盲迭代主循环：global 初值有效时按阻尼 alpha=0.5 更新双方向估计，
// max(step_X,step_Y)<0.0005 mm 或满 10 次后在最终估计处求解输出；初值无效返回空结果。
template <typename InitialSolve, typename StepSolve>
inline NormalIterReco RunNormalDampingIteration(const double (*xWave)[kNSamples],
                                                const double (*yWave)[kNSamples],
                                                InitialSolve solveInitial,
                                                StepSolve solveStep) {
    NormalIterReco output;
    output.result[0] = EmptyNormalTrackReco();
    output.result[1] = EmptyNormalTrackReco();
    output.unconverged = false;
    double estimate[2] = {0., 0.};
    bool estimateValid[2] = {false, false};
    for (int direction = 0; direction < 2; ++direction) {
        const double (*wave)[kNSamples] = direction == 0 ? xWave : yWave;
        const NormalTrackReco initial = solveInitial(direction, wave);
        if (initial.trackValid) {
            estimateValid[direction] = true;
            estimate[direction] = initial.track;
        }
    }
    if (!estimateValid[0] || !estimateValid[1])
        return output;
    int iterationUsed = 0;
    double iterationDelta[2] = {0., 0.};
    bool finalSolve = false;
    while (true) {
        for (int direction = 0; direction < 2; ++direction) {
            const double (*wave)[kNSamples] = direction == 0 ? xWave : yWave;
            const double uEstimate = direction == 0 ? estimate[0] : estimate[1];
            const double vEstimate = direction == 0 ? estimate[1] : estimate[0];
            output.result[direction] = solveStep(direction, uEstimate, vEstimate, wave);
        }
        if (finalSolve)
            break;
        double step[2] = {0., 0.};
        for (int direction = 0; direction < 2; ++direction) {
            if (!output.result[direction].trackValid)
                continue;
            const double nextEstimate = kDampingAlpha * estimate[direction] +
                                        (1. - kDampingAlpha) * output.result[direction].track;
            step[direction] = std::abs(nextEstimate - estimate[direction]);
            estimate[direction] = nextEstimate;
        }
        iterationDelta[0] = step[0];
        iterationDelta[1] = step[1];
        ++iterationUsed;
        if (std::max(step[0], step[1]) < kStopThresholdMm ||
            iterationUsed >= kMaxIterations) {
            finalSolve = true;
        }
    }
    if (std::max(iterationDelta[0], iterationDelta[1]) >= kStopThresholdMm)
        output.unconverged = true;
    return output;
}

// 硬格 OLS 盲迭代：global M 初值 + 每次按估计位置选条查 cellM[iu][iv]。
inline NormalIterReco SolveIterHardCellOls(const TMatrixD* globalM,
                                           const StripNormalTemplate* grids,
                                           const double (*xWave)[kNSamples],
                                           const double (*yWave)[kNSamples], int nStrips,
                                           double pitchMm) {
    const auto solveInitial = [&](int direction, const double (*wave)[kNSamples]) {
        return SolveGlobalOls(globalM[direction], wave, nStrips, pitchMm);
    };
    const auto solveStep = [&](int direction, double uEstimate, double vEstimate,
                               const double (*wave)[kNSamples]) {
        const StripNormalTemplate& grid = grids[direction];
        const std::vector<int> strips =
            SelectIterStrips(uEstimate, nStrips, pitchMm, NormalDuHalfMm(grid));
        return SolveHardCellOls(grid, strips, uEstimate, vEstimate, wave, pitchMm);
    };
    return RunNormalDampingIteration(xWave, yWave, solveInitial, solveStep);
}

// 硬格 NNLS 盲迭代：global A 初值 + 每次按估计位置选条查 cellA[iu][iv]。
inline NormalIterReco SolveIterHardCellNnls(const TMatrixD* globalA27,
                                            const StripNormalTemplate* grids,
                                            const double (*xWave)[kNSamples],
                                            const double (*yWave)[kNSamples], int nStrips,
                                            double pitchMm) {
    const auto solveInitial = [&](int direction, const double (*wave)[kNSamples]) {
        return SolveGlobalNnls(globalA27[direction], wave, nStrips, pitchMm);
    };
    const auto solveStep = [&](int direction, double uEstimate, double vEstimate,
                               const double (*wave)[kNSamples]) {
        const StripNormalTemplate& grid = grids[direction];
        const std::vector<int> strips =
            SelectIterStrips(uEstimate, nStrips, pitchMm, NormalDuHalfMm(grid));
        return SolveHardCellNnls(grid, strips, uEstimate, vEstimate, wave, pitchMm);
    };
    return RunNormalDampingIteration(xWave, yWave, solveInitial, solveStep);
}

// 插值 OLS 盲迭代：global M 初值 + 每次按估计位置选条做 Δu 线性插值 A SVD 求解。
inline NormalIterReco SolveIterInterpOls(const TMatrixD* globalM,
                                         const StripNormalTemplate* grids,
                                         const double (*xWave)[kNSamples],
                                         const double (*yWave)[kNSamples], int nStrips,
                                         double pitchMm) {
    const auto solveInitial = [&](int direction, const double (*wave)[kNSamples]) {
        return SolveGlobalOls(globalM[direction], wave, nStrips, pitchMm);
    };
    const auto solveStep = [&](int direction, double uEstimate, double vEstimate,
                               const double (*wave)[kNSamples]) {
        const StripNormalTemplate& grid = grids[direction];
        const std::vector<int> strips =
            SelectIterStrips(uEstimate, nStrips, pitchMm, NormalDuHalfMm(grid));
        return SolveInterpOls(grid, strips, uEstimate, vEstimate, wave, pitchMm);
    };
    return RunNormalDampingIteration(xWave, yWave, solveInitial, solveStep);
}

// 插值 NNLS 盲迭代：global A 初值 + 每次按估计位置选条做 Δu 线性插值 A NNLS 求解。
inline NormalIterReco SolveIterInterpNnls(const TMatrixD* globalA27,
                                          const StripNormalTemplate* grids,
                                          const double (*xWave)[kNSamples],
                                          const double (*yWave)[kNSamples], int nStrips,
                                          double pitchMm) {
    const auto solveInitial = [&](int direction, const double (*wave)[kNSamples]) {
        return SolveGlobalNnls(globalA27[direction], wave, nStrips, pitchMm);
    };
    const auto solveStep = [&](int direction, double uEstimate, double vEstimate,
                               const double (*wave)[kNSamples]) {
        const StripNormalTemplate& grid = grids[direction];
        const std::vector<int> strips =
            SelectIterStrips(uEstimate, nStrips, pitchMm, NormalDuHalfMm(grid));
        return SolveInterpNnls(grid, strips, uEstimate, vEstimate, wave, pitchMm);
    };
    return RunNormalDampingIteration(xWave, yWave, solveInitial, solveStep);
}

// 仅启用并绑定 event、x_wave/y_wave（不读取真值分支）。
inline void BindNormalWaveInputs(TTree& events, int& event, double (*xWave)[kNSamples],
                                 double (*yWave)[kNSamples]) {
    events.SetBranchStatus("*", 0);
    for (const char* name : {"event", "x_wave", "y_wave"})
        events.SetBranchStatus(name, 1);
    events.SetBranchAddress("event", &event);
    events.SetBranchAddress("x_wave", &xWave[0][0]);
    events.SetBranchAddress("y_wave", &yWave[0][0]);
}

// 在已禁用全分支后启用并绑定真值 track_x0/track_y0。
inline void BindNormalTruthInputs(TTree& events, double& trackX0, double& trackY0) {
    for (const char* name : {"track_x0", "track_y0"})
        events.SetBranchStatus(name, 1);
    events.SetBranchAddress("track_x0", &trackX0);
    events.SetBranchAddress("track_y0", &trackY0);
}

// 写出 7 Branch 核心事件树：event、x/y_layer_mm[5]、x/y_charge_layer[5]、x/y_track_mm。
inline void BindNormalEventBranches(TTree& events, int& event, NormalTrackReco reco[2]) {
    events.Branch("event", &event);
    events.Branch("x_layer_mm", reco[0].layerPos, "x_layer_mm[5]/D");
    events.Branch("y_layer_mm", reco[1].layerPos, "y_layer_mm[5]/D");
    events.Branch("x_charge_layer", reco[0].layerCharge, "x_charge_layer[5]/D");
    events.Branch("y_charge_layer", reco[1].layerCharge, "y_charge_layer[5]/D");
    events.Branch("x_track_mm", &reco[0].track);
    events.Branch("y_track_mm", &reco[1].track);
}

// 写出解电荷方法的初始元数据（solve_status=failed、method_name、prepared_file、
// template_file 与 definition）。
inline void BeginNormalChargeMethodData(TDirectory* data, const char* methodName,
                                        const char* preparedFile, const char* templateFile,
                                        const char* definition) {
    data->cd();
    TNamed("solve_status", "failed").Write();
    TNamed("method_name", methodName).Write();
    TNamed("prepared_file", preparedFile).Write();
    TNamed("template_file", templateFile).Write();
    TNamed("definition", definition).Write();
    data->cd();
}

// 检查写出错误并写 success；日志沿用方法名（失败返回 false）。
inline bool FinishNormalOutput(TFile& output, TDirectory* data, const char* methodName,
                               const char* outputFile) {
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存 " << methodName << " 输出：" << outputFile << '\n';
        return false;
    }
    data->cd();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
    return true;
}

// 写非迭代方法的 count/has_layers=1/has_charge=1 与 success。
inline bool WriteNormalMethodTail(TFile& output, TDirectory* data, const char* methodName,
                                  const char* outputFile, Long64_t count) {
    data->cd();
    TParameter<Long64_t>("count", count).Write();
    TParameter<int>("has_layers", 1).Write();
    TParameter<int>("has_charge", 1).Write();
    return FinishNormalOutput(output, data, methodName, outputFile);
}

// 写盲迭代方法的 count/has_layers=1/has_charge=1/iter_unconverged_count 与 success。
inline bool WriteNormalIterTail(TFile& output, TDirectory* data, const char* methodName,
                                const char* outputFile, Long64_t count,
                                Long64_t iterUnconvergedCount) {
    data->cd();
    TParameter<Long64_t>("count", count).Write();
    TParameter<int>("has_layers", 1).Write();
    TParameter<int>("has_charge", 1).Write();
    TParameter<Long64_t>("iter_unconverged_count", iterUnconvergedCount).Write();
    return FinishNormalOutput(output, data, methodName, outputFile);
}
}  // namespace Track1StripOls

#endif
