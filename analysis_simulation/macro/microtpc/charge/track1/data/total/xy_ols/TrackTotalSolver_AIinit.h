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
    double trackMidX = 0.;                      // 径迹中点 X（mm）
    double trackMidY = 0.;                      // 径迹中点 Y（mm）
    std::vector<double>* observed = nullptr;    // 28 点 X 总波形（单位电子）
};

// 逐径迹输出字段：五层真值与重建电荷（e）、总电荷与残差（e）及 fallback 标记。
struct TotalEvent {
    double qTrue[kLayers]{};     // 五层真值电荷（e）
    double qReco[kLayers]{};     // 五层重建电荷（e）
    double residual[kLayers]{};  // 重建减真值电荷（e）
    double qTrueTotal = 0.;      // 真值总电荷（e）
    double qRecoTotal = 0.;      // 重建总电荷（e）
    double residualTotal = 0.;   // 总残差（e）
    int fallback = 0;            // 1 表示该事例存在稀疏落点回退
};

// 启用观测树必要分支并绑定地址（五层真值、直线参数、中点与总波形）。
inline void BindTotalObservation(TTree& observations, TotalObservation& input) {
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
    observations.SetBranchAddress("track_mid_x", &input.trackMidX);
    observations.SetBranchAddress("track_mid_y", &input.trackMidY);
    observations.SetBranchAddress("observed", &input.observed);
}

// 绑定输出 charges 树 10 个分支，顺序与名称保持旧口径。
inline void BindTotalCharges(TTree& charges, TotalObservation& input, TotalEvent& output) {
    charges.Branch("event", &input.event);
    charges.Branch("track_mid_x", &input.trackMidX);
    charges.Branch("track_mid_y", &input.trackMidY);
    charges.Branch("q_true", output.qTrue, "q_true[5]/D");
    charges.Branch("q_reco", output.qReco, "q_reco[5]/D");
    charges.Branch("q_true_total", &output.qTrueTotal);
    charges.Branch("q_reco_total", &output.qRecoTotal);
    charges.Branch("residual", output.residual, "residual[5]/D");
    charges.Branch("residual_total", &output.residualTotal);
    charges.Branch("fallback", &output.fallback);
}

// 将观测树的 28 点 std::vector<double> 总波形复制为 TVectorD（单位电子）。
inline TVectorD BuildTotalObserved(const std::vector<double>& observed) {
    TVectorD observedVec(kSamples);
    for (int sample = 0; sample < kSamples; ++sample)
        observedVec(sample) = observed[sample];
    return observedVec;
}

// 填真值五层电荷、总电荷与 truthMat（行=entry，列 0..4 层、5 总和，单位 e）。
inline void RecordTotalTruth(const TotalObservation& input, Long64_t entry, TotalEvent& output,
                             TMatrixD& truthMat) {
    output.qTrueTotal = 0.;
    for (int layer = 0; layer < kLayers; ++layer) {
        output.qTrue[layer] = static_cast<double>(input.truth[layer]);
        output.qTrueTotal += output.qTrue[layer];
        truthMat(entry, layer) = output.qTrue[layer];
    }
    truthMat(entry, kLayers) = output.qTrueTotal;
}

// 填重建五层电荷、残差、总电荷与 recoMat（行=entry，列 0..4 层、5 总和，单位 e）。
inline void RecordTotalReco(const TVectorD& q, Long64_t entry, TotalEvent& output,
                            TMatrixD& recoMat) {
    output.qRecoTotal = 0.;
    for (int layer = 0; layer < kLayers; ++layer) {
        output.qReco[layer] = q(layer);
        output.residual[layer] = output.qReco[layer] - output.qTrue[layer];
        output.qRecoTotal += output.qReco[layer];
        recoMat(entry, layer) = output.qReco[layer];
    }
    output.residualTotal = output.qRecoTotal - output.qTrueTotal;
    recoMat(entry, kLayers) = output.qRecoTotal;
}

// 用 VwaveOLS（j=1..27 权重 1、j=0 权重 0）经 SimAnalysis::Whiten 求纯 OLS 重建电荷（e）。
inline TVectorD SolveTotalOls(const TMatrixD& matrixA, const TVectorD& observed) {
    TMatrixD vWave(kSamples, kSamples);
    for (int time = 1; time < kSamples; ++time)
        vWave(time, time) = 1.;
    return SimAnalysis::Whiten(matrixA, vWave).M * observed;
}

// 层内 100 均匀中点路径平均 A(28×5)：逐点折叠落格取 cellA[ix][iy] 第 l 列并平均；
// 任一点稀疏则置 fallback=true；返回 A_track（单位电子响应）。
inline TMatrixD BuildSegA(const TotalCellGrid& grid, const TVectorD& tierLower,
                          const TVectorD& tierUpper, const TotalObservation& input,
                          bool& fallback) {
    fallback = false;
    TMatrixD aSeg(kSamples, kLayers);
    for (int layer = 0; layer < kLayers; ++layer) {
        const double zLow = tierLower(layer);
        const double zHigh = tierUpper(layer);
        const TMatrixD* firstA = nullptr;
        for (int step = 0; step < kSegments; ++step) {
            const double z = zLow + (step + 0.5) / kSegments * (zHigh - zLow);
            const double x = input.kx * z + input.bx;
            const double y = input.ky * z + input.by;
            const TotalCellPoint point = LocateTotalCell(grid, x, y);
            if (grid.cellSparse[point.ix][point.iy] > 0.5)
                fallback = true;
            const TMatrixD& matrixA = grid.cellA[point.ix][point.iy];
            if (step == 0) {
                firstA = &matrixA;
                continue;
            }
            for (int sample = 0; sample < kSamples; ++sample)
                aSeg(sample, layer) += matrixA(sample, layer) - (*firstA)(sample, layer);
        }
        for (int sample = 0; sample < kSamples; ++sample)
            aSeg(sample, layer) = (*firstA)(sample, layer) + aSeg(sample, layer) / kSegments;
    }
    return aSeg;
}

// 层内 100 均匀中点按 z 落子桶，直接取原样响应列平均为 A_track(28×5)；
// 空桶回退 globalAZbin 对应列并置 fallback=true；返回 A_track（单位电子响应）。
inline TMatrixD BuildSegZbinA(const TotalZbinGrid& grid, const TotalObservation& input,
                              bool& fallback) {
    fallback = false;
    TMatrixD aZbin(kSamples, kLayers);
    for (int layer = 0; layer < kLayers; ++layer) {
        const double zLow = grid.tierLower(layer);
        const double zHigh = grid.tierUpper(layer);
        for (int step = 0; step < kSegments; ++step) {
            const double z = zLow + (step + 0.5) / kSegments * (zHigh - zLow);
            const double x = input.kx * z + input.bx;
            const double y = input.ky * z + input.by;
            const TotalCellPoint point = LocateTotalCell(grid, x, y);
            const int iz = std::clamp(
                static_cast<int>(std::floor((z - zLow) / (zHigh - zLow) * grid.nzSub)),
                0, grid.nzSub - 1);
            const int column = layer * grid.nzSub + iz;
            const bool sparse = grid.cellZbinSparse[point.ix][point.iy][column] > 0.5;
            if (sparse)
                fallback = true;
            const TMatrixD& matrix =
                sparse ? grid.globalAZbin : grid.cellAZbin[point.ix][point.iy];
            for (int sample = 0; sample < kSamples; ++sample)
                aZbin(sample, layer) += matrix(sample, column) / kSegments;
        }
    }
    return aZbin;
}

// 层内 100 均匀中点按 Δt=(z-tierCenter)*dtDz 在 5 ns 样条模板上时移求值并平均为 A_track；
// 稀疏格回退 globalA5ns 并置 fallback=true；返回 A_track（单位电子响应）。
inline TMatrixD BuildSegZcubicA(const TotalZcubicGrid& grid, const TVectorD& tierLower,
                                const TVectorD& tierUpper, const TotalObservation& input,
                                bool& fallback) {
    fallback = false;
    TMatrixD aCubic(kSamples, kLayers);
    for (int layer = 0; layer < kLayers; ++layer) {
        const double zLow = tierLower(layer);
        const double zHigh = tierUpper(layer);
        const double center = grid.tierCenter(layer);
        const double shiftPerZ = grid.dtDz(layer);
        for (int step = 0; step < kSegments; ++step) {
            const double z = zLow + (step + 0.5) / kSegments * (zHigh - zLow);
            const double x = input.kx * z + input.bx;
            const double y = input.ky * z + input.by;
            const TotalCellPoint point = LocateTotalCell(grid, x, y);
            const bool sparse = grid.cellSparse[point.ix][point.iy] > 0.5;
            if (sparse)
                fallback = true;
            const TMatrixD& a = sparse ? grid.globalA5ns : grid.cellA5ns[point.ix][point.iy];
            const TMatrixD& second =
                sparse ? grid.globalSecond : grid.cellSecond[point.ix][point.iy];
            const double deltaT = (z - center) * shiftPerZ;
            for (int sample = 0; sample < kSamples; ++sample) {
                const double source = 5. * sample - deltaT / kDt5ns;
                double value = 0.;
                if (source >= 0. && source <= kSamples5ns - 1) {
                    const int lower = static_cast<int>(source);
                    if (lower >= kSamples5ns - 1) {
                        value = a(kSamples5ns - 1, layer);
                    } else {
                        const double fraction = source - lower;
                        const double remaining = 1. - fraction;
                        const double mLower = second(lower, layer);
                        const double mUpper = second(lower + 1, layer);
                        value = mLower * remaining * remaining * remaining / 6. +
                                mUpper * fraction * fraction * fraction / 6. +
                                (a(lower, layer) - mLower / 6.) * remaining +
                                (a(lower + 1, layer) - mUpper / 6.) * fraction;
                    }
                }
                aCubic(sample, layer) += value / kSegments;
            }
        }
    }
    return aCubic;
}

// 写出方法元数据初始块（solve_status=failed 供中断识别）。
inline void BeginTotalMethodData(TDirectory* data, const char* methodName,
                                 const char* preparedFile, const char* responseFile,
                                 const char* definition) {
    data->cd();
    TNamed("solve_status", "failed").Write();
    TNamed("method_name", methodName).Write();
    TNamed("prepared_file", preparedFile).Write();
    TNamed("response_file", responseFile).Write();
    TNamed("definition", definition).Write();
}

// 写出 charges 树与 6 行 summary（5 层 + layer=-1 总电荷，Bias/Std/RMSE 单位 e）。
inline void WriteTotalChargesAndSummary(TDirectory* data, TTree& charges,
                                        const TMatrixD& recoMat, const TMatrixD& truthMat,
                                        Long64_t count, int methodId, int fallbackCount,
                                        const char* summaryTitle) {
    data->cd();
    charges.Write();
    data->cd();
    TTree summary("summary", summaryTitle);
    int method = methodId;
    int layer = 0;
    int summaryCount = 0;
    int summaryFallback = 0;
    double bias = 0.;
    double standardDeviation = 0.;
    double rmse = 0.;
    summary.Branch("method", &method);
    summary.Branch("layer", &layer);
    summary.Branch("count", &summaryCount);
    summary.Branch("bias", &bias);
    summary.Branch("std", &standardDeviation);
    summary.Branch("rmse", &rmse);
    summary.Branch("fallback_count", &summaryFallback);
    double biases[kLayers + 1]{};
    double standardDeviations[kLayers + 1]{};
    double rmses[kLayers + 1]{};
    if (count >= 2) {
        const auto stats = SimAnalysis::SummarizeErrors(recoMat, truthMat);
        for (int k = 0; k <= kLayers; ++k) {
            biases[k] = stats.bias(k);
            standardDeviations[k] = stats.stddev(k);
            rmses[k] = stats.rmse(k);
        }
    } else if (count == 1) {
        for (int k = 0; k <= kLayers; ++k) {
            biases[k] = recoMat(0, k) - truthMat(0, k);
            standardDeviations[k] = 0.;
            rmses[k] = std::abs(biases[k]);
        }
    }
    for (int k = 0; k <= kLayers; ++k) {
        layer = k < kLayers ? k : -1;
        summaryCount = static_cast<int>(count);
        bias = biases[k];
        standardDeviation = standardDeviations[k];
        rmse = rmses[k];
        summaryFallback = fallbackCount;
        summary.Fill();
    }
    summary.Write();
}

// 检查写错误后置 solve_status=success。
inline bool FinishTotalOutput(TFile& output, TDirectory* data, const char* outputFile) {
    data->cd();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存径迹重建输出：" << outputFile << '\n';
        return false;
    }
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
    return true;
}
}  // namespace TrackTotalOls

#endif
