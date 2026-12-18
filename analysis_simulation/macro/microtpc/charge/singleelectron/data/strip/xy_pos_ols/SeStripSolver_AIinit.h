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
    double xWave[kStrips][kSamples]{};  // X 排列 5 条×28 点 25 ns 波形（无量纲）
    double yWave[kStrips][kSamples]{};  // Y 排列 5 条×28 点 25 ns 波形（无量纲）
};

// 绑定 data/validation 的必需分支地址；其余分支关闭读取。
inline void BindSeValidationEvent(TTree& validation, SeValidationEvent& input) {
    validation.SetBranchStatus("*", 0);
    for (const char* name : {"event", "layer", "ne", "x0", "y0", "xe1", "ye1", "x_wave", "y_wave"})
        validation.SetBranchStatus(name, 1);
    validation.SetBranchAddress("event", &input.event);
    validation.SetBranchAddress("layer", &input.layer);
    validation.SetBranchAddress("ne", &input.ne);
    validation.SetBranchAddress("x0", &input.x0);
    validation.SetBranchAddress("y0", &input.y0);
    validation.SetBranchAddress("xe1", &input.xe1);
    validation.SetBranchAddress("ye1", &input.ye1);
    validation.SetBranchAddress("x_wave", &input.xWave[0][0]);
    validation.SetBranchAddress("y_wave", &input.yWave[0][0]);
}

// 判断一条 28 点波形是否含非零采样（j=0..27）。
inline bool IsNonzeroWave(const double wave[kSamples]) {
    for (int sample = 0; sample < kSamples; ++sample) {
        if (wave[sample] != 0.)
            return true;
    }
    return false;
}

// 单读出条解算输出：五层重建电荷（e）、相对波形残差平方（无量纲）与波形是否非零。
struct SeStripFit {
    TVectorD charge;          // 五层重建电荷（e），长度 5
    double ratioSquared = 0.; // ||w-Aq||²/||w||²（j=1..27，无量纲）
    bool hasRatio = false;    // ||w||>0 时为 true
};

// 单读出条用 M 解五层电荷，并用 A 计算 j=1..27 相对波形残差平方。
inline SeStripFit SolveSeStrip(const TMatrixD& modelM, const TMatrixD& modelA,
                               const double wave[kSamples]) {
    TVectorD waveVector(kSamples);
    for (int sample = 0; sample < kSamples; ++sample)
        waveVector(sample) = wave[sample];
    const TVectorD stripCharge = modelM * waveVector;
    const TVectorD predicted = modelA * stripCharge;
    double residualSquared = 0.;
    double waveSquared = 0.;
    for (int sample = 1; sample < kSamples; ++sample) {
        residualSquared += (waveVector(sample) - predicted(sample)) *
                           (waveVector(sample) - predicted(sample));
        waveSquared += waveVector(sample) * waveVector(sample);
    }
    SeStripFit fit;
    fit.charge.ResizeTo(stripCharge);
    fit.charge = stripCharge;
    if (waveSquared > 0.) {
        fit.ratioSquared = residualSquared / waveSquared;
        fit.hasRatio = true;
    }
    return fit;
}

// 单个方向的事例重建结果：signed/clipped 质心（mm）、有效标记、五层电荷（e）、
// 事例相对波形残差（无量纲）与稀疏格回退标记。
struct SeStripReco {
    double signedPositionMm = 0.;  // signed 质心（mm）
    double clippedPositionMm = 0.; // clipped 质心（mm）
    bool signedValid = false;      // signed 分母 |Σq_s|>1e-12
    bool clippedValid = false;     // clipped 分母 Σmax(q_s,0)>1e-12
    double charge[kLayers]{};      // 五层重建电荷（e）
    double relativeResidual = 0.;  // 事例参与条相对波形残差 RMS（无量纲）
    bool fallback = false;         // 本方向是否使用稀疏格回退
};

// 方向内逐条累积 signed/clipped 质心分子分母、五层电荷与相对波形残差平方和。
struct SeCentroidAccumulator {
    double signedDenominator = 0.;   // Σ q_s（e）
    double signedNumerator = 0.;     // Σ q_s*x_s（e·mm）
    double clippedDenominator = 0.;  // Σ max(q_s,0)（e）
    double clippedNumerator = 0.;    // Σ max(q_s,0)*x_s（e·mm）
    double ratioSquaredSum = 0.;     // Σ (||w-Aq||/||w||)²（无量纲）
    int ratioCount = 0;              // ||w||>0 的参与条数
    double layerCharge[kLayers]{};   // Σ_s q_s[l]（e）

    // 按条权重（e）与条中心（mm）累加 signed/clipped 质心。
    void AddWeight(double weight, double centerMm) {
        signedDenominator += weight;
        signedNumerator += weight * centerMm;
        const double clippedWeight = std::max(0., weight);
        clippedDenominator += clippedWeight;
        clippedNumerator += clippedWeight * centerMm;
    }

    // 累加单条解算结果：五层电荷、发射层质心权重与相对波形残差。
    void AddStrip(const SeStripFit& fit, int emitLayer, double centerMm) {
        for (int layer = 0; layer < kLayers; ++layer)
            layerCharge[layer] += fit.charge(layer);
        AddWeight(fit.charge(emitLayer), centerMm);
        if (fit.hasRatio) {
            ratioSquaredSum += fit.ratioSquared;
            ++ratioCount;
        }
    }

    // 按阈值判定 signed/clipped 有效性并生成事例方向结果。
    SeStripReco Finish(bool fallback) const {
        SeStripReco reco;
        for (int layer = 0; layer < kLayers; ++layer)
            reco.charge[layer] = layerCharge[layer];
        reco.signedValid = std::abs(signedDenominator) > kPositionThreshold;
        reco.clippedValid = clippedDenominator > kPositionThreshold;
        if (reco.signedValid)
            reco.signedPositionMm = signedNumerator / signedDenominator;
        if (reco.clippedValid)
            reco.clippedPositionMm = clippedNumerator / clippedDenominator;
        reco.relativeResidual = ratioCount > 0 ? std::sqrt(ratioSquaredSum / ratioCount) : 0.;
        reco.fallback = fallback;
        return reco;
    }
};

// 逐事例结果累积：位置残差（μm）、Emit/Crosstalk/Total 电荷残差（e）、
// 参与条相对波形残差与稀疏回退事例数。
struct SeValidationStats {
    std::vector<double> residualInitial[2][2][kLayers];
    std::vector<double> residualInitialAll[2][2];
    std::vector<double> residualEndpoint[2][2];
    std::vector<double> emitResidual[2];
    std::vector<double> crosstalkResidual[2];
    std::vector<double> totalResidual[2];
    Long64_t layerCount[kLayers]{};
    double stripRatioSquared[2]{};
    Long64_t stripRatioCount[2]{};
    Long64_t fallbackEventCount[2]{};
    Long64_t validationCount = 0;
};

// 把单条解算结果加入事例方向累积，并更新全体验证集相对波形残差统计。
inline void CollectSeStrip(SeValidationStats& stats, int direction,
                           SeCentroidAccumulator& accumulator, const SeStripFit& fit,
                           int emitLayer, double centerMm) {
    accumulator.AddStrip(fit, emitLayer, centerMm);
    if (fit.hasRatio) {
        stats.stripRatioSquared[direction] += fit.ratioSquared;
        stats.stripRatioCount[direction] += 1;
    }
}

// 单事例重建电荷相对 ne 的残差（e）：Emit=q[emitLayer]-ne，Crosstalk 为四个非发射层各自电荷，
// Total=Σ_l q[l]-ne。
struct SeChargeTerms {
    double emit = 0.;                    // 发射层电荷 - ne（e）
    double crosstalk[kLayers - 1]{};     // 四个非发射层各自重建电荷（e）
    double total = 0.;                   // 五层总电荷 - ne（e）
};

inline SeChargeTerms ComputeSeChargeTerms(const double charge[kLayers], int emitLayer, int ne) {
    SeChargeTerms terms;
    int crosstalkIndex = 0;
    double reconstructedTotal = 0.;
    for (int layer = 0; layer < kLayers; ++layer) {
        reconstructedTotal += charge[layer];
        if (layer == emitLayer)
            terms.emit = charge[layer] - ne;
        else
            terms.crosstalk[crosstalkIndex++] = charge[layer];
    }
    terms.total = reconstructedTotal - ne;
    return terms;
}

// 记录一个验证事例的 X/Y signed/clipped 位置残差（μm）、电荷残差（e）与回退计数。
inline void RecordSeEvent(SeValidationStats& stats, const SeValidationEvent& input,
                          const SeStripReco reco[2], bool recordCharge) {
    ++stats.layerCount[input.layer];
    ++stats.validationCount;
    const double truth0[2] = {input.x0, input.y0};
    const double truthEnd[2] = {input.xe1, input.ye1};
    for (int direction = 0; direction < 2; ++direction) {
        if (reco[direction].fallback)
            ++stats.fallbackEventCount[direction];
        const double position[2] = {reco[direction].signedPositionMm,
                                    reco[direction].clippedPositionMm};
        const bool valid[2] = {reco[direction].signedValid, reco[direction].clippedValid};
        for (int mode = 0; mode < 2; ++mode) {
            if (!valid[mode])
                continue;
            const double residual = (position[mode] - truth0[direction]) * 1000.;
            stats.residualInitial[direction][mode][input.layer].push_back(residual);
            stats.residualInitialAll[direction][mode].push_back(residual);
            stats.residualEndpoint[direction][mode].push_back(
                (position[mode] - truthEnd[direction]) * 1000.);
        }
        if (recordCharge) {
            const SeChargeTerms terms =
                ComputeSeChargeTerms(reco[direction].charge, input.layer, input.ne);
            stats.emitResidual[direction].push_back(terms.emit);
            for (int layer = 0; layer < kLayers - 1; ++layer)
                stats.crosstalkResidual[direction].push_back(terms.crosstalk[layer]);
            stats.totalResidual[direction].push_back(terms.total);
        }
    }
}

// 样本统计量：均值、样本标准差（N-1）与 RMSE（与样本同单位）。
struct SeMoments {
    double bias = 0.;
    double stddev = 0.;
    double rmse = 0.;
};

inline SeMoments ComputeSeMoments(const std::vector<double>& values) {
    SeMoments moments;
    const size_t n = values.size();
    if (n == 0)
        return moments;
    double sum = 0.;
    for (double value : values)
        sum += value;
    moments.bias = sum / n;
    double squared = 0.;
    double centered = 0.;
    for (double value : values) {
        squared += value * value;
        centered += (value - moments.bias) * (value - moments.bias);
    }
    moments.stddev = n > 1 ? std::sqrt(centered / (n - 1)) : 0.;
    moments.rmse = std::sqrt(squared / n);
    return moments;
}

// 写出方法 data/summary 位置统计树（direction、weight_mode、truth_kind、layer 与 Bias/SD/RMSE μm）。
inline void WriteSePositionSummary(TDirectory* data, const char* methodName,
                                   const SeValidationStats& stats) {
    data->cd();
    TTree summary("summary", TString::Format(
        "%s 位置统计；layer=-1 为总计；truth_kind=0 为 x0/y0，1 为 xe1/ye1", methodName).Data());
    int direction = 0;
    int weightMode = 0;
    int truthKind = 0;
    int layer = 0;
    int count = 0;
    int validCount = 0;
    double bias = 0.;
    double stddev = 0.;
    double rmse = 0.;
    summary.Branch("direction", &direction);
    summary.Branch("weight_mode", &weightMode);
    summary.Branch("truth_kind", &truthKind);
    summary.Branch("layer", &layer);
    summary.Branch("count", &count);
    summary.Branch("valid_count", &validCount);
    summary.Branch("bias_um", &bias);
    summary.Branch("std_um", &stddev);
    summary.Branch("rmse_um", &rmse);
    for (int dir = 0; dir < 2; ++dir) {
        for (int mode = 0; mode < 2; ++mode) {
            direction = dir;
            weightMode = mode;
            truthKind = 0;
            for (int l = 0; l < kLayers; ++l) {
                layer = l;
                count = static_cast<int>(stats.layerCount[l]);
                validCount = static_cast<int>(stats.residualInitial[dir][mode][l].size());
                const SeMoments moments = ComputeSeMoments(stats.residualInitial[dir][mode][l]);
                bias = moments.bias;
                stddev = moments.stddev;
                rmse = moments.rmse;
                summary.Fill();
            }
            layer = -1;
            count = static_cast<int>(stats.validationCount);
            validCount = static_cast<int>(stats.residualInitialAll[dir][mode].size());
            const SeMoments allMoments = ComputeSeMoments(stats.residualInitialAll[dir][mode]);
            bias = allMoments.bias;
            stddev = allMoments.stddev;
            rmse = allMoments.rmse;
            summary.Fill();
            truthKind = 1;
            layer = -1;
            validCount = static_cast<int>(stats.residualEndpoint[dir][mode].size());
            const SeMoments endMoments = ComputeSeMoments(stats.residualEndpoint[dir][mode]);
            bias = endMoments.bias;
            stddev = endMoments.stddev;
            rmse = endMoments.rmse;
            summary.Fill();
        }
    }
    summary.Write();
}

// 写出方法 data/charge_summary 电荷统计树（direction、metric 0/1/2 与 Bias/SD/RMSE e）。
inline void WriteSeChargeSummary(TDirectory* data, const char* methodName,
                                 const SeValidationStats& stats) {
    data->cd();
    TTree chargeSummary("charge_summary", TString::Format(
        "%s 五层电荷统计；metric 0=Emit,1=Crosstalk,2=Total", methodName).Data());
    int direction = 0;
    int metric = 0;
    int count = 0;
    double bias = 0.;
    double stddev = 0.;
    double rmse = 0.;
    chargeSummary.Branch("direction", &direction);
    chargeSummary.Branch("metric", &metric);
    chargeSummary.Branch("count", &count);
    chargeSummary.Branch("bias_e", &bias);
    chargeSummary.Branch("std_e", &stddev);
    chargeSummary.Branch("rmse_e", &rmse);
    for (int dir = 0; dir < 2; ++dir) {
        for (int metricIndex = 0; metricIndex < 3; ++metricIndex) {
            const std::vector<double>& values =
                metricIndex == 0 ? stats.emitResidual[dir]
                                 : (metricIndex == 1 ? stats.crosstalkResidual[dir]
                                                     : stats.totalResidual[dir]);
            direction = dir;
            metric = metricIndex;
            count = static_cast<int>(values.size());
            const SeMoments moments = ComputeSeMoments(values);
            bias = moments.bias;
            stddev = moments.stddev;
            rmse = moments.rmse;
            chargeSummary.Fill();
        }
    }
    chargeSummary.Write();
}

// 写出方法 data/fit_summary 相对波形残差 RMS 树（direction、strip_count、relative_residual_rms）。
inline void WriteSeFitSummary(TDirectory* data, const char* methodName,
                              const SeValidationStats& stats) {
    data->cd();
    TTree fitSummary("fit_summary", TString::Format("%s 相对波形残差 RMS", methodName).Data());
    int direction = 0;
    Long64_t stripCount = 0;
    double relativeResidualRms = 0.;
    fitSummary.Branch("direction", &direction);
    fitSummary.Branch("strip_count", &stripCount);
    fitSummary.Branch("relative_residual_rms", &relativeResidualRms);
    for (int dir = 0; dir < 2; ++dir) {
        direction = dir;
        stripCount = stats.stripRatioCount[dir];
        relativeResidualRms = stats.stripRatioCount[dir] > 0
                                  ? std::sqrt(stats.stripRatioSquared[dir] /
                                              stats.stripRatioCount[dir])
                                  : 0.;
        fitSummary.Fill();
    }
    fitSummary.Write();
}

// 逐事例输出字段：signed/clipped 位置（mm）、有效与回退标记、五层电荷（e）与相对残差。
struct SeEventResult {
    int xValidSigned = 0;
    int xValidClipped = 0;
    int yValidSigned = 0;
    int yValidClipped = 0;
    int fallbackX = 0;
    int fallbackY = 0;
    double xRecoSigned = 0.;
    double xRecoClipped = 0.;
    double yRecoSigned = 0.;
    double yRecoClipped = 0.;
    double chargeX[kLayers]{};
    double chargeY[kLayers]{};
    double relativeResidualX = 0.;
    double relativeResidualY = 0.;
};

// 由事例方向重建结果填写输出字段；withCharge=false 时电荷与残差保持零。
inline void UpdateSeEventResult(SeEventResult& output, const SeStripReco reco[2],
                                bool withCharge) {
    output.xRecoSigned = reco[0].signedPositionMm;
    output.xRecoClipped = reco[0].clippedPositionMm;
    output.yRecoSigned = reco[1].signedPositionMm;
    output.yRecoClipped = reco[1].clippedPositionMm;
    output.xValidSigned = reco[0].signedValid ? 1 : 0;
    output.xValidClipped = reco[0].clippedValid ? 1 : 0;
    output.yValidSigned = reco[1].signedValid ? 1 : 0;
    output.yValidClipped = reco[1].clippedValid ? 1 : 0;
    output.fallbackX = reco[0].fallback ? 1 : 0;
    output.fallbackY = reco[1].fallback ? 1 : 0;
    if (withCharge) {
        for (int layer = 0; layer < kLayers; ++layer) {
            output.chargeX[layer] = reco[0].charge[layer];
            output.chargeY[layer] = reco[1].charge[layer];
        }
        output.relativeResidualX = reco[0].relativeResidual;
        output.relativeResidualY = reco[1].relativeResidual;
    }
}

// 绑定方法 events 树的输入真值、位置、有效/回退标记与电荷残差分支。
inline void BindSeEventResultBranches(TTree& results, SeValidationEvent& input,
                                      SeEventResult& output, bool withFallback, bool withCharge) {
    results.Branch("event", &input.event);
    results.Branch("layer", &input.layer);
    results.Branch("ne", &input.ne);
    results.Branch("x0_mm", &input.x0);
    results.Branch("y0_mm", &input.y0);
    results.Branch("xe1_mm", &input.xe1);
    results.Branch("ye1_mm", &input.ye1);
    results.Branch("x_reco_signed_mm", &output.xRecoSigned);
    results.Branch("x_reco_clipped_mm", &output.xRecoClipped);
    results.Branch("y_reco_signed_mm", &output.yRecoSigned);
    results.Branch("y_reco_clipped_mm", &output.yRecoClipped);
    results.Branch("x_valid_signed", &output.xValidSigned);
    results.Branch("x_valid_clipped", &output.xValidClipped);
    results.Branch("y_valid_signed", &output.yValidSigned);
    results.Branch("y_valid_clipped", &output.yValidClipped);
    if (withFallback) {
        results.Branch("fallback_X", &output.fallbackX);
        results.Branch("fallback_Y", &output.fallbackY);
    }
    if (withCharge) {
        results.Branch("charge_X", output.chargeX, "charge_X[5]/D");
        results.Branch("charge_Y", output.chargeY, "charge_Y[5]/D");
        results.Branch("relative_residual_X", &output.relativeResidualX);
        results.Branch("relative_residual_Y", &output.relativeResidualY);
    }
}

// 写出方法元数据头：failed 状态、方法名、输入文件与定义文本；responseFile 可为空。
inline void BeginSeMethodData(TDirectory* data, const char* methodName, const char* preparedFile,
                              const char* responseFile, const char* definition) {
    data->cd();
    TNamed("solve_status", "failed").Write();
    TNamed("method_name", methodName).Write();
    TNamed("prepared_file", preparedFile).Write();
    if (responseFile != nullptr)
        TNamed("response_file", responseFile).Write();
    TNamed("definition", definition).Write();
}

// 写出验证事例数、电荷/回退计数，检查写入错误并置 success。
inline bool WriteSeMethodTail(TFile& output, TDirectory* data, const char* methodName,
                              const char* outputFile, Long64_t validationCount, int hasCharge,
                              Long64_t fallbackX, Long64_t fallbackY) {
    data->cd();
    TParameter<Long64_t>("validation_count", validationCount).Write();
    TParameter<int>("has_charge", hasCharge).Write();
    TParameter<Long64_t>("fallback_count_X", fallbackX).Write();
    TParameter<Long64_t>("fallback_count_Y", fallbackY).Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存 " << methodName << " 输出：" << outputFile << '\n';
        return false;
    }
    data->cd();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
    return true;
}
}  // namespace SeStrip

#endif
