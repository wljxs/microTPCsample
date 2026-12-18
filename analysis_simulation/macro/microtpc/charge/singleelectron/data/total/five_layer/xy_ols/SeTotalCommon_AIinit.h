#ifndef SE_TOTAL_COMMON_AIINIT_H
#define SE_TOTAL_COMMON_AIINIT_H

#include "../../../../../../../../pubilc/MatrixUtils.h"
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
#include <stdexcept>
#include <vector>

namespace SeTotal {
constexpr int kSamples = 28;
constexpr int kLayers = 5;

// 单电子总波形全局响应：A 为每层单位电子 28 点波形，M 为加权 OLS 权重。
struct SeTotalGlobalModel {
    TMatrixD A;  // 28×5，行=25 ns 采样 j=0..27，列=层 l=0..4（单位电子响应）
    TMatrixD M;  // 5×28，行=层 l=0..4，列=采样 j=0..27（无量纲）

    // 赋值前按源矩阵维度调整尺寸，支持默认构造后接收按值返回的模型。
    SeTotalGlobalModel& operator=(const SeTotalGlobalModel& other) {
        if (this == &other)
            return *this;
        A.ResizeTo(other.A.GetNrows(), other.A.GetNcols());
        A = other.A;
        M.ResizeTo(other.M.GetNrows(), other.M.GetNcols());
        M = other.M;
        return *this;
    }
};

// 单电子总波形 4×5 分区响应：格边界（mm）、稀疏/增益标记与物理 [ix][iy] 格 M(5×28)。
struct SeTotalCellGrid {
    int nx = 0;                                   // X 方向格数
    int ny = 0;                                   // Y 方向格数
    TVectorD xEdges;                              // X 格边界（mm），长度 nx+1
    TVectorD yEdges;                              // Y 格边界（mm），长度 ny+1
    std::vector<std::vector<double>> cellSparse;  // [ix][iy]，>0.5 表示稀疏回退全局 M
    std::vector<std::vector<double>> cellGain;    // [ix][iy]，标量增益 g_cell（无量纲）
    std::vector<std::vector<TMatrixD>> cellM;     // [ix][iy]，分区 5×28 加权 OLS 权重（无量纲）

    // 赋值前按源表维度与矩阵大小调整尺寸，支持默认构造后接收按值返回的网格。
    SeTotalCellGrid& operator=(const SeTotalCellGrid& other) {
        if (this == &other)
            return *this;
        nx = other.nx;
        ny = other.ny;
        xEdges.ResizeTo(other.xEdges.GetNoElements());
        xEdges = other.xEdges;
        yEdges.ResizeTo(other.yEdges.GetNoElements());
        yEdges = other.yEdges;
        cellSparse = other.cellSparse;
        cellGain = other.cellGain;
        cellM.assign(nx, std::vector<TMatrixD>(ny));
        for (int ix = 0; ix < nx; ++ix) {
            for (int iy = 0; iy < ny; ++iy) {
                cellM[ix][iy].ResizeTo(other.cellM[ix][iy].GetNrows(),
                                       other.cellM[ix][iy].GetNcols());
                cellM[ix][iy] = other.cellM[ix][iy];
            }
        }
        return *this;
    }
};

// 分区落格结果：格号 ix/iy、一维输出编号 cellIndex 与稀疏回退标记。
struct SeTotalCellHit {
    int ix = 0;             // X 格号
    int iy = 0;             // Y 格号
    int cellIndex = -1;     // cell=iy*nx+ix（输出树编号）
    bool fallback = false;  // true 表示稀疏格回退 global M
};

// 验证事例输入：event、发射层、真值电子数、初始坐标与 28 点总波形。
struct SeTotalValidationInput {
    int event = 0;                  // 事例编号
    int layer = 0;                  // 真实发射层 0..4
    int ne = 0;                     // 真值电子数（e）
    double x0 = 0.;                 // 初始 X 坐标（mm）
    double y0 = 0.;                 // 初始 Y 坐标（mm）
    TVectorD* observed = nullptr;   // 28 点 total_signal（单位电子）
};

// 逐事例输出字段：落格与回退信息、五层重建电荷与残差（e）、总电荷与残差（e）。
struct SeTotalEventResult {
    int cellIndex = -1;                 // 分区编号 iy*nx+ix（全局基线 -1）
    int fallback = 0;                   // 1 表示稀疏格回退 global M
    double charge[kLayers]{};           // 五层重建电荷（e）
    double chargeResidual[kLayers]{};   // 五层重建电荷减真值（e）
    double totalCharge = 0.;            // 五层重建总电荷（e）
    double totalChargeResidual = 0.;    // 总重建电荷减 ne（e）

    inline void Update(const TVectorD& q, int layer, int ne) {
        totalCharge = q.Sum();
        totalChargeResidual = totalCharge - ne;
        for (int readout = 0; readout < kLayers; ++readout) {
            charge[readout] = q(readout);
            chargeResidual[readout] = q(readout) - (readout == layer ? double(ne) : 0.);
        }
    }
};

// 全量验证事例统计：Emit/Crosstalk/Total 重建与真值矩阵（e）、逐层 Emit 残差（e）及回退数。
struct SeTotalStats {
    TMatrixD emitReconstructed;       // count×1，发射层重建电荷（e）
    TMatrixD emitTruth;               // count×1，发射层真值 ne（e）
    TMatrixD crosstalkReconstructed;  // 4*count×1，非发射层重建电荷（e）
    TMatrixD crosstalkTruth;          // 4*count×1，非发射层真值 0（e）
    TMatrixD totalReconstructed;      // count×1，五层重建总电荷（e）
    std::vector<double> layerEmitResidual[kLayers];  // 各真实发射层 Emit 残差（e）
    Long64_t fallbackCount = 0;       // 稀疏回退事例数

    explicit SeTotalStats(Long64_t count)
        : emitReconstructed(count > 0 ? static_cast<int>(count) : 1, 1),
          emitTruth(count > 0 ? static_cast<int>(count) : 1, 1),
          crosstalkReconstructed(count > 0 ? 4 * static_cast<int>(count) : 1, 1),
          crosstalkTruth(count > 0 ? 4 * static_cast<int>(count) : 1, 1),
          totalReconstructed(count > 0 ? static_cast<int>(count) : 1, 1) {}

    inline void AddEvent(Long64_t entry, const TVectorD& q, int layer, int ne, bool fallback) {
        emitReconstructed(entry, 0) = q(layer);
        emitTruth(entry, 0) = ne;
        totalReconstructed(entry, 0) = q.Sum();
        for (int readout = 0; readout < kLayers; ++readout) {
            if (readout != layer) {
                const int row = 4 * entry + readout - (readout > layer ? 1 : 0);
                crosstalkReconstructed(row, 0) = q(readout);
            }
        }
        layerEmitResidual[layer].push_back(q(layer) - ne);
        if (fallback)
            ++fallbackCount;
    }
};

// 汇总日志值：Emit/Crosstalk/Total 的 RMSE（e）与 Total Bias（e）。
struct SeTotalSummaryValues {
    double emitRmse = 0.;        // Emit RMSE（e）
    double crosstalkRmse = 0.;   // Crosstalk 合并 RMSE（e）
    double totalBias = 0.;       // Total 均值偏差（e）
    double totalRmse = 0.;       // Total RMSE（e）
};

// 读取 data/global_ols/{A,M}；对象缺失或维度不是 28×5/5×28 时抛异常。
inline SeTotalGlobalModel LoadSeTotalGlobal(TFile& response) {
    const auto* matrixA = response.Get<TMatrixD>("data/global_ols/A");
    const auto* matrixM = response.Get<TMatrixD>("data/global_ols/M");
    if (!matrixA || !matrixM || matrixA->GetNrows() != kSamples || matrixA->GetNcols() != kLayers ||
        matrixM->GetNrows() != kLayers || matrixM->GetNcols() != kSamples) {
        throw std::runtime_error("全局总波形 A/M 缺失或维度不是 28×5/5×28");
    }
    SeTotalGlobalModel model;
    model.A.ResizeTo(kSamples, kLayers);
    model.A = *matrixA;
    model.M.ResizeTo(kLayers, kSamples);
    model.M = *matrixM;
    return model;
}

// 读取 4×5 分格元数据、稀疏/增益标记与全部 cell_<ix>_<iy>/M，按物理 [ix][iy] 存储；缺失抛异常。
inline SeTotalCellGrid LoadSeTotalGrid(TFile& response) {
    const auto* nxParam = response.Get<TParameter<int>>("data/cell_grid/nx");
    const auto* nyParam = response.Get<TParameter<int>>("data/cell_grid/ny");
    const auto* xEdges = response.Get<TVectorD>("data/cell_grid/x_edges");
    const auto* yEdges = response.Get<TVectorD>("data/cell_grid/y_edges");
    const auto* sparseVec = response.Get<TVectorD>("data/cell_grid/cell_sparse");
    const auto* gainVec = response.Get<TVectorD>("data/cell_grid/cell_gain");
    if (!nxParam || !nyParam || !xEdges || !yEdges || !sparseVec || !gainVec)
        throw std::runtime_error("cell_grid 缺少边界、稀疏或增益元数据");
    SeTotalCellGrid grid;
    grid.nx = nxParam->GetVal();
    grid.ny = nyParam->GetVal();
    if (grid.nx <= 0 || grid.ny <= 0 || xEdges->GetNoElements() != grid.nx + 1 ||
        yEdges->GetNoElements() != grid.ny + 1 ||
        sparseVec->GetNoElements() != grid.nx * grid.ny ||
        gainVec->GetNoElements() != grid.nx * grid.ny) {
        throw std::runtime_error("cell_grid 分区元数据不一致");
    }
    grid.xEdges.ResizeTo(*xEdges);
    grid.xEdges = *xEdges;
    grid.yEdges.ResizeTo(*yEdges);
    grid.yEdges = *yEdges;
    grid.cellSparse.assign(grid.nx, std::vector<double>(grid.ny, 0.));
    grid.cellGain.assign(grid.nx, std::vector<double>(grid.ny, 0.));
    grid.cellM.assign(grid.nx, std::vector<TMatrixD>(grid.ny));
    for (int iy = 0; iy < grid.ny; ++iy) {
        for (int ix = 0; ix < grid.nx; ++ix) {
            const int cell = iy * grid.nx + ix;
            grid.cellSparse[ix][iy] = (*sparseVec)(cell);
            grid.cellGain[ix][iy] = (*gainVec)(cell);
            const auto* matrixM =
                response.Get<TMatrixD>(TString::Format("data/cell_grid/cell_%d_%d/M", ix, iy));
            if (!matrixM || matrixM->GetNrows() != kLayers || matrixM->GetNcols() != kSamples)
                throw std::runtime_error("cell_grid 格 M 缺失或维度不是 5×28");
            grid.cellM[ix][iy].ResizeTo(kLayers, kSamples);
            grid.cellM[ix][iy] = *matrixM;
        }
    }
    return grid;
}

// 按 x0/y0 在格边界线性落格并钳位（不折返），返回格号与稀疏回退标记。
inline SeTotalCellHit LocateSeTotalCell(const SeTotalCellGrid& grid, double x0, double y0) {
    const double xLow = grid.xEdges(0);
    const double xSpan = grid.xEdges(grid.nx) - xLow;
    const double yLow = grid.yEdges(0);
    const double ySpan = grid.yEdges(grid.ny) - yLow;
    SeTotalCellHit hit;
    hit.ix = std::clamp(static_cast<int>((x0 - xLow) / xSpan * grid.nx), 0, grid.nx - 1);
    hit.iy = std::clamp(static_cast<int>((y0 - yLow) / ySpan * grid.ny), 0, grid.ny - 1);
    hit.cellIndex = hit.iy * grid.nx + hit.ix;
    hit.fallback = grid.cellSparse[hit.ix][hit.iy] > 0.5;
    return hit;
}

// 纯 OLS 重建：q(5×1,单位 e)=M(5×28)*observed(28×1,单位电子)。
inline TVectorD EvaluateSeTotalOls(const TMatrixD& matrixM, const TVectorD& observed) {
    return matrixM * observed;
}

// 绑定验证树六个输入分支（奇数验证事例）。
inline void BindSeTotalValidation(TTree& validation, SeTotalValidationInput& input) {
    validation.SetBranchAddress("event", &input.event);
    validation.SetBranchAddress("layer", &input.layer);
    validation.SetBranchAddress("ne", &input.ne);
    validation.SetBranchAddress("x0", &input.x0);
    validation.SetBranchAddress("y0", &input.y0);
    validation.SetBranchAddress("total_signal", &input.observed);
}

// 绑定输出 events 树 11 个分支，顺序与名称保持旧口径。
inline void BindSeTotalEventBranches(TTree& events, SeTotalValidationInput& input,
                                     SeTotalEventResult& result) {
    events.Branch("event", &input.event);
    events.Branch("layer", &input.layer);
    events.Branch("ne", &input.ne);
    events.Branch("x0", &input.x0);
    events.Branch("y0", &input.y0);
    events.Branch("cell_index", &result.cellIndex);
    events.Branch("fallback", &result.fallback);
    events.Branch("charge", result.charge, "charge[5]/D");
    events.Branch("charge_residual", result.chargeResidual, "charge_residual[5]/D");
    events.Branch("total_charge", &result.totalCharge);
    events.Branch("total_charge_residual", &result.totalChargeResidual);
}

// 写出方法元数据初始块（solve_status=failed 供中断识别）。
inline void BeginSeTotalMethodData(TDirectory* data, const char* methodName, const char* preparedFile,
                                   const char* responseFile, Long64_t count, const char* definition) {
    data->cd();
    TNamed("solve_status", "failed").Write();
    TNamed("method_name", methodName).Write();
    TNamed("prepared_file", preparedFile).Write();
    TNamed("response_file", responseFile).Write();
    TParameter<Long64_t>("validation_count", count).Write();
    TNamed("definition", definition).Write();
}

// 汇总 9 项 Emit/Crosstalk/Total 指标与 5 层 Emit 统计并写入 data。
inline SeTotalSummaryValues WriteSeTotalSummary(TDirectory* data, const SeTotalStats& stats,
                                                Long64_t count) {
    data->cd();
    TVectorD emitBias(1), emitSd(1), emitRmse(1);
    TVectorD crosstalkBias(1), crosstalkSd(1), crosstalkRmse(1);
    TVectorD totalBias(1), totalSd(1), totalRmse(1);
    if (count >= 2) {
        const auto emitStats = SimAnalysis::SummarizeErrors(stats.emitReconstructed, stats.emitTruth);
        const auto crosstalkStats =
            SimAnalysis::SummarizeErrors(stats.crosstalkReconstructed, stats.crosstalkTruth);
        const auto totalStats = SimAnalysis::SummarizeErrors(stats.totalReconstructed, stats.emitTruth);
        emitBias(0) = emitStats.bias(0);
        emitSd(0) = emitStats.stddev(0);
        emitRmse(0) = emitStats.rmse(0);
        crosstalkBias(0) = crosstalkStats.bias(0);
        crosstalkSd(0) = crosstalkStats.stddev(0);
        crosstalkRmse(0) = crosstalkStats.rmse(0);
        totalBias(0) = totalStats.bias(0);
        totalSd(0) = totalStats.stddev(0);
        totalRmse(0) = totalStats.rmse(0);
    } else if (count == 1) {
        const auto crosstalkStats =
            SimAnalysis::SummarizeErrors(stats.crosstalkReconstructed, stats.crosstalkTruth);
        emitBias(0) = stats.emitReconstructed(0, 0) - stats.emitTruth(0, 0);
        emitSd(0) = 0.;
        emitRmse(0) = std::abs(emitBias(0));
        crosstalkBias(0) = crosstalkStats.bias(0);
        crosstalkSd(0) = crosstalkStats.stddev(0);
        crosstalkRmse(0) = crosstalkStats.rmse(0);
        totalBias(0) = stats.totalReconstructed(0, 0) - stats.emitTruth(0, 0);
        totalSd(0) = 0.;
        totalRmse(0) = std::abs(totalBias(0));
    } else {
        emitBias(0) = 0.;
        emitSd(0) = 0.;
        emitRmse(0) = 0.;
        crosstalkBias(0) = 0.;
        crosstalkSd(0) = 0.;
        crosstalkRmse(0) = 0.;
        totalBias(0) = 0.;
        totalSd(0) = 0.;
        totalRmse(0) = 0.;
    }
    emitBias.Write("emit_bias");
    emitSd.Write("emit_sd");
    emitRmse.Write("emit_rmse");
    crosstalkBias.Write("crosstalk_bias");
    crosstalkSd.Write("crosstalk_sd");
    crosstalkRmse.Write("crosstalk_rmse");
    totalBias.Write("total_bias");
    totalSd.Write("total_sd");
    totalRmse.Write("total_rmse");
    // 【定义】layer_emit_* 为 5 维 TVectorD，按真实发射层 0..4 分别统计 Emit 残差；
    // 缺失层写 0，单事例层 sd=0。
    TVectorD layerEmitBias(kLayers), layerEmitSd(kLayers), layerEmitRmse(kLayers);
    for (int readout = 0; readout < kLayers; ++readout) {
        const int layerCount = static_cast<int>(stats.layerEmitResidual[readout].size());
        if (layerCount == 0) {
            layerEmitBias(readout) = 0.;
            layerEmitSd(readout) = 0.;
            layerEmitRmse(readout) = 0.;
            continue;
        }
        if (layerCount == 1) {
            const double residual = stats.layerEmitResidual[readout][0];
            layerEmitBias(readout) = residual;
            layerEmitSd(readout) = 0.;
            layerEmitRmse(readout) = std::abs(residual);
            continue;
        }
        TMatrixD layerReconstructed(layerCount, 1);
        TMatrixD layerTruth(layerCount, 1);
        for (int row = 0; row < layerCount; ++row)
            layerReconstructed(row, 0) = stats.layerEmitResidual[readout][row];
        const auto layerStats = SimAnalysis::SummarizeErrors(layerReconstructed, layerTruth);
        layerEmitBias(readout) = layerStats.bias(0);
        layerEmitSd(readout) = layerStats.stddev(0);
        layerEmitRmse(readout) = layerStats.rmse(0);
    }
    layerEmitBias.Write("layer_emit_bias");
    layerEmitSd.Write("layer_emit_sd");
    layerEmitRmse.Write("layer_emit_rmse");
    SeTotalSummaryValues values;
    values.emitRmse = emitRmse(0);
    values.crosstalkRmse = crosstalkRmse(0);
    values.totalBias = totalBias(0);
    values.totalRmse = totalRmse(0);
    return values;
}

// 写 fallback_count、events 树与日志，检查写错误后置 solve_status=success。
inline bool FinishSeTotalOutput(TFile& output, TDirectory* data, TTree& events,
                                const SeTotalStats& stats, const char* methodName,
                                const char* outputFile, Long64_t count,
                                const SeTotalSummaryValues& summary) {
    data->cd();
    TParameter<Long64_t>("fallback_count", stats.fallbackCount).Write();
    events.Write();
    data->cd();
    std::cout << TString::Format(
        "[%s] count=%lld EmitRMSE=%.4f XtalkRMSE=%.4f TotalBias=%.4f TotalRMSE=%.4f e\n",
        methodName, static_cast<long long>(count), summary.emitRmse, summary.crosstalkRmse,
        summary.totalBias, summary.totalRmse);
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存五层 xy OLS 重建结果：" << outputFile << '\n';
        return false;
    }
    data->cd();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
    return true;
}
}  // namespace SeTotal

#endif
