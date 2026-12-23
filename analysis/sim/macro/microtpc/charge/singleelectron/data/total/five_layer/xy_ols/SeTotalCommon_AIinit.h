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
    TVectorD vec_x_edges;                              // X 格边界（mm），长度 nx+1
    TVectorD vec_y_edges;                              // Y 格边界（mm），长度 ny+1
    std::vector<std::vector<double>> cell_sparse;  // [ix][iy]，>0.5 表示稀疏回退全局 M
    std::vector<std::vector<double>> cell_gain;    // [ix][iy]，标量增益 g_cell（无量纲）
    std::vector<std::vector<TMatrixD>> cell_m;     // [ix][iy]，分区 5×28 加权 OLS 权重（无量纲）

    // 赋值前按源表维度与矩阵大小调整尺寸，支持默认构造后接收按值返回的网格。
    SeTotalCellGrid& operator=(const SeTotalCellGrid& other) {
        if (this == &other)
            return *this;
        nx = other.nx;
        ny = other.ny;
        vec_x_edges.ResizeTo(other.vec_x_edges.GetNoElements());
        vec_x_edges = other.vec_x_edges;
        vec_y_edges.ResizeTo(other.vec_y_edges.GetNoElements());
        vec_y_edges = other.vec_y_edges;
        cell_sparse = other.cell_sparse;
        cell_gain = other.cell_gain;
        cell_m.assign(nx, std::vector<TMatrixD>(ny));
        for (int ix = 0; ix < nx; ++ix) {
            for (int iy = 0; iy < ny; ++iy) {
                cell_m[ix][iy].ResizeTo(other.cell_m[ix][iy].GetNrows(),
                                       other.cell_m[ix][iy].GetNcols());
                cell_m[ix][iy] = other.cell_m[ix][iy];
            }
        }
        return *this;
    }
};

// 分区落格结果：格号 ix/iy、一维输出编号 cell_index 与稀疏回退标记。
struct SeTotalCellHit {
    int ix = 0;             // X 格号
    int iy = 0;             // Y 格号
    int cell_index = -1;     // cell=iy*nx+ix（输出树编号）
    bool fallback = false;  // true 表示稀疏格回退 global M
};

// 验证事例输入：event、发射层、真值电子数、初始坐标与 28 点总波形。
struct SeTotalValidationInput {
    int event = 0;                  // 事例编号
    int layer = 0;                  // 真实发射层 0..4
    int ne = 0;                     // 真值电子数（e）
    double x0 = 0.;                 // 初始 X 坐标（mm）
    double y0 = 0.;                 // 初始 Y 坐标（mm）
    TVectorD* total_signal_ptr = nullptr;   // 28 点 total_signal（单位电子）
};

// 逐事例输出字段：落格与回退信息、五层重建电荷与残差（e）、总电荷与残差（e）。
struct SeTotalEventResult {
    int cell_index = -1;                 // 分区编号 iy*nx+ix（全局基线 -1）
    int fallback = 0;                   // 1 表示稀疏格回退 global M
    double charge[kLayers]{};           // 五层重建电荷（e）
    double charge_residual[kLayers]{};   // 五层重建电荷减真值（e）
    double total_charge = 0.;            // 五层重建总电荷（e）
    double total_charge_residual = 0.;    // 总重建电荷减 ne（e）

    inline void update(const TVectorD& q, int layer, int ne) {
        total_charge = q.Sum();
        total_charge_residual = total_charge - ne;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
            charge[i_layer] = q(i_layer);
            charge_residual[i_layer] = q(i_layer) - (i_layer == layer ? double(ne) : 0.);
        }
    }
};

// 全量验证事例统计：Emit/Crosstalk/Total 重建与真值矩阵（e）、逐层 Emit 残差（e）及回退数。
struct SeTotalStats {
    TMatrixD emit_reconstructed;       // count×1，发射层重建电荷（e）
    TMatrixD emit_truth;               // count×1，发射层真值 ne（e）
    TMatrixD crosstalk_reconstructed;  // 4*count×1，非发射层重建电荷（e）
    TMatrixD crosstalk_truth;          // 4*count×1，非发射层真值 0（e）
    TMatrixD total_reconstructed;      // count×1，五层重建总电荷（e）
    std::vector<double> layer_emit_residual[kLayers];  // 各真实发射层 Emit 残差（e）
    Long64_t fallback_count = 0;       // 稀疏回退事例数

    explicit SeTotalStats(Long64_t count)
        : emit_reconstructed(count > 0 ? static_cast<int>(count) : 1, 1),
          emit_truth(count > 0 ? static_cast<int>(count) : 1, 1),
          crosstalk_reconstructed(count > 0 ? 4 * static_cast<int>(count) : 1, 1),
          crosstalk_truth(count > 0 ? 4 * static_cast<int>(count) : 1, 1),
          total_reconstructed(count > 0 ? static_cast<int>(count) : 1, 1) {}

    inline void add_event(Long64_t i_evt, const TVectorD& q, int layer, int ne, bool fallback) {
        emit_reconstructed(i_evt, 0) = q(layer);
        emit_truth(i_evt, 0) = ne;
        total_reconstructed(i_evt, 0) = q.Sum();
        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
            if (i_layer != layer) {
                const int i_row = 4 * i_evt + i_layer - (i_layer > layer ? 1 : 0);
                crosstalk_reconstructed(i_row, 0) = q(i_layer);
            }
        }
        layer_emit_residual[layer].push_back(q(layer) - ne);
        if (fallback)
            ++fallback_count;
    }
};

// 汇总日志值：Emit/Crosstalk/Total 的 RMSE（e）与 Total Bias（e）。
struct SeTotalSummaryValues {
    double emit_rmse = 0.;        // Emit RMSE（e）
    double crosstalk_rmse = 0.;   // Crosstalk 合并 RMSE（e）
    double total_bias = 0.;       // Total 均值偏差（e）
    double total_rmse = 0.;       // Total RMSE（e）
};

// 读取 data/global_ols/{A,M}；对象缺失或维度不是 28×5/5×28 时抛异常。
inline SeTotalGlobalModel load_global_model(TFile& response_input) {
    const auto* mat_a_key = response_input.Get<TMatrixD>("data/global_ols/A");
    const auto* mat_m_key = response_input.Get<TMatrixD>("data/global_ols/M");
    if (!mat_a_key || !mat_m_key || mat_a_key->GetNrows() != kSamples || mat_a_key->GetNcols() != kLayers ||
        mat_m_key->GetNrows() != kLayers || mat_m_key->GetNcols() != kSamples) {
        throw std::runtime_error("全局总波形 A/M 缺失或维度不是 28×5/5×28");
    }
    SeTotalGlobalModel model;
    model.A.ResizeTo(kSamples, kLayers);
    model.A = *mat_a_key;
    model.M.ResizeTo(kLayers, kSamples);
    model.M = *mat_m_key;
    return model;
}

// 读取 4×5 分格元数据、稀疏/增益标记与全部 cell_<ix>_<iy>/M，按物理 [ix][iy] 存储；缺失抛异常。
inline SeTotalCellGrid load_cell_grid(TFile& response_input) {
    const auto* nx_param = response_input.Get<TParameter<int>>("data/cell_grid/nx");
    const auto* ny_param = response_input.Get<TParameter<int>>("data/cell_grid/ny");
    const auto* vec_x_edges = response_input.Get<TVectorD>("data/cell_grid/x_edges");
    const auto* vec_y_edges = response_input.Get<TVectorD>("data/cell_grid/y_edges");
    const auto* vec_cell_sparse_key = response_input.Get<TVectorD>("data/cell_grid/cell_sparse");
    const auto* vec_cell_gain_key = response_input.Get<TVectorD>("data/cell_grid/cell_gain");
    if (!nx_param || !ny_param || !vec_x_edges || !vec_y_edges || !vec_cell_sparse_key || !vec_cell_gain_key)
        throw std::runtime_error("cell_grid 缺少边界、稀疏或增益元数据");
    SeTotalCellGrid grid;
    grid.nx = nx_param->GetVal();
    grid.ny = ny_param->GetVal();
    if (grid.nx <= 0 || grid.ny <= 0 || vec_x_edges->GetNoElements() != grid.nx + 1 ||
        vec_y_edges->GetNoElements() != grid.ny + 1 ||
        vec_cell_sparse_key->GetNoElements() != grid.nx * grid.ny ||
        vec_cell_gain_key->GetNoElements() != grid.nx * grid.ny) {
        throw std::runtime_error("cell_grid 分区元数据不一致");
    }
    grid.vec_x_edges.ResizeTo(*vec_x_edges);
    grid.vec_x_edges = *vec_x_edges;
    grid.vec_y_edges.ResizeTo(*vec_y_edges);
    grid.vec_y_edges = *vec_y_edges;
    grid.cell_sparse.assign(grid.nx, std::vector<double>(grid.ny, 0.));
    grid.cell_gain.assign(grid.nx, std::vector<double>(grid.ny, 0.));
    grid.cell_m.assign(grid.nx, std::vector<TMatrixD>(grid.ny));
    for (int iy = 0; iy < grid.ny; ++iy) {
        for (int ix = 0; ix < grid.nx; ++ix) {
            const int cell_index = iy * grid.nx + ix;
            grid.cell_sparse[ix][iy] = (*vec_cell_sparse_key)(cell_index);
            grid.cell_gain[ix][iy] = (*vec_cell_gain_key)(cell_index);
            const auto* mat_m_key =
                response_input.Get<TMatrixD>(TString::Format("data/cell_grid/cell_%d_%d/M", ix, iy));
            if (!mat_m_key || mat_m_key->GetNrows() != kLayers || mat_m_key->GetNcols() != kSamples)
                throw std::runtime_error("cell_grid 格 M 缺失或维度不是 5×28");
            grid.cell_m[ix][iy].ResizeTo(kLayers, kSamples);
            grid.cell_m[ix][iy] = *mat_m_key;
        }
    }
    return grid;
}

// 按 x0/y0 在格边界线性落格并钳位（不折返），返回格号与稀疏回退标记。
inline SeTotalCellHit locate_cell(const SeTotalCellGrid& grid, double x0, double y0) {
    const double x_low = grid.vec_x_edges(0);
    const double x_span = grid.vec_x_edges(grid.nx) - x_low;
    const double y_low = grid.vec_y_edges(0);
    const double y_span = grid.vec_y_edges(grid.ny) - y_low;
    SeTotalCellHit hit;
    hit.ix = std::clamp(static_cast<int>((x0 - x_low) / x_span * grid.nx), 0, grid.nx - 1);
    hit.iy = std::clamp(static_cast<int>((y0 - y_low) / y_span * grid.ny), 0, grid.ny - 1);
    hit.cell_index = hit.iy * grid.nx + hit.ix;
    hit.fallback = grid.cell_sparse[hit.ix][hit.iy] > 0.5;
    return hit;
}

// 纯 OLS 重建：q(5×1,单位 e)=M(5×28)*observed(28×1,单位电子)。
inline TVectorD evaluate_ols(const TMatrixD& mat_m, const TVectorD& vec_observed) {
    return mat_m * vec_observed;
}

// 绑定验证树六个输入分支（奇数验证事例）。
inline void bind_validation(TTree& validation_tree, SeTotalValidationInput& input) {
    validation_tree.SetBranchAddress("event", &input.event);
    validation_tree.SetBranchAddress("layer", &input.layer);
    validation_tree.SetBranchAddress("ne", &input.ne);
    validation_tree.SetBranchAddress("x0", &input.x0);
    validation_tree.SetBranchAddress("y0", &input.y0);
    validation_tree.SetBranchAddress("total_signal", &input.total_signal_ptr);
}

// 绑定输出 events 树 11 个分支，顺序与名称保持旧口径。
inline void bind_event_branches(TTree& events, SeTotalValidationInput& input,
                                     SeTotalEventResult& result) {
    events.Branch("event", &input.event);
    events.Branch("layer", &input.layer);
    events.Branch("ne", &input.ne);
    events.Branch("x0", &input.x0);
    events.Branch("y0", &input.y0);
    events.Branch("cell_index", &result.cell_index);
    events.Branch("fallback", &result.fallback);
    events.Branch("charge", result.charge, "charge[5]/D");
    events.Branch("charge_residual", result.charge_residual, "charge_residual[5]/D");
    events.Branch("total_charge", &result.total_charge);
    events.Branch("total_charge_residual", &result.total_charge_residual);
}

// 写出方法元数据初始块（solve_status=failed 供中断识别）。
inline void begin_method_data(TDirectory* data_directory, const char* method_name, const char* prepared_file,
                                   const char* response_file, Long64_t count, const char* definition) {
    data_directory->cd();
    TNamed("solve_status", "failed").Write();
    TNamed("method_name", method_name).Write();
    TNamed("prepared_file", prepared_file).Write();
    TNamed("response_file", response_file).Write();
    TParameter<Long64_t>("validation_count", count).Write();
    TNamed("definition", definition).Write();
}

// 汇总 9 项 Emit/Crosstalk/Total 指标与 5 层 Emit 统计并写入 data。
inline SeTotalSummaryValues write_summary(TDirectory* data_directory, const SeTotalStats& stats,
                                                Long64_t count) {
    data_directory->cd();
    TVectorD vec_emit_bias(1), vec_emit_sd(1), vec_emit_rmse(1);
    TVectorD vec_crosstalk_bias(1), vec_crosstalk_sd(1), vec_crosstalk_rmse(1);
    TVectorD vec_total_bias(1), vec_total_sd(1), vec_total_rmse(1);
    if (count >= 2) {
        const auto emit_stats = SimAnalysis::SummarizeErrors(stats.emit_reconstructed, stats.emit_truth);
        const auto crosstalk_stats =
            SimAnalysis::SummarizeErrors(stats.crosstalk_reconstructed, stats.crosstalk_truth);
        const auto total_stats = SimAnalysis::SummarizeErrors(stats.total_reconstructed, stats.emit_truth);
        vec_emit_bias(0) = emit_stats.bias(0);
        vec_emit_sd(0) = emit_stats.stddev(0);
        vec_emit_rmse(0) = emit_stats.rmse(0);
        vec_crosstalk_bias(0) = crosstalk_stats.bias(0);
        vec_crosstalk_sd(0) = crosstalk_stats.stddev(0);
        vec_crosstalk_rmse(0) = crosstalk_stats.rmse(0);
        vec_total_bias(0) = total_stats.bias(0);
        vec_total_sd(0) = total_stats.stddev(0);
        vec_total_rmse(0) = total_stats.rmse(0);
    } else if (count == 1) {
        const auto crosstalk_stats =
            SimAnalysis::SummarizeErrors(stats.crosstalk_reconstructed, stats.crosstalk_truth);
        vec_emit_bias(0) = stats.emit_reconstructed(0, 0) - stats.emit_truth(0, 0);
        vec_emit_sd(0) = 0.;
        vec_emit_rmse(0) = std::abs(vec_emit_bias(0));
        vec_crosstalk_bias(0) = crosstalk_stats.bias(0);
        vec_crosstalk_sd(0) = crosstalk_stats.stddev(0);
        vec_crosstalk_rmse(0) = crosstalk_stats.rmse(0);
        vec_total_bias(0) = stats.total_reconstructed(0, 0) - stats.emit_truth(0, 0);
        vec_total_sd(0) = 0.;
        vec_total_rmse(0) = std::abs(vec_total_bias(0));
    } else {
        vec_emit_bias(0) = 0.;
        vec_emit_sd(0) = 0.;
        vec_emit_rmse(0) = 0.;
        vec_crosstalk_bias(0) = 0.;
        vec_crosstalk_sd(0) = 0.;
        vec_crosstalk_rmse(0) = 0.;
        vec_total_bias(0) = 0.;
        vec_total_sd(0) = 0.;
        vec_total_rmse(0) = 0.;
    }
    vec_emit_bias.Write("emit_bias");
    vec_emit_sd.Write("emit_sd");
    vec_emit_rmse.Write("emit_rmse");
    vec_crosstalk_bias.Write("crosstalk_bias");
    vec_crosstalk_sd.Write("crosstalk_sd");
    vec_crosstalk_rmse.Write("crosstalk_rmse");
    vec_total_bias.Write("total_bias");
    vec_total_sd.Write("total_sd");
    vec_total_rmse.Write("total_rmse");
    // 【定义】layer_emit_* 为 5 维 TVectorD，按真实发射层 0..4 分别统计 Emit 残差；
    // 缺失层写 0，单事例层 sd=0。
    TVectorD vec_layer_emit_bias(kLayers), vec_layer_emit_sd(kLayers), vec_layer_emit_rmse(kLayers);
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        const int layer_count = static_cast<int>(stats.layer_emit_residual[i_layer].size());
        if (layer_count == 0) {
            vec_layer_emit_bias(i_layer) = 0.;
            vec_layer_emit_sd(i_layer) = 0.;
            vec_layer_emit_rmse(i_layer) = 0.;
            continue;
        }
        if (layer_count == 1) {
            const double residual_value = stats.layer_emit_residual[i_layer][0];
            vec_layer_emit_bias(i_layer) = residual_value;
            vec_layer_emit_sd(i_layer) = 0.;
            vec_layer_emit_rmse(i_layer) = std::abs(residual_value);
            continue;
        }
        TMatrixD mat_layer_residuals(layer_count, 1);
        TMatrixD mat_layer_truth(layer_count, 1);
        for (int i_row = 0; i_row < layer_count; ++i_row)
            mat_layer_residuals(i_row, 0) = stats.layer_emit_residual[i_layer][i_row];
        const auto layer_stats = SimAnalysis::SummarizeErrors(mat_layer_residuals, mat_layer_truth);
        vec_layer_emit_bias(i_layer) = layer_stats.bias(0);
        vec_layer_emit_sd(i_layer) = layer_stats.stddev(0);
        vec_layer_emit_rmse(i_layer) = layer_stats.rmse(0);
    }
    vec_layer_emit_bias.Write("layer_emit_bias");
    vec_layer_emit_sd.Write("layer_emit_sd");
    vec_layer_emit_rmse.Write("layer_emit_rmse");
    SeTotalSummaryValues summary_values;
    summary_values.emit_rmse = vec_emit_rmse(0);
    summary_values.crosstalk_rmse = vec_crosstalk_rmse(0);
    summary_values.total_bias = vec_total_bias(0);
    summary_values.total_rmse = vec_total_rmse(0);
    return summary_values;
}

// 写 fallback_count、events 树与日志，检查写错误后置 solve_status=success。
inline bool finish_output(TFile& output, TDirectory* data_directory, TTree& events,
                                const SeTotalStats& stats, const char* method_name,
                                const char* output_file, Long64_t count,
                                const SeTotalSummaryValues& summary) {
    data_directory->cd();
    TParameter<Long64_t>("fallback_count", stats.fallback_count).Write();
    events.Write();
    data_directory->cd();
    std::cout << TString::Format(
        "[%s] count=%lld EmitRMSE=%.4f XtalkRMSE=%.4f TotalBias=%.4f TotalRMSE=%.4f e\n",
        method_name, static_cast<long long>(count), summary.emit_rmse, summary.crosstalk_rmse,
        summary.total_bias, summary.total_rmse);
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存五层 xy OLS 重建结果：" << output_file << '\n';
        return false;
    }
    data_directory->cd();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
    return true;
}
}  // namespace SeTotal

#endif
