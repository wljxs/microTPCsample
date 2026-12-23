#ifndef TRACK1_STRIP_OLS_STRIP_NORMAL_TEMPLATE_AIINIT_H
#define TRACK1_STRIP_OLS_STRIP_NORMAL_TEMPLATE_AIINIT_H

#include "../../../../../../../pubilc/MatrixUtils.h"
#include <TFile.h>
#include <TMatrixD.h>
#include <TString.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace Track1StripOls {
constexpr int kNLayers = 5;
constexpr int kNSamples = 28;
constexpr int kSignalSamples = 27;
constexpr int kTemplateSamples5ns = 140;

// 单读出条 2D 模板：du/v 边界与中心（mm）及物理 TMatrixD[iu][iv] 的 A(27×5)/M(5×27) 响应。
struct StripNormalTemplate {
    std::vector<double> vec_du_edges;                  // Δu 格边界（mm），长度 nu+1
    std::vector<double> vec_v_edges;                   // v 格边界（mm），长度 nv+1
    std::vector<double> vec_du_centers;                // Δu 格中心（mm），长度 nu
    std::vector<std::vector<TMatrixD>> mat_cell_a;     // [iu][iv]，27×5 响应 A（无量纲）
    std::vector<std::vector<TMatrixD>> mat_cell_m;     // [iu][iv]，5×27 加权最小二乘 M（无量纲）
};

// 读取 data/global_<axis>/wave5ns(140×5)，返回 m=5*j（j=1..27）采样的 27×5 全局 A。
inline TMatrixD load_global_a25ns(TFile& template_file, const char* axis) {
    const TString axis_name(axis);
    if (axis_name != "X" && axis_name != "Y")
        throw std::runtime_error("全局模板方向名必须为 X 或 Y");
    const TString name = TString::Format("data/global_%s/wave5ns", axis);
    const auto* wave = template_file.Get<TMatrixD>(name.Data());
    if (!wave || wave->GetNrows() != kTemplateSamples5ns || wave->GetNcols() != kNLayers)
        throw std::runtime_error("全局 5 ns 模板缺失或维度不是 140×5");
    TMatrixD mat_global_a(kSignalSamples, kNLayers);
    for (int i_row = 0; i_row < kSignalSamples; ++i_row) {
        for (int i_layer = 0; i_layer < kNLayers; ++i_layer)
            mat_global_a(i_row, i_layer) = (*wave)(5 * (i_row + 1), i_layer);
    }
    return mat_global_a;
}

// 由全局 A(27×5) 与 V=I27 调 SimAnalysis::Whiten 预计算全局 M(5×27)。
inline TMatrixD load_global_m25ns(TFile& template_file, const char* axis) {
    const TMatrixD mat_global_a = load_global_a25ns(template_file, axis);
    TMatrixD unit_v(kSignalSamples, kSignalSamples);
    for (int i_sample = 0; i_sample < kSignalSamples; ++i_sample)
        unit_v(i_sample, i_sample) = 1.;
    return SimAnalysis::Whiten(mat_global_a, unit_v).M;
}

// 读取 data/strip_layer_<axis> 的 du/v 边界与全部 cell_<iu>_<iv>/wave5ns(140×5)，
// 返回 duCenters 与 m=5*j（j=1..27）采样的 27×5 cellA[iu][iv]；对象缺失或维度错误抛异常。
inline StripNormalTemplate load_strip_layer_a25ns(TFile& template_file, const char* axis) {
    const TString axis_name(axis);
    if (axis_name != "X" && axis_name != "Y")
        throw std::runtime_error("条层模板方向名必须为 X 或 Y");
    const TString prefix = TString::Format("data/strip_layer_%s/", axis);
    const auto* vec_du_edges = template_file.Get<TVectorD>((prefix + "du_edges").Data());
    const auto* vec_v_edges = template_file.Get<TVectorD>((prefix + "v_edges").Data());
    if (!vec_du_edges || !vec_v_edges || vec_du_edges->GetNoElements() < 2 || vec_v_edges->GetNoElements() < 2)
        throw std::runtime_error("条层模板缺少 du/v 边界");
    const int nu = static_cast<int>(vec_du_edges->GetNoElements()) - 1;
    const int nv = static_cast<int>(vec_v_edges->GetNoElements()) - 1;
    StripNormalTemplate grid;
    grid.vec_du_edges.resize(nu + 1);
    for (int i_u = 0; i_u <= nu; ++i_u)
        grid.vec_du_edges[i_u] = (*vec_du_edges)(i_u);
    grid.vec_v_edges.resize(nv + 1);
    for (int i_v = 0; i_v <= nv; ++i_v)
        grid.vec_v_edges[i_v] = (*vec_v_edges)(i_v);
    grid.vec_du_centers.resize(nu);
    for (int i_u = 0; i_u < nu; ++i_u)
        grid.vec_du_centers[i_u] = 0.5 * (grid.vec_du_edges[i_u] + grid.vec_du_edges[i_u + 1]);
    grid.mat_cell_a.resize(nu);
    for (int i_u = 0; i_u < nu; ++i_u) {
        grid.mat_cell_a[i_u].resize(nv);
        for (int i_v = 0; i_v < nv; ++i_v) {
            const TString cell_name = prefix + TString::Format("cell_%d_%d/wave5ns", i_u, i_v);
            const auto* cell_wave = template_file.Get<TMatrixD>(cell_name.Data());
            if (!cell_wave || cell_wave->GetNrows() != kTemplateSamples5ns ||
                cell_wave->GetNcols() != kNLayers) {
                throw std::runtime_error("条层模板 cell 波形缺失或维度不是 140×5");
            }
            grid.mat_cell_a[i_u][i_v].ResizeTo(kSignalSamples, kNLayers);
            for (int i_row = 0; i_row < kSignalSamples; ++i_row) {
                for (int i_layer = 0; i_layer < kNLayers; ++i_layer)
                    grid.mat_cell_a[i_u][i_v](i_row, i_layer) = (*cell_wave)(5 * (i_row + 1), i_layer);
            }
        }
    }
    return grid;
}

// 由条层 A(27×5) 与 V=I27 调 SimAnalysis::Whiten 预计算全部 cellM[iu][iv](5×27)。
inline StripNormalTemplate load_strip_layer_m25ns(TFile& template_file, const char* axis) {
    StripNormalTemplate grid = load_strip_layer_a25ns(template_file, axis);
    TMatrixD unit_v(kSignalSamples, kSignalSamples);
    for (int i_sample = 0; i_sample < kSignalSamples; ++i_sample)
        unit_v(i_sample, i_sample) = 1.;
    grid.mat_cell_m.resize(grid.mat_cell_a.size());
    for (size_t i_u = 0; i_u < grid.mat_cell_a.size(); ++i_u) {
        grid.mat_cell_m[i_u].resize(grid.mat_cell_a[i_u].size());
        for (size_t i_v = 0; i_v < grid.mat_cell_a[i_u].size(); ++i_v) {
            const TMatrixD matrix_m = SimAnalysis::Whiten(grid.mat_cell_a[i_u][i_v], unit_v).M;
            grid.mat_cell_m[i_u][i_v].ResizeTo(kNLayers, kSignalSamples);
            grid.mat_cell_m[i_u][i_v] = matrix_m;
        }
    }
    return grid;
}

// Δu 格支持半宽（mm），取 duEdges 首尾差的一半。
inline double normal_du_half_mm(const StripNormalTemplate& grid) {
    const int nu = static_cast<int>(grid.vec_du_edges.size()) - 1;
    return 0.5 * (grid.vec_du_edges[nu] - grid.vec_du_edges[0]);
}

// 由 Δu（mm）查 duEdges 格号并钳到 [0,nu-1]。
inline int normal_du_cell_index(const StripNormalTemplate& grid, double delta_u) {
    const int nu = static_cast<int>(grid.vec_du_edges.size()) - 1;
    const double du_min = grid.vec_du_edges[0];
    const double du_max = grid.vec_du_edges[nu];
    return std::clamp(
        static_cast<int>(std::floor((delta_u - du_min) / (du_max - du_min) * nu)), 0, nu - 1);
}

// 将正交坐标 v（mm）按 vMin..vMax 周期折叠后由 vEdges 得 iv 并钳到 [0,nv-1]。
inline int normal_fold_v_index(const StripNormalTemplate& grid, double v) {
    const int nv = static_cast<int>(grid.vec_v_edges.size()) - 1;
    const double v_min = grid.vec_v_edges[0];
    const double v_max = grid.vec_v_edges[nv];
    const double v_period = v_max - v_min;
    const double v_raw = v - v_min;
    const double v_fold = v_min + (v_raw - v_period * std::floor(v_raw / v_period));
    return std::clamp(
        static_cast<int>(std::floor((v_fold - v_min) / (v_max - v_min) * nv)), 0, nv - 1);
}

// 对 Δu（mm）在格中心间线性插值同 iv 相邻格 A(27×5)，超出端点钳到端格；
// 返回 A_interp=(1-f)A_left+fA_right（无量纲），v（mm）按周期折叠定 iv。
inline TMatrixD eval_interp_a25ns(const StripNormalTemplate& grid, double delta_u, double v) {
    const int nu = static_cast<int>(grid.vec_du_centers.size());
    const int i_v = normal_fold_v_index(grid, v);
    int left_cell = 0;
    if (delta_u >= grid.vec_du_centers[nu - 1]) {
        left_cell = nu - 1;
    } else if (delta_u > grid.vec_du_centers[0]) {
        while (left_cell + 1 < nu && delta_u > grid.vec_du_centers[left_cell + 1])
            ++left_cell;
    }
    int right_cell = left_cell;
    double fraction = 0.;
    if (delta_u > grid.vec_du_centers[0] && delta_u < grid.vec_du_centers[nu - 1]) {
        right_cell = left_cell + 1;
        fraction = (delta_u - grid.vec_du_centers[left_cell]) /
                   (grid.vec_du_centers[right_cell] - grid.vec_du_centers[left_cell]);
    }
    const TMatrixD& left_matrix = grid.mat_cell_a[left_cell][i_v];
    const TMatrixD& right_matrix = grid.mat_cell_a[right_cell][i_v];
    TMatrixD interpolated(kSignalSamples, kNLayers);
    for (int i_row = 0; i_row < kSignalSamples; ++i_row) {
        for (int i_layer = 0; i_layer < kNLayers; ++i_layer) {
            interpolated(i_row, i_layer) = (1. - fraction) * left_matrix(i_row, i_layer) +
                                       fraction * right_matrix(i_row, i_layer);
        }
    }
    return interpolated;
}
}  // namespace Track1StripOls

#endif
