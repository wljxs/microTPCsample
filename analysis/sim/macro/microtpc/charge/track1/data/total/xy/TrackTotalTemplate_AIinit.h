#ifndef TRACK_TOTAL_TEMPLATE_AIINIT_H
#define TRACK_TOTAL_TEMPLATE_AIINIT_H

#include <TFile.h>
#include <TMatrixD.h>
#include <TParameter.h>
#include <TString.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace TrackTotalOls {
constexpr int kSamples = 28;
constexpr int kLayers = 5;
constexpr int kSamples5ns = 140;
constexpr int kSegments = 100;
constexpr double kDt5ns = 5.0;

// 整层 25 ns 响应网格：全局 A/M、周期格边界（mm）、稀疏/增益标记与物理 [ix][iy] 格 A/M。
struct TotalCellGrid {
    TMatrixD mat_global_a;   // 28×5，全局单位电子响应（无量纲）
    TMatrixD mat_global_m;   // 5×28，全局加权 OLS 权重（无量纲）
    int nx = 0;         // X 方向格数
    int ny = 0;         // Y 方向格数
    TVectorD vec_x_edges;    // X 格边界（mm），长度 nx+1
    TVectorD vec_y_edges;    // Y 格边界（mm），长度 ny+1
    std::vector<std::vector<double>> mat_cell_sparse;  // [ix][iy]，>0.5 表示稀疏回退全局
    std::vector<std::vector<double>> mat_cell_gain;    // [ix][iy]，标量增益 g_cell（无量纲）
    std::vector<std::vector<TMatrixD>> mat_cell_a;     // [ix][iy]，28×5 单位电子响应（无量纲）
    std::vector<std::vector<TMatrixD>> mat_cell_m;     // [ix][iy]，5×28 加权 OLS 权重（无量纲）

    // 赋值前按源表维度与矩阵大小调整尺寸，支持默认构造后接收按值返回的网格。
    TotalCellGrid& operator=(const TotalCellGrid& other) {
        if (this == &other)
            return *this;
        nx = other.nx;
        ny = other.ny;
        vec_x_edges.ResizeTo(other.vec_x_edges.GetNoElements());
        vec_x_edges = other.vec_x_edges;
        vec_y_edges.ResizeTo(other.vec_y_edges.GetNoElements());
        vec_y_edges = other.vec_y_edges;
        mat_cell_sparse = other.mat_cell_sparse;
        mat_cell_gain = other.mat_cell_gain;
        mat_global_a.ResizeTo(other.mat_global_a.GetNrows(), other.mat_global_a.GetNcols());
        mat_global_a = other.mat_global_a;
        mat_global_m.ResizeTo(other.mat_global_m.GetNrows(), other.mat_global_m.GetNcols());
        mat_global_m = other.mat_global_m;
        mat_cell_a.assign(nx, std::vector<TMatrixD>(ny));
        mat_cell_m.assign(nx, std::vector<TMatrixD>(ny));
        for (int i_x = 0; i_x < nx; ++i_x) {
            for (int i_y = 0; i_y < ny; ++i_y) {
                mat_cell_a[i_x][i_y].ResizeTo(other.mat_cell_a[i_x][i_y].GetNrows(),
                                       other.mat_cell_a[i_x][i_y].GetNcols());
                mat_cell_a[i_x][i_y] = other.mat_cell_a[i_x][i_y];
                mat_cell_m[i_x][i_y].ResizeTo(other.mat_cell_m[i_x][i_y].GetNrows(),
                                       other.mat_cell_m[i_x][i_y].GetNcols());
                mat_cell_m[i_x][i_y] = other.mat_cell_m[i_x][i_y];
            }
        }
        return *this;
    }
};

// 10 子 z 桶无插值网格：周期格边界（mm）、z 层边界与物理 [ix][iy] 子桶响应。
struct TotalZbinGrid {
    int nx = 0;          // X 方向格数
    int ny = 0;          // Y 方向格数
    TVectorD vec_x_edges;     // X 格边界（mm），长度 nx+1
    TVectorD vec_y_edges;     // Y 格边界（mm），长度 ny+1
    int nz_sub = 0;       // 每层子 z 桶数
    TVectorD vec_tier_lower;  // 各层 z 下界（mm），长度 5
    TVectorD vec_tier_upper;  // 各层 z 上界（mm），长度 5
    TMatrixD mat_global_a_zbin;  // 28×(5*nzSub)，全局原样子桶响应（单位电子响应）
    std::vector<std::vector<std::vector<double>>> mat_cell_zbin_sparse;  // [ix][iy][column]，>0.5 回退全局列
    std::vector<std::vector<TMatrixD>> mat_cell_a_zbin;  // [ix][iy]，28×(5*nzSub) 原样子桶响应

    // 赋值前按源表维度与矩阵大小调整尺寸，支持默认构造后接收按值返回的网格。
    TotalZbinGrid& operator=(const TotalZbinGrid& other) {
        if (this == &other)
            return *this;
        nx = other.nx;
        ny = other.ny;
        nz_sub = other.nz_sub;
        vec_x_edges.ResizeTo(other.vec_x_edges.GetNoElements());
        vec_x_edges = other.vec_x_edges;
        vec_y_edges.ResizeTo(other.vec_y_edges.GetNoElements());
        vec_y_edges = other.vec_y_edges;
        vec_tier_lower.ResizeTo(other.vec_tier_lower.GetNoElements());
        vec_tier_lower = other.vec_tier_lower;
        vec_tier_upper.ResizeTo(other.vec_tier_upper.GetNoElements());
        vec_tier_upper = other.vec_tier_upper;
        mat_global_a_zbin.ResizeTo(other.mat_global_a_zbin.GetNrows(), other.mat_global_a_zbin.GetNcols());
        mat_global_a_zbin = other.mat_global_a_zbin;
        mat_cell_zbin_sparse = other.mat_cell_zbin_sparse;
        mat_cell_a_zbin.assign(nx, std::vector<TMatrixD>(ny));
        for (int i_x = 0; i_x < nx; ++i_x) {
            for (int i_y = 0; i_y < ny; ++i_y) {
                mat_cell_a_zbin[i_x][i_y].ResizeTo(other.mat_cell_a_zbin[i_x][i_y].GetNrows(),
                                           other.mat_cell_a_zbin[i_x][i_y].GetNcols());
                mat_cell_a_zbin[i_x][i_y] = other.mat_cell_a_zbin[i_x][i_y];
            }
        }
        return *this;
    }
};

// 5 ns 自然三次样条 z 响应网格：周期格边界（mm）、层中点与斜率、5 ns 响应与样条二阶导。
struct TotalZcubicGrid {
    int nx = 0;          // X 方向格数
    int ny = 0;          // Y 方向格数
    TVectorD vec_x_edges;     // X 格边界（mm），长度 nx+1
    TVectorD vec_y_edges;     // Y 格边界（mm），长度 ny+1
    TVectorD vec_tier_center;  // 各层 z 中心（mm），长度 5
    TVectorD vec_dt_dz;        // 各层时移斜率 dt/dz（ns/mm），长度 5
    std::vector<std::vector<double>> mat_cell_sparse;  // [ix][iy]，>0.5 表示稀疏回退全局 A5ns
    TMatrixD mat_global_a5ns;      // 140×5，全局层中点 5 ns 响应（单位电子响应）
    TMatrixD mat_global_second;    // 140×5，全局自然三次样条二阶导 M（h=1）
    std::vector<std::vector<TMatrixD>> mat_cell_a5ns;  // [ix][iy]，140×5 5 ns 响应
    std::vector<std::vector<TMatrixD>> mat_cell_second;  // [ix][iy]，140×5 样条二阶导 M（h=1）

    // 赋值前按源表维度与矩阵大小调整尺寸，支持默认构造后接收按值返回的网格。
    TotalZcubicGrid& operator=(const TotalZcubicGrid& other) {
        if (this == &other)
            return *this;
        nx = other.nx;
        ny = other.ny;
        vec_x_edges.ResizeTo(other.vec_x_edges.GetNoElements());
        vec_x_edges = other.vec_x_edges;
        vec_y_edges.ResizeTo(other.vec_y_edges.GetNoElements());
        vec_y_edges = other.vec_y_edges;
        vec_tier_center.ResizeTo(other.vec_tier_center.GetNoElements());
        vec_tier_center = other.vec_tier_center;
        vec_dt_dz.ResizeTo(other.vec_dt_dz.GetNoElements());
        vec_dt_dz = other.vec_dt_dz;
        mat_cell_sparse = other.mat_cell_sparse;
        mat_global_a5ns.ResizeTo(other.mat_global_a5ns.GetNrows(), other.mat_global_a5ns.GetNcols());
        mat_global_a5ns = other.mat_global_a5ns;
        mat_global_second.ResizeTo(other.mat_global_second.GetNrows(), other.mat_global_second.GetNcols());
        mat_global_second = other.mat_global_second;
        mat_cell_a5ns.assign(nx, std::vector<TMatrixD>(ny));
        mat_cell_second.assign(nx, std::vector<TMatrixD>(ny));
        for (int i_x = 0; i_x < nx; ++i_x) {
            for (int i_y = 0; i_y < ny; ++i_y) {
                mat_cell_a5ns[i_x][i_y].ResizeTo(other.mat_cell_a5ns[i_x][i_y].GetNrows(),
                                          other.mat_cell_a5ns[i_x][i_y].GetNcols());
                mat_cell_a5ns[i_x][i_y] = other.mat_cell_a5ns[i_x][i_y];
                mat_cell_second[i_x][i_y].ResizeTo(other.mat_cell_second[i_x][i_y].GetNrows(),
                                            other.mat_cell_second[i_x][i_y].GetNcols());
                mat_cell_second[i_x][i_y] = other.mat_cell_second[i_x][i_y];
            }
        }
        return *this;
    }
};

// 折叠落格结果：折叠后坐标（mm）与周期格号。
struct TotalCellPoint {
    double x_fold = 0.;  // 折叠后 X 坐标（mm）
    double y_fold = 0.;  // 折叠后 Y 坐标（mm）
    int i_x = 0;         // X 格号
    int i_y = 0;         // Y 格号
};

// 对 140×5 等距模板逐列求自然三次样条二阶导 M（h=1，M0=M139=0，Thomas 消元）。
inline TMatrixD compute_total_spline_second(const TMatrixD& a) {
    TMatrixD second(kSamples5ns, kLayers);
    std::vector<double> spline_diag(kSamples5ns - 2);
    std::vector<double> spline_rhs(kSamples5ns - 2);
    for (int readout = 0; readout < kLayers; ++readout) {
        second(0, readout) = 0.;
        second(kSamples5ns - 1, readout) = 0.;
        for (int i = 0; i < kSamples5ns - 2; ++i) {
            const int knot = i + 1;
            spline_diag[i] = 4.;
            spline_rhs[i] = 6. * (a(knot - 1, readout) - 2. * a(knot, readout) +
                                 a(knot + 1, readout));
        }
        for (int i = 1; i < kSamples5ns - 2; ++i) {
            const double factor = 1. / spline_diag[i - 1];
            spline_diag[i] -= factor;
            spline_rhs[i] -= factor * spline_rhs[i - 1];
        }
        second(kSamples5ns - 2, readout) = spline_rhs[kSamples5ns - 3] / spline_diag[kSamples5ns - 3];
        for (int i = kSamples5ns - 4; i >= 0; --i)
            second(i + 1, readout) = (spline_rhs[i] - second(i + 2, readout)) / spline_diag[i];
    }
    return second;
}

// 读取 data/global_ols/M(5×28)；对象缺失或维度错误抛异常。
inline TMatrixD load_total_global_m(TFile& response) {
    const auto* matrix_m = response.Get<TMatrixD>("data/global_ols/M");
    if (!matrix_m || matrix_m->GetNrows() != kLayers || matrix_m->GetNcols() != kSamples)
        throw std::runtime_error("全局 M 缺失或维度不是 5×28");
    TMatrixD result(kLayers, kSamples);
    result = *matrix_m;
    return result;
}

// 读取 global_ols/{A,M} 与 4×5 cell_grid 元数据、稀疏/增益及全部格 A/M，按物理 [ix][iy] 存储。
inline TotalCellGrid load_total_cell_grid(TFile& response) {
    const auto* mat_global_a = response.Get<TMatrixD>("data/global_ols/A");
    const auto* mat_global_m = response.Get<TMatrixD>("data/global_ols/M");
    const auto* nx_param = response.Get<TParameter<int>>("data/cell_grid/nx");
    const auto* ny_param = response.Get<TParameter<int>>("data/cell_grid/ny");
    const auto* vec_x_edges = response.Get<TVectorD>("data/cell_grid/x_edges");
    const auto* vec_y_edges = response.Get<TVectorD>("data/cell_grid/y_edges");
    const auto* sparse_vec = response.Get<TVectorD>("data/cell_grid/cell_sparse");
    const auto* gain_vec = response.Get<TVectorD>("data/cell_grid/cell_gain");
    if (!mat_global_a || !mat_global_m || !nx_param || !ny_param || !vec_x_edges || !vec_y_edges || !sparse_vec ||
        !gain_vec || mat_global_a->GetNrows() != kSamples || mat_global_a->GetNcols() != kLayers ||
        mat_global_m->GetNrows() != kLayers || mat_global_m->GetNcols() != kSamples) {
        throw std::runtime_error("global_ols 或 cell_grid 元数据缺失或维度错误");
    }
    TotalCellGrid grid;
    grid.nx = nx_param->GetVal();
    grid.ny = ny_param->GetVal();
    if (grid.nx <= 0 || grid.ny <= 0 || vec_x_edges->GetNoElements() != grid.nx + 1 ||
        vec_y_edges->GetNoElements() != grid.ny + 1 ||
        sparse_vec->GetNoElements() != grid.nx * grid.ny ||
        gain_vec->GetNoElements() != grid.nx * grid.ny) {
        throw std::runtime_error("cell_grid 分区元数据不一致");
    }
    grid.mat_global_a.ResizeTo(kSamples, kLayers);
    grid.mat_global_a = *mat_global_a;
    grid.mat_global_m.ResizeTo(kLayers, kSamples);
    grid.mat_global_m = *mat_global_m;
    grid.vec_x_edges.ResizeTo(*vec_x_edges);
    grid.vec_x_edges = *vec_x_edges;
    grid.vec_y_edges.ResizeTo(*vec_y_edges);
    grid.vec_y_edges = *vec_y_edges;
    grid.mat_cell_sparse.assign(grid.nx, std::vector<double>(grid.ny, 0.));
    grid.mat_cell_gain.assign(grid.nx, std::vector<double>(grid.ny, 0.));
    grid.mat_cell_a.assign(grid.nx, std::vector<TMatrixD>(grid.ny));
    grid.mat_cell_m.assign(grid.nx, std::vector<TMatrixD>(grid.ny));
    for (int i_y = 0; i_y < grid.ny; ++i_y) {
        for (int i_x = 0; i_x < grid.nx; ++i_x) {
            const int cell = i_y * grid.nx + i_x;
            grid.mat_cell_sparse[i_x][i_y] = (*sparse_vec)(cell);
            grid.mat_cell_gain[i_x][i_y] = (*gain_vec)(cell);
            const auto* mat_cell_a =
                response.Get<TMatrixD>(TString::Format("data/cell_grid/cell_%d_%d/A", i_x, i_y));
            const auto* mat_cell_m =
                response.Get<TMatrixD>(TString::Format("data/cell_grid/cell_%d_%d/M", i_x, i_y));
            if (!mat_cell_a || !mat_cell_m || mat_cell_a->GetNrows() != kSamples ||
                mat_cell_a->GetNcols() != kLayers || mat_cell_m->GetNrows() != kLayers ||
                mat_cell_m->GetNcols() != kSamples) {
                throw std::runtime_error("cell_grid 格响应 A/M 缺失或维度错误");
            }
            grid.mat_cell_a[i_x][i_y].ResizeTo(kSamples, kLayers);
            grid.mat_cell_a[i_x][i_y] = *mat_cell_a;
            grid.mat_cell_m[i_x][i_y].ResizeTo(kLayers, kSamples);
            grid.mat_cell_m[i_x][i_y] = *mat_cell_m;
        }
    }
    return grid;
}

// 读取 global_zbin 与 cell_grid_zbin 响应（10 子 z 桶无插值），按物理 [ix][iy] 存储。
inline TotalZbinGrid load_total_zbin_grid(TFile& response) {
    const auto* mat_global_a_zbin = response.Get<TMatrixD>("data/global_zbin/A_zbin");
    const auto* nz_sub_param = response.Get<TParameter<int>>("data/global_zbin/nz_sub");
    const auto* vec_tier_lower = response.Get<TVectorD>("data/global_zbin/tier_lower");
    const auto* vec_tier_upper = response.Get<TVectorD>("data/global_zbin/tier_upper");
    const auto* nx_param = response.Get<TParameter<int>>("data/cell_grid/nx");
    const auto* ny_param = response.Get<TParameter<int>>("data/cell_grid/ny");
    const auto* vec_x_edges = response.Get<TVectorD>("data/cell_grid/x_edges");
    const auto* vec_y_edges = response.Get<TVectorD>("data/cell_grid/y_edges");
    const auto* mat_cell_zbin_sparse = response.Get<TMatrixD>("data/cell_grid_zbin/cell_zbin_sparse");
    if (!mat_global_a_zbin || !nz_sub_param || !vec_tier_lower || !vec_tier_upper || !nx_param || !ny_param ||
        !vec_x_edges || !vec_y_edges || !mat_cell_zbin_sparse) {
        throw std::runtime_error("global_zbin 或 cell_grid_zbin 元数据缺失");
    }
    TotalZbinGrid grid;
    grid.nz_sub = nz_sub_param->GetVal();
    grid.nx = nx_param->GetVal();
    grid.ny = ny_param->GetVal();
    const int n_columns = kLayers * grid.nz_sub;
    if (grid.nz_sub <= 0 || grid.nx <= 0 || grid.ny <= 0 ||
        vec_x_edges->GetNoElements() != grid.nx + 1 || vec_y_edges->GetNoElements() != grid.ny + 1 ||
        vec_tier_lower->GetNoElements() != kLayers || vec_tier_upper->GetNoElements() != kLayers ||
        mat_global_a_zbin->GetNrows() != kSamples || mat_global_a_zbin->GetNcols() != n_columns ||
        mat_cell_zbin_sparse->GetNrows() != grid.nx * grid.ny ||
        mat_cell_zbin_sparse->GetNcols() != n_columns) {
        throw std::runtime_error("cell_grid 或 10 子 z 桶响应元数据不一致");
    }
    grid.vec_x_edges.ResizeTo(*vec_x_edges);
    grid.vec_x_edges = *vec_x_edges;
    grid.vec_y_edges.ResizeTo(*vec_y_edges);
    grid.vec_y_edges = *vec_y_edges;
    grid.vec_tier_lower.ResizeTo(*vec_tier_lower);
    grid.vec_tier_lower = *vec_tier_lower;
    grid.vec_tier_upper.ResizeTo(*vec_tier_upper);
    grid.vec_tier_upper = *vec_tier_upper;
    grid.mat_global_a_zbin.ResizeTo(kSamples, n_columns);
    grid.mat_global_a_zbin = *mat_global_a_zbin;
    grid.mat_cell_zbin_sparse.assign(
        grid.nx, std::vector<std::vector<double>>(grid.ny, std::vector<double>(n_columns, 0.)));
    grid.mat_cell_a_zbin.assign(grid.nx, std::vector<TMatrixD>(grid.ny));
    for (int i_y = 0; i_y < grid.ny; ++i_y) {
        for (int i_x = 0; i_x < grid.nx; ++i_x) {
            const int cell = i_y * grid.nx + i_x;
            for (int i_col = 0; i_col < n_columns; ++i_col)
                grid.mat_cell_zbin_sparse[i_x][i_y][i_col] = (*mat_cell_zbin_sparse)(cell, i_col);
            const auto* mat_cell_a_zbin = response.Get<TMatrixD>(
                TString::Format("data/cell_grid_zbin/cell_%d_%d/A_zbin", i_x, i_y));
            if (!mat_cell_a_zbin || mat_cell_a_zbin->GetNrows() != kSamples ||
                mat_cell_a_zbin->GetNcols() != n_columns) {
                throw std::runtime_error("缺少或无效的 cell_grid_zbin 格响应 A_zbin");
            }
            grid.mat_cell_a_zbin[i_x][i_y].ResizeTo(kSamples, n_columns);
            grid.mat_cell_a_zbin[i_x][i_y] = *mat_cell_a_zbin;
        }
    }
    return grid;
}

// 读取 global_zmid5ns_cubic 与 cell_grid_zmid5ns_cubic 响应，并预计算全局与各格样条二阶导。
inline TotalZcubicGrid load_total_zcubic_grid(TFile& response) {
    const auto* mat_global_a5ns = response.Get<TMatrixD>("data/global_zmid5ns_cubic/A5ns");
    const auto* vec_dt_dz = response.Get<TVectorD>("data/global_zmid5ns_cubic/dt_dz");
    const auto* vec_tier_center = response.Get<TVectorD>("data/global_zmid5ns_cubic/tier_center");
    const auto* nx_param = response.Get<TParameter<int>>("data/cell_grid/nx");
    const auto* ny_param = response.Get<TParameter<int>>("data/cell_grid/ny");
    const auto* vec_x_edges = response.Get<TVectorD>("data/cell_grid/x_edges");
    const auto* vec_y_edges = response.Get<TVectorD>("data/cell_grid/y_edges");
    const auto* mat_cell_sparse = response.Get<TVectorD>("data/cell_grid/cell_sparse");
    if (!mat_global_a5ns || !vec_dt_dz || !vec_tier_center || !nx_param || !ny_param || !vec_x_edges || !vec_y_edges ||
        !mat_cell_sparse) {
        throw std::runtime_error("global_zmid5ns_cubic 或 cell_grid 元数据缺失");
    }
    TotalZcubicGrid grid;
    grid.nx = nx_param->GetVal();
    grid.ny = ny_param->GetVal();
    if (grid.nx <= 0 || grid.ny <= 0 || vec_x_edges->GetNoElements() != grid.nx + 1 ||
        vec_y_edges->GetNoElements() != grid.ny + 1 ||
        mat_cell_sparse->GetNoElements() != grid.nx * grid.ny ||
        vec_dt_dz->GetNoElements() != kLayers || vec_tier_center->GetNoElements() != kLayers ||
        mat_global_a5ns->GetNrows() != kSamples5ns || mat_global_a5ns->GetNcols() != kLayers) {
        throw std::runtime_error("cell_grid 或 5ns 三次样条 z 响应元数据不一致");
    }
    grid.vec_x_edges.ResizeTo(*vec_x_edges);
    grid.vec_x_edges = *vec_x_edges;
    grid.vec_y_edges.ResizeTo(*vec_y_edges);
    grid.vec_y_edges = *vec_y_edges;
    grid.vec_tier_center.ResizeTo(*vec_tier_center);
    grid.vec_tier_center = *vec_tier_center;
    grid.vec_dt_dz.ResizeTo(*vec_dt_dz);
    grid.vec_dt_dz = *vec_dt_dz;
    grid.mat_cell_sparse.assign(grid.nx, std::vector<double>(grid.ny, 0.));
    grid.mat_global_a5ns.ResizeTo(kSamples5ns, kLayers);
    grid.mat_global_a5ns = *mat_global_a5ns;
    grid.mat_global_second.ResizeTo(kSamples5ns, kLayers);
    grid.mat_global_second = compute_total_spline_second(grid.mat_global_a5ns);
    grid.mat_cell_a5ns.assign(grid.nx, std::vector<TMatrixD>(grid.ny));
    grid.mat_cell_second.assign(grid.nx, std::vector<TMatrixD>(grid.ny));
    for (int i_y = 0; i_y < grid.ny; ++i_y) {
        for (int i_x = 0; i_x < grid.nx; ++i_x) {
            const int cell = i_y * grid.nx + i_x;
            grid.mat_cell_sparse[i_x][i_y] = (*mat_cell_sparse)(cell);
            const auto* mat_cell_a5ns = response.Get<TMatrixD>(
                TString::Format("data/cell_grid_zmid5ns_cubic/cell_%d_%d/A5ns", i_x, i_y));
            if (!mat_cell_a5ns || mat_cell_a5ns->GetNrows() != kSamples5ns ||
                mat_cell_a5ns->GetNcols() != kLayers) {
                throw std::runtime_error("缺少或无效的 cell_grid_zmid5ns_cubic 格响应 A5ns");
            }
            grid.mat_cell_a5ns[i_x][i_y].ResizeTo(kSamples5ns, kLayers);
            grid.mat_cell_a5ns[i_x][i_y] = *mat_cell_a5ns;
            grid.mat_cell_second[i_x][i_y].ResizeTo(kSamples5ns, kLayers);
            grid.mat_cell_second[i_x][i_y] = compute_total_spline_second(grid.mat_cell_a5ns[i_x][i_y]);
        }
    }
    return grid;
}

// 将路径点 (x,y)（mm）按格边界周期折叠后定出周期格号 ix/iy。
template <typename Grid>
inline TotalCellPoint locate_total_cell(const Grid& grid, double x_mm, double y_mm) {
    const double x_min = grid.vec_x_edges(0);
    const double y_min = grid.vec_y_edges(0);
    const double x_period = grid.vec_x_edges(grid.nx) - x_min;
    const double y_period = grid.vec_y_edges(grid.ny) - y_min;
    const double x_rel = (x_mm - x_min) - x_period * std::floor((x_mm - x_min) / x_period);
    const double y_rel = (y_mm - y_min) - y_period * std::floor((y_mm - y_min) / y_period);
    TotalCellPoint point;
    point.x_fold = x_min + x_rel;
    point.y_fold = y_min + y_rel;
    point.i_x = std::clamp(static_cast<int>((point.x_fold - x_min) / x_period * grid.nx), 0, grid.nx - 1);
    point.i_y = std::clamp(static_cast<int>((point.y_fold - y_min) / y_period * grid.ny), 0, grid.ny - 1);
    return point;
}
}  // namespace TrackTotalOls

#endif
