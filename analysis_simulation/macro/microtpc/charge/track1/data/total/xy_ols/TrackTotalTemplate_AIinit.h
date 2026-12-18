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
    TMatrixD globalA;   // 28×5，全局单位电子响应（无量纲）
    TMatrixD globalM;   // 5×28，全局加权 OLS 权重（无量纲）
    int nx = 0;         // X 方向格数
    int ny = 0;         // Y 方向格数
    TVectorD xEdges;    // X 格边界（mm），长度 nx+1
    TVectorD yEdges;    // Y 格边界（mm），长度 ny+1
    std::vector<std::vector<double>> cellSparse;  // [ix][iy]，>0.5 表示稀疏回退全局
    std::vector<std::vector<double>> cellGain;    // [ix][iy]，标量增益 g_cell（无量纲）
    std::vector<std::vector<TMatrixD>> cellA;     // [ix][iy]，28×5 单位电子响应（无量纲）
    std::vector<std::vector<TMatrixD>> cellM;     // [ix][iy]，5×28 加权 OLS 权重（无量纲）

    // 赋值前按源表维度与矩阵大小调整尺寸，支持默认构造后接收按值返回的网格。
    TotalCellGrid& operator=(const TotalCellGrid& other) {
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
        globalA.ResizeTo(other.globalA.GetNrows(), other.globalA.GetNcols());
        globalA = other.globalA;
        globalM.ResizeTo(other.globalM.GetNrows(), other.globalM.GetNcols());
        globalM = other.globalM;
        cellA.assign(nx, std::vector<TMatrixD>(ny));
        cellM.assign(nx, std::vector<TMatrixD>(ny));
        for (int ix = 0; ix < nx; ++ix) {
            for (int iy = 0; iy < ny; ++iy) {
                cellA[ix][iy].ResizeTo(other.cellA[ix][iy].GetNrows(),
                                       other.cellA[ix][iy].GetNcols());
                cellA[ix][iy] = other.cellA[ix][iy];
                cellM[ix][iy].ResizeTo(other.cellM[ix][iy].GetNrows(),
                                       other.cellM[ix][iy].GetNcols());
                cellM[ix][iy] = other.cellM[ix][iy];
            }
        }
        return *this;
    }
};

// 10 子 z 桶无插值网格：周期格边界（mm）、z 层边界与物理 [ix][iy] 子桶响应。
struct TotalZbinGrid {
    int nx = 0;          // X 方向格数
    int ny = 0;          // Y 方向格数
    TVectorD xEdges;     // X 格边界（mm），长度 nx+1
    TVectorD yEdges;     // Y 格边界（mm），长度 ny+1
    int nzSub = 0;       // 每层子 z 桶数
    TVectorD tierLower;  // 各层 z 下界（mm），长度 5
    TVectorD tierUpper;  // 各层 z 上界（mm），长度 5
    TMatrixD globalAZbin;  // 28×(5*nzSub)，全局原样子桶响应（单位电子响应）
    std::vector<std::vector<std::vector<double>>> cellZbinSparse;  // [ix][iy][column]，>0.5 回退全局列
    std::vector<std::vector<TMatrixD>> cellAZbin;  // [ix][iy]，28×(5*nzSub) 原样子桶响应

    // 赋值前按源表维度与矩阵大小调整尺寸，支持默认构造后接收按值返回的网格。
    TotalZbinGrid& operator=(const TotalZbinGrid& other) {
        if (this == &other)
            return *this;
        nx = other.nx;
        ny = other.ny;
        nzSub = other.nzSub;
        xEdges.ResizeTo(other.xEdges.GetNoElements());
        xEdges = other.xEdges;
        yEdges.ResizeTo(other.yEdges.GetNoElements());
        yEdges = other.yEdges;
        tierLower.ResizeTo(other.tierLower.GetNoElements());
        tierLower = other.tierLower;
        tierUpper.ResizeTo(other.tierUpper.GetNoElements());
        tierUpper = other.tierUpper;
        globalAZbin.ResizeTo(other.globalAZbin.GetNrows(), other.globalAZbin.GetNcols());
        globalAZbin = other.globalAZbin;
        cellZbinSparse = other.cellZbinSparse;
        cellAZbin.assign(nx, std::vector<TMatrixD>(ny));
        for (int ix = 0; ix < nx; ++ix) {
            for (int iy = 0; iy < ny; ++iy) {
                cellAZbin[ix][iy].ResizeTo(other.cellAZbin[ix][iy].GetNrows(),
                                           other.cellAZbin[ix][iy].GetNcols());
                cellAZbin[ix][iy] = other.cellAZbin[ix][iy];
            }
        }
        return *this;
    }
};

// 5 ns 自然三次样条 z 响应网格：周期格边界（mm）、层中点与斜率、5 ns 响应与样条二阶导。
struct TotalZcubicGrid {
    int nx = 0;          // X 方向格数
    int ny = 0;          // Y 方向格数
    TVectorD xEdges;     // X 格边界（mm），长度 nx+1
    TVectorD yEdges;     // Y 格边界（mm），长度 ny+1
    TVectorD tierCenter;  // 各层 z 中心（mm），长度 5
    TVectorD dtDz;        // 各层时移斜率 dt/dz（ns/mm），长度 5
    std::vector<std::vector<double>> cellSparse;  // [ix][iy]，>0.5 表示稀疏回退全局 A5ns
    TMatrixD globalA5ns;      // 140×5，全局层中点 5 ns 响应（单位电子响应）
    TMatrixD globalSecond;    // 140×5，全局自然三次样条二阶导 M（h=1）
    std::vector<std::vector<TMatrixD>> cellA5ns;  // [ix][iy]，140×5 5 ns 响应
    std::vector<std::vector<TMatrixD>> cellSecond;  // [ix][iy]，140×5 样条二阶导 M（h=1）

    // 赋值前按源表维度与矩阵大小调整尺寸，支持默认构造后接收按值返回的网格。
    TotalZcubicGrid& operator=(const TotalZcubicGrid& other) {
        if (this == &other)
            return *this;
        nx = other.nx;
        ny = other.ny;
        xEdges.ResizeTo(other.xEdges.GetNoElements());
        xEdges = other.xEdges;
        yEdges.ResizeTo(other.yEdges.GetNoElements());
        yEdges = other.yEdges;
        tierCenter.ResizeTo(other.tierCenter.GetNoElements());
        tierCenter = other.tierCenter;
        dtDz.ResizeTo(other.dtDz.GetNoElements());
        dtDz = other.dtDz;
        cellSparse = other.cellSparse;
        globalA5ns.ResizeTo(other.globalA5ns.GetNrows(), other.globalA5ns.GetNcols());
        globalA5ns = other.globalA5ns;
        globalSecond.ResizeTo(other.globalSecond.GetNrows(), other.globalSecond.GetNcols());
        globalSecond = other.globalSecond;
        cellA5ns.assign(nx, std::vector<TMatrixD>(ny));
        cellSecond.assign(nx, std::vector<TMatrixD>(ny));
        for (int ix = 0; ix < nx; ++ix) {
            for (int iy = 0; iy < ny; ++iy) {
                cellA5ns[ix][iy].ResizeTo(other.cellA5ns[ix][iy].GetNrows(),
                                          other.cellA5ns[ix][iy].GetNcols());
                cellA5ns[ix][iy] = other.cellA5ns[ix][iy];
                cellSecond[ix][iy].ResizeTo(other.cellSecond[ix][iy].GetNrows(),
                                            other.cellSecond[ix][iy].GetNcols());
                cellSecond[ix][iy] = other.cellSecond[ix][iy];
            }
        }
        return *this;
    }
};

// 折叠落格结果：折叠后坐标（mm）与周期格号。
struct TotalCellPoint {
    double xFold = 0.;  // 折叠后 X 坐标（mm）
    double yFold = 0.;  // 折叠后 Y 坐标（mm）
    int ix = 0;         // X 格号
    int iy = 0;         // Y 格号
};

// 对 140×5 等距模板逐列求自然三次样条二阶导 M（h=1，M0=M139=0，Thomas 消元）。
inline TMatrixD ComputeTotalSplineSecond(const TMatrixD& a) {
    TMatrixD second(kSamples5ns, kLayers);
    std::vector<double> splineDiag(kSamples5ns - 2);
    std::vector<double> splineRhs(kSamples5ns - 2);
    for (int readout = 0; readout < kLayers; ++readout) {
        second(0, readout) = 0.;
        second(kSamples5ns - 1, readout) = 0.;
        for (int i = 0; i < kSamples5ns - 2; ++i) {
            const int knot = i + 1;
            splineDiag[i] = 4.;
            splineRhs[i] = 6. * (a(knot - 1, readout) - 2. * a(knot, readout) +
                                 a(knot + 1, readout));
        }
        for (int i = 1; i < kSamples5ns - 2; ++i) {
            const double factor = 1. / splineDiag[i - 1];
            splineDiag[i] -= factor;
            splineRhs[i] -= factor * splineRhs[i - 1];
        }
        second(kSamples5ns - 2, readout) = splineRhs[kSamples5ns - 3] / splineDiag[kSamples5ns - 3];
        for (int i = kSamples5ns - 4; i >= 0; --i)
            second(i + 1, readout) = (splineRhs[i] - second(i + 2, readout)) / splineDiag[i];
    }
    return second;
}

// 读取 data/global_ols/M(5×28)；对象缺失或维度错误抛异常。
inline TMatrixD LoadTotalGlobalM(TFile& response) {
    const auto* matrixM = response.Get<TMatrixD>("data/global_ols/M");
    if (!matrixM || matrixM->GetNrows() != kLayers || matrixM->GetNcols() != kSamples)
        throw std::runtime_error("全局 M 缺失或维度不是 5×28");
    TMatrixD result(kLayers, kSamples);
    result = *matrixM;
    return result;
}

// 读取 global_ols/{A,M} 与 4×5 cell_grid 元数据、稀疏/增益及全部格 A/M，按物理 [ix][iy] 存储。
inline TotalCellGrid LoadTotalCellGrid(TFile& response) {
    const auto* globalA = response.Get<TMatrixD>("data/global_ols/A");
    const auto* globalM = response.Get<TMatrixD>("data/global_ols/M");
    const auto* nxParam = response.Get<TParameter<int>>("data/cell_grid/nx");
    const auto* nyParam = response.Get<TParameter<int>>("data/cell_grid/ny");
    const auto* xEdges = response.Get<TVectorD>("data/cell_grid/x_edges");
    const auto* yEdges = response.Get<TVectorD>("data/cell_grid/y_edges");
    const auto* sparseVec = response.Get<TVectorD>("data/cell_grid/cell_sparse");
    const auto* gainVec = response.Get<TVectorD>("data/cell_grid/cell_gain");
    if (!globalA || !globalM || !nxParam || !nyParam || !xEdges || !yEdges || !sparseVec ||
        !gainVec || globalA->GetNrows() != kSamples || globalA->GetNcols() != kLayers ||
        globalM->GetNrows() != kLayers || globalM->GetNcols() != kSamples) {
        throw std::runtime_error("global_ols 或 cell_grid 元数据缺失或维度错误");
    }
    TotalCellGrid grid;
    grid.nx = nxParam->GetVal();
    grid.ny = nyParam->GetVal();
    if (grid.nx <= 0 || grid.ny <= 0 || xEdges->GetNoElements() != grid.nx + 1 ||
        yEdges->GetNoElements() != grid.ny + 1 ||
        sparseVec->GetNoElements() != grid.nx * grid.ny ||
        gainVec->GetNoElements() != grid.nx * grid.ny) {
        throw std::runtime_error("cell_grid 分区元数据不一致");
    }
    grid.globalA.ResizeTo(kSamples, kLayers);
    grid.globalA = *globalA;
    grid.globalM.ResizeTo(kLayers, kSamples);
    grid.globalM = *globalM;
    grid.xEdges.ResizeTo(*xEdges);
    grid.xEdges = *xEdges;
    grid.yEdges.ResizeTo(*yEdges);
    grid.yEdges = *yEdges;
    grid.cellSparse.assign(grid.nx, std::vector<double>(grid.ny, 0.));
    grid.cellGain.assign(grid.nx, std::vector<double>(grid.ny, 0.));
    grid.cellA.assign(grid.nx, std::vector<TMatrixD>(grid.ny));
    grid.cellM.assign(grid.nx, std::vector<TMatrixD>(grid.ny));
    for (int iy = 0; iy < grid.ny; ++iy) {
        for (int ix = 0; ix < grid.nx; ++ix) {
            const int cell = iy * grid.nx + ix;
            grid.cellSparse[ix][iy] = (*sparseVec)(cell);
            grid.cellGain[ix][iy] = (*gainVec)(cell);
            const auto* cellA =
                response.Get<TMatrixD>(TString::Format("data/cell_grid/cell_%d_%d/A", ix, iy));
            const auto* cellM =
                response.Get<TMatrixD>(TString::Format("data/cell_grid/cell_%d_%d/M", ix, iy));
            if (!cellA || !cellM || cellA->GetNrows() != kSamples ||
                cellA->GetNcols() != kLayers || cellM->GetNrows() != kLayers ||
                cellM->GetNcols() != kSamples) {
                throw std::runtime_error("cell_grid 格响应 A/M 缺失或维度错误");
            }
            grid.cellA[ix][iy].ResizeTo(kSamples, kLayers);
            grid.cellA[ix][iy] = *cellA;
            grid.cellM[ix][iy].ResizeTo(kLayers, kSamples);
            grid.cellM[ix][iy] = *cellM;
        }
    }
    return grid;
}

// 读取 global_zbin 与 cell_grid_zbin 响应（10 子 z 桶无插值），按物理 [ix][iy] 存储。
inline TotalZbinGrid LoadTotalZbinGrid(TFile& response) {
    const auto* globalAZbin = response.Get<TMatrixD>("data/global_zbin/A_zbin");
    const auto* nzSubParam = response.Get<TParameter<int>>("data/global_zbin/nz_sub");
    const auto* tierLower = response.Get<TVectorD>("data/global_zbin/tier_lower");
    const auto* tierUpper = response.Get<TVectorD>("data/global_zbin/tier_upper");
    const auto* nxParam = response.Get<TParameter<int>>("data/cell_grid/nx");
    const auto* nyParam = response.Get<TParameter<int>>("data/cell_grid/ny");
    const auto* xEdges = response.Get<TVectorD>("data/cell_grid/x_edges");
    const auto* yEdges = response.Get<TVectorD>("data/cell_grid/y_edges");
    const auto* cellZbinSparse = response.Get<TMatrixD>("data/cell_grid_zbin/cell_zbin_sparse");
    if (!globalAZbin || !nzSubParam || !tierLower || !tierUpper || !nxParam || !nyParam ||
        !xEdges || !yEdges || !cellZbinSparse) {
        throw std::runtime_error("global_zbin 或 cell_grid_zbin 元数据缺失");
    }
    TotalZbinGrid grid;
    grid.nzSub = nzSubParam->GetVal();
    grid.nx = nxParam->GetVal();
    grid.ny = nyParam->GetVal();
    const int nColumns = kLayers * grid.nzSub;
    if (grid.nzSub <= 0 || grid.nx <= 0 || grid.ny <= 0 ||
        xEdges->GetNoElements() != grid.nx + 1 || yEdges->GetNoElements() != grid.ny + 1 ||
        tierLower->GetNoElements() != kLayers || tierUpper->GetNoElements() != kLayers ||
        globalAZbin->GetNrows() != kSamples || globalAZbin->GetNcols() != nColumns ||
        cellZbinSparse->GetNrows() != grid.nx * grid.ny ||
        cellZbinSparse->GetNcols() != nColumns) {
        throw std::runtime_error("cell_grid 或 10 子 z 桶响应元数据不一致");
    }
    grid.xEdges.ResizeTo(*xEdges);
    grid.xEdges = *xEdges;
    grid.yEdges.ResizeTo(*yEdges);
    grid.yEdges = *yEdges;
    grid.tierLower.ResizeTo(*tierLower);
    grid.tierLower = *tierLower;
    grid.tierUpper.ResizeTo(*tierUpper);
    grid.tierUpper = *tierUpper;
    grid.globalAZbin.ResizeTo(kSamples, nColumns);
    grid.globalAZbin = *globalAZbin;
    grid.cellZbinSparse.assign(
        grid.nx, std::vector<std::vector<double>>(grid.ny, std::vector<double>(nColumns, 0.)));
    grid.cellAZbin.assign(grid.nx, std::vector<TMatrixD>(grid.ny));
    for (int iy = 0; iy < grid.ny; ++iy) {
        for (int ix = 0; ix < grid.nx; ++ix) {
            const int cell = iy * grid.nx + ix;
            for (int column = 0; column < nColumns; ++column)
                grid.cellZbinSparse[ix][iy][column] = (*cellZbinSparse)(cell, column);
            const auto* cellAZbin = response.Get<TMatrixD>(
                TString::Format("data/cell_grid_zbin/cell_%d_%d/A_zbin", ix, iy));
            if (!cellAZbin || cellAZbin->GetNrows() != kSamples ||
                cellAZbin->GetNcols() != nColumns) {
                throw std::runtime_error("缺少或无效的 cell_grid_zbin 格响应 A_zbin");
            }
            grid.cellAZbin[ix][iy].ResizeTo(kSamples, nColumns);
            grid.cellAZbin[ix][iy] = *cellAZbin;
        }
    }
    return grid;
}

// 读取 global_zmid5ns_cubic 与 cell_grid_zmid5ns_cubic 响应，并预计算全局与各格样条二阶导。
inline TotalZcubicGrid LoadTotalZcubicGrid(TFile& response) {
    const auto* globalA5ns = response.Get<TMatrixD>("data/global_zmid5ns_cubic/A5ns");
    const auto* dtDz = response.Get<TVectorD>("data/global_zmid5ns_cubic/dt_dz");
    const auto* tierCenter = response.Get<TVectorD>("data/global_zmid5ns_cubic/tier_center");
    const auto* nxParam = response.Get<TParameter<int>>("data/cell_grid/nx");
    const auto* nyParam = response.Get<TParameter<int>>("data/cell_grid/ny");
    const auto* xEdges = response.Get<TVectorD>("data/cell_grid/x_edges");
    const auto* yEdges = response.Get<TVectorD>("data/cell_grid/y_edges");
    const auto* cellSparse = response.Get<TVectorD>("data/cell_grid/cell_sparse");
    if (!globalA5ns || !dtDz || !tierCenter || !nxParam || !nyParam || !xEdges || !yEdges ||
        !cellSparse) {
        throw std::runtime_error("global_zmid5ns_cubic 或 cell_grid 元数据缺失");
    }
    TotalZcubicGrid grid;
    grid.nx = nxParam->GetVal();
    grid.ny = nyParam->GetVal();
    if (grid.nx <= 0 || grid.ny <= 0 || xEdges->GetNoElements() != grid.nx + 1 ||
        yEdges->GetNoElements() != grid.ny + 1 ||
        cellSparse->GetNoElements() != grid.nx * grid.ny ||
        dtDz->GetNoElements() != kLayers || tierCenter->GetNoElements() != kLayers ||
        globalA5ns->GetNrows() != kSamples5ns || globalA5ns->GetNcols() != kLayers) {
        throw std::runtime_error("cell_grid 或 5ns 三次样条 z 响应元数据不一致");
    }
    grid.xEdges.ResizeTo(*xEdges);
    grid.xEdges = *xEdges;
    grid.yEdges.ResizeTo(*yEdges);
    grid.yEdges = *yEdges;
    grid.tierCenter.ResizeTo(*tierCenter);
    grid.tierCenter = *tierCenter;
    grid.dtDz.ResizeTo(*dtDz);
    grid.dtDz = *dtDz;
    grid.cellSparse.assign(grid.nx, std::vector<double>(grid.ny, 0.));
    grid.globalA5ns.ResizeTo(kSamples5ns, kLayers);
    grid.globalA5ns = *globalA5ns;
    grid.globalSecond.ResizeTo(kSamples5ns, kLayers);
    grid.globalSecond = ComputeTotalSplineSecond(grid.globalA5ns);
    grid.cellA5ns.assign(grid.nx, std::vector<TMatrixD>(grid.ny));
    grid.cellSecond.assign(grid.nx, std::vector<TMatrixD>(grid.ny));
    for (int iy = 0; iy < grid.ny; ++iy) {
        for (int ix = 0; ix < grid.nx; ++ix) {
            const int cell = iy * grid.nx + ix;
            grid.cellSparse[ix][iy] = (*cellSparse)(cell);
            const auto* cellA5ns = response.Get<TMatrixD>(
                TString::Format("data/cell_grid_zmid5ns_cubic/cell_%d_%d/A5ns", ix, iy));
            if (!cellA5ns || cellA5ns->GetNrows() != kSamples5ns ||
                cellA5ns->GetNcols() != kLayers) {
                throw std::runtime_error("缺少或无效的 cell_grid_zmid5ns_cubic 格响应 A5ns");
            }
            grid.cellA5ns[ix][iy].ResizeTo(kSamples5ns, kLayers);
            grid.cellA5ns[ix][iy] = *cellA5ns;
            grid.cellSecond[ix][iy].ResizeTo(kSamples5ns, kLayers);
            grid.cellSecond[ix][iy] = ComputeTotalSplineSecond(grid.cellA5ns[ix][iy]);
        }
    }
    return grid;
}

// 将路径点 (x,y)（mm）按格边界周期折叠后定出周期格号 ix/iy。
template <typename Grid>
inline TotalCellPoint LocateTotalCell(const Grid& grid, double xMm, double yMm) {
    const double xMin = grid.xEdges(0);
    const double yMin = grid.yEdges(0);
    const double xPeriod = grid.xEdges(grid.nx) - xMin;
    const double yPeriod = grid.yEdges(grid.ny) - yMin;
    const double xRel = (xMm - xMin) - xPeriod * std::floor((xMm - xMin) / xPeriod);
    const double yRel = (yMm - yMin) - yPeriod * std::floor((yMm - yMin) / yPeriod);
    TotalCellPoint point;
    point.xFold = xMin + xRel;
    point.yFold = yMin + yRel;
    point.ix = std::clamp(static_cast<int>((point.xFold - xMin) / xPeriod * grid.nx), 0, grid.nx - 1);
    point.iy = std::clamp(static_cast<int>((point.yFold - yMin) / yPeriod * grid.ny), 0, grid.ny - 1);
    return point;
}
}  // namespace TrackTotalOls

#endif
