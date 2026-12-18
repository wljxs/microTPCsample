#ifndef SE_STRIP_TEMPLATE_AIINIT_H
#define SE_STRIP_TEMPLATE_AIINIT_H

#include <TFile.h>
#include <TMatrixD.h>
#include <TString.h>
#include <TVectorD.h>

#include <cmath>
#include <stdexcept>
#include <vector>

namespace SeStrip {
constexpr int kStrips = 5;
constexpr int kSamples = 28;
constexpr int kLayers = 5;
constexpr double kPitchMm = 0.40;
constexpr double kPositionThreshold = 1e-12;

// 全局中心物理条 s=2 的 25 ns 响应：A 为每层单位电荷波形，M 为加权最小二乘解算矩阵。
struct SeGlobalModel {
    TMatrixD A;  // 28×5，行=25 ns 采样 j=0..27，列=层 l=0..4（无量纲）
    TMatrixD M;  // 5×28，行=层 l=0..4，列=采样 j=0..27（无量纲）

    // 赋值前按源矩阵维度调整尺寸，支持默认构造后接收按值返回的模型。
    SeGlobalModel& operator=(const SeGlobalModel& other) {
        if (this == &other)
            return *this;
        A.ResizeTo(other.A.GetNrows(), other.A.GetNcols());
        A = other.A;
        M.ResizeTo(other.M.GetNrows(), other.M.GetNcols());
        M = other.M;
        return *this;
    }
};

// 单读出条 2D 分格响应：du/v 边界（mm）、稀疏回退标记与物理 TMatrixD[iu][iv] 格矩阵。
struct SeStripGrid {
    TVectorD duEdges;  // Δu 分格边界（mm），长度 nu+1
    TVectorD vEdges;   // v 分格边界（mm），长度 nv+1
    int nu = 0;        // Δu 方向格数
    int nv = 0;        // v 方向格数
    std::vector<std::vector<double>> cellSparse;  // [iu][iv]，>0.5 表示回退全局 A/M
    std::vector<std::vector<TMatrixD>> cellA;     // [iu][iv]，每格 28×5（无量纲）
    std::vector<std::vector<TMatrixD>> cellM;     // [iu][iv]，每格 5×28（无量纲）

    // 赋值前按源表维度与矩阵大小调整尺寸，支持默认构造后接收按值返回的网格。
    SeStripGrid& operator=(const SeStripGrid& other) {
        if (this == &other)
            return *this;
        nu = other.nu;
        nv = other.nv;
        duEdges.ResizeTo(other.duEdges.GetNoElements());
        duEdges = other.duEdges;
        vEdges.ResizeTo(other.vEdges.GetNoElements());
        vEdges = other.vEdges;
        cellSparse = other.cellSparse;
        cellA.assign(nu, std::vector<TMatrixD>(nv));
        cellM.assign(nu, std::vector<TMatrixD>(nv));
        for (int iu = 0; iu < nu; ++iu) {
            for (int iv = 0; iv < nv; ++iv) {
                cellA[iu][iv].ResizeTo(other.cellA[iu][iv].GetNrows(),
                                       other.cellA[iu][iv].GetNcols());
                cellA[iu][iv] = other.cellA[iu][iv];
                cellM[iu][iv].ResizeTo(other.cellM[iu][iv].GetNrows(),
                                       other.cellM[iu][iv].GetNcols());
                cellM[iu][iv] = other.cellM[iu][iv];
            }
        }
        return *this;
    }
};

// 读取 data/global_ols_<axis>/{A,M}；对象缺失或维度错误抛异常。
inline SeGlobalModel LoadSeGlobalModel(TFile& response, const char* axis) {
    const TString axisName(axis);
    if (axisName != "X" && axisName != "Y")
        throw std::runtime_error("全局模型方向名必须为 X 或 Y");
    const TString prefix = TString::Format("data/global_ols_%s/", axis);
    const auto* matrixA = response.Get<TMatrixD>((prefix + "A").Data());
    const auto* matrixM = response.Get<TMatrixD>((prefix + "M").Data());
    if (!matrixA || !matrixM || matrixA->GetNrows() != kSamples ||
        matrixA->GetNcols() != kLayers || matrixM->GetNrows() != kLayers ||
        matrixM->GetNcols() != kSamples) {
        throw std::runtime_error("全局模型 A/M 缺失或维度不是 28×5/5×28");
    }
    SeGlobalModel model;
    model.A.ResizeTo(kSamples, kLayers);
    model.M.ResizeTo(kLayers, kSamples);
    model.A = *matrixA;
    model.M = *matrixM;
    return model;
}

// 读取 data/<tableName> 的 du/v 边界、cell_sparse 与全部 cell_<iu>_<iv>/{A,M}；
// 对象缺失、长度或维度错误抛异常。
inline SeStripGrid LoadSeStripGrid(TFile& response, const char* tableName) {
    const TString prefix = TString::Format("data/%s/", tableName);
    const auto* duEdges = response.Get<TVectorD>((prefix + "du_edges").Data());
    const auto* vEdges = response.Get<TVectorD>((prefix + "v_edges").Data());
    const auto* sparseVec = response.Get<TVectorD>((prefix + "cell_sparse").Data());
    if (!duEdges || !vEdges || !sparseVec || duEdges->GetNoElements() < 2 ||
        vEdges->GetNoElements() < 2) {
        throw std::runtime_error("2D 响应表缺少 du/v 边界或 cell_sparse");
    }
    SeStripGrid grid;
    grid.nu = duEdges->GetNoElements() - 1;
    grid.nv = vEdges->GetNoElements() - 1;
    const int nCells = grid.nu * grid.nv;
    if (sparseVec->GetNoElements() != nCells)
        throw std::runtime_error("cell_sparse 长度与格数不一致");
    grid.duEdges.ResizeTo(*duEdges);
    grid.duEdges = *duEdges;
    grid.vEdges.ResizeTo(*vEdges);
    grid.vEdges = *vEdges;
    grid.cellSparse.assign(grid.nu, std::vector<double>(grid.nv, 0.));
    grid.cellA.assign(grid.nu, std::vector<TMatrixD>(grid.nv));
    grid.cellM.assign(grid.nu, std::vector<TMatrixD>(grid.nv));
    for (int iv = 0; iv < grid.nv; ++iv) {
        for (int iu = 0; iu < grid.nu; ++iu) {
            const int cell = iv * grid.nu + iu;
            grid.cellSparse[iu][iv] = (*sparseVec)(cell);
            const TString cellPrefix = prefix + TString::Format("cell_%d_%d/", iu, iv);
            const auto* matrixA = response.Get<TMatrixD>(cellPrefix + "A");
            const auto* matrixM = response.Get<TMatrixD>(cellPrefix + "M");
            if (!matrixA || !matrixM || matrixA->GetNrows() != kSamples ||
                matrixA->GetNcols() != kLayers || matrixM->GetNrows() != kLayers ||
                matrixM->GetNcols() != kSamples) {
                throw std::runtime_error("2D 响应表格矩阵缺失或维度错误");
            }
            grid.cellA[iu][iv].ResizeTo(kSamples, kLayers);
            grid.cellA[iu][iv] = *matrixA;
            grid.cellM[iu][iv].ResizeTo(kLayers, kSamples);
            grid.cellM[iu][iv] = *matrixM;
        }
    }
    return grid;
}
}  // namespace SeStrip

#endif
