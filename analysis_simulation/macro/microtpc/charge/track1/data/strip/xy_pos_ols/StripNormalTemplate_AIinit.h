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
    std::vector<double> duEdges;                  // Δu 格边界（mm），长度 nu+1
    std::vector<double> vEdges;                   // v 格边界（mm），长度 nv+1
    std::vector<double> duCenters;                // Δu 格中心（mm），长度 nu
    std::vector<std::vector<TMatrixD>> cellA;     // [iu][iv]，27×5 响应 A（无量纲）
    std::vector<std::vector<TMatrixD>> cellM;     // [iu][iv]，5×27 加权最小二乘 M（无量纲）
};

// 读取 data/global_<axis>/wave5ns(140×5)，返回 m=5*j（j=1..27）采样的 27×5 全局 A。
inline TMatrixD LoadGlobalA25ns(TFile& templateFile, const char* axis) {
    const TString axisName(axis);
    if (axisName != "X" && axisName != "Y")
        throw std::runtime_error("全局模板方向名必须为 X 或 Y");
    const TString name = TString::Format("data/global_%s/wave5ns", axis);
    const auto* wave = templateFile.Get<TMatrixD>(name.Data());
    if (!wave || wave->GetNrows() != kTemplateSamples5ns || wave->GetNcols() != kNLayers)
        throw std::runtime_error("全局 5 ns 模板缺失或维度不是 140×5");
    TMatrixD globalA(kSignalSamples, kNLayers);
    for (int row = 0; row < kSignalSamples; ++row) {
        for (int layer = 0; layer < kNLayers; ++layer)
            globalA(row, layer) = (*wave)(5 * (row + 1), layer);
    }
    return globalA;
}

// 由全局 A(27×5) 与 V=I27 调 SimAnalysis::Whiten 预计算全局 M(5×27)。
inline TMatrixD LoadGlobalM25ns(TFile& templateFile, const char* axis) {
    const TMatrixD globalA = LoadGlobalA25ns(templateFile, axis);
    TMatrixD unitV(kSignalSamples, kSignalSamples);
    for (int sample = 0; sample < kSignalSamples; ++sample)
        unitV(sample, sample) = 1.;
    return SimAnalysis::Whiten(globalA, unitV).M;
}

// 读取 data/strip_layer_<axis> 的 du/v 边界与全部 cell_<iu>_<iv>/wave5ns(140×5)，
// 返回 duCenters 与 m=5*j（j=1..27）采样的 27×5 cellA[iu][iv]；对象缺失或维度错误抛异常。
inline StripNormalTemplate LoadStripLayerA25ns(TFile& templateFile, const char* axis) {
    const TString axisName(axis);
    if (axisName != "X" && axisName != "Y")
        throw std::runtime_error("条层模板方向名必须为 X 或 Y");
    const TString prefix = TString::Format("data/strip_layer_%s/", axis);
    const auto* duEdges = templateFile.Get<TVectorD>((prefix + "du_edges").Data());
    const auto* vEdges = templateFile.Get<TVectorD>((prefix + "v_edges").Data());
    if (!duEdges || !vEdges || duEdges->GetNoElements() < 2 || vEdges->GetNoElements() < 2)
        throw std::runtime_error("条层模板缺少 du/v 边界");
    const int nu = static_cast<int>(duEdges->GetNoElements()) - 1;
    const int nv = static_cast<int>(vEdges->GetNoElements()) - 1;
    StripNormalTemplate grid;
    grid.duEdges.resize(nu + 1);
    for (int iu = 0; iu <= nu; ++iu)
        grid.duEdges[iu] = (*duEdges)(iu);
    grid.vEdges.resize(nv + 1);
    for (int iv = 0; iv <= nv; ++iv)
        grid.vEdges[iv] = (*vEdges)(iv);
    grid.duCenters.resize(nu);
    for (int iu = 0; iu < nu; ++iu)
        grid.duCenters[iu] = 0.5 * (grid.duEdges[iu] + grid.duEdges[iu + 1]);
    grid.cellA.resize(nu);
    for (int iu = 0; iu < nu; ++iu) {
        grid.cellA[iu].resize(nv);
        for (int iv = 0; iv < nv; ++iv) {
            const TString cellName = prefix + TString::Format("cell_%d_%d/wave5ns", iu, iv);
            const auto* cellWave = templateFile.Get<TMatrixD>(cellName.Data());
            if (!cellWave || cellWave->GetNrows() != kTemplateSamples5ns ||
                cellWave->GetNcols() != kNLayers) {
                throw std::runtime_error("条层模板 cell 波形缺失或维度不是 140×5");
            }
            grid.cellA[iu][iv].ResizeTo(kSignalSamples, kNLayers);
            for (int row = 0; row < kSignalSamples; ++row) {
                for (int layer = 0; layer < kNLayers; ++layer)
                    grid.cellA[iu][iv](row, layer) = (*cellWave)(5 * (row + 1), layer);
            }
        }
    }
    return grid;
}

// 由条层 A(27×5) 与 V=I27 调 SimAnalysis::Whiten 预计算全部 cellM[iu][iv](5×27)。
inline StripNormalTemplate LoadStripLayerM25ns(TFile& templateFile, const char* axis) {
    StripNormalTemplate grid = LoadStripLayerA25ns(templateFile, axis);
    TMatrixD unitV(kSignalSamples, kSignalSamples);
    for (int sample = 0; sample < kSignalSamples; ++sample)
        unitV(sample, sample) = 1.;
    grid.cellM.resize(grid.cellA.size());
    for (size_t iu = 0; iu < grid.cellA.size(); ++iu) {
        grid.cellM[iu].resize(grid.cellA[iu].size());
        for (size_t iv = 0; iv < grid.cellA[iu].size(); ++iv) {
            const TMatrixD matrixM = SimAnalysis::Whiten(grid.cellA[iu][iv], unitV).M;
            grid.cellM[iu][iv].ResizeTo(kNLayers, kSignalSamples);
            grid.cellM[iu][iv] = matrixM;
        }
    }
    return grid;
}

// Δu 格支持半宽（mm），取 duEdges 首尾差的一半。
inline double NormalDuHalfMm(const StripNormalTemplate& grid) {
    const int nu = static_cast<int>(grid.duEdges.size()) - 1;
    return 0.5 * (grid.duEdges[nu] - grid.duEdges[0]);
}

// 由 Δu（mm）查 duEdges 格号并钳到 [0,nu-1]。
inline int NormalDuCellIndex(const StripNormalTemplate& grid, double deltaU) {
    const int nu = static_cast<int>(grid.duEdges.size()) - 1;
    const double duMin = grid.duEdges[0];
    const double duMax = grid.duEdges[nu];
    return std::clamp(
        static_cast<int>(std::floor((deltaU - duMin) / (duMax - duMin) * nu)), 0, nu - 1);
}

// 将正交坐标 v（mm）按 vMin..vMax 周期折叠后由 vEdges 得 iv 并钳到 [0,nv-1]。
inline int NormalFoldVIndex(const StripNormalTemplate& grid, double v) {
    const int nv = static_cast<int>(grid.vEdges.size()) - 1;
    const double vMin = grid.vEdges[0];
    const double vMax = grid.vEdges[nv];
    const double vPeriod = vMax - vMin;
    const double vRaw = v - vMin;
    const double vFold = vMin + (vRaw - vPeriod * std::floor(vRaw / vPeriod));
    return std::clamp(
        static_cast<int>(std::floor((vFold - vMin) / (vMax - vMin) * nv)), 0, nv - 1);
}

// 对 Δu（mm）在格中心间线性插值同 iv 相邻格 A(27×5)，超出端点钳到端格；
// 返回 A_interp=(1-f)A_left+fA_right（无量纲），v（mm）按周期折叠定 iv。
inline TMatrixD EvalInterpA25ns(const StripNormalTemplate& grid, double deltaU, double v) {
    const int nu = static_cast<int>(grid.duCenters.size());
    const int iv = NormalFoldVIndex(grid, v);
    int leftCell = 0;
    if (deltaU >= grid.duCenters[nu - 1]) {
        leftCell = nu - 1;
    } else if (deltaU > grid.duCenters[0]) {
        while (leftCell + 1 < nu && deltaU > grid.duCenters[leftCell + 1])
            ++leftCell;
    }
    int rightCell = leftCell;
    double fraction = 0.;
    if (deltaU > grid.duCenters[0] && deltaU < grid.duCenters[nu - 1]) {
        rightCell = leftCell + 1;
        fraction = (deltaU - grid.duCenters[leftCell]) /
                   (grid.duCenters[rightCell] - grid.duCenters[leftCell]);
    }
    const TMatrixD& leftMatrix = grid.cellA[leftCell][iv];
    const TMatrixD& rightMatrix = grid.cellA[rightCell][iv];
    TMatrixD interpolated(kSignalSamples, kNLayers);
    for (int row = 0; row < kSignalSamples; ++row) {
        for (int layer = 0; layer < kNLayers; ++layer) {
            interpolated(row, layer) = (1. - fraction) * leftMatrix(row, layer) +
                                       fraction * rightMatrix(row, layer);
        }
    }
    return interpolated;
}
}  // namespace Track1StripOls

#endif
