#ifndef TRACK1_STRIP_SEG_STRIP_LAYER_TEMPLATE_AIINIT_H
#define TRACK1_STRIP_SEG_STRIP_LAYER_TEMPLATE_AIINIT_H

#include <TFile.h>
#include <TMatrixD.h>
#include <TString.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace Track1StripSeg {
constexpr int kLayerTemplateLayers = 5;
constexpr int kLayerTemplateSamples5ns = 140;
constexpr int kLayerTemplateSignal = 27;

// 层模板（无 z 细分）：du 方向 8 格、v 方向 5(X)/4(Y) 格，每格每层 140 点 5 ns 平均波形；
// tierLower/Upper/Center 为五层 z 界与中心（mm，全精度）。
struct StripLayerTemplate {
    std::vector<double> duCenters;                // du 方向单元中心（mm）
    double vMin = 0.;                             // v 起点（mm）
    double vPeriod = 0.;                          // v 周期（mm）
    double tierLower[kLayerTemplateLayers]{};     // 各层 z 下界（mm）
    double tierUpper[kLayerTemplateLayers]{};     // 各层 z 上界（mm）
    double tierCenter[kLayerTemplateLayers]{};    // 各层 z 中心（mm）
    std::vector<std::vector<TMatrixD>> wave5ns;   // [iu][iv]，每 cell 140×5，5 ns 平均波形
};

// 读取 data/strip_layer_<axis> 的边界/层界与全部 cell/ wave5ns(140×5)；对象缺失或维度错误抛异常。
inline StripLayerTemplate LoadStripLayerTemplate(TFile& templateFile, const char* axis) {
    const TString axisName(axis);
    if (axisName != "X" && axisName != "Y")
        throw std::runtime_error("层模板方向名必须为 X 或 Y");
    const TString prefix = TString::Format("data/strip_layer_%s/", axis);
    const auto* duEdges = templateFile.Get<TVectorD>((prefix + "du_edges").Data());
    const auto* vEdges = templateFile.Get<TVectorD>((prefix + "v_edges").Data());
    const auto* lowerVec = templateFile.Get<TVectorD>((prefix + "tier_lower").Data());
    const auto* upperVec = templateFile.Get<TVectorD>((prefix + "tier_upper").Data());
    const auto* centerVec = templateFile.Get<TVectorD>((prefix + "tier_center").Data());
    if (!duEdges || !vEdges || !lowerVec || !upperVec || !centerVec)
        throw std::runtime_error("层模板缺少 du/v 边界或 tier 元数据");
    if (lowerVec->GetNoElements() != kLayerTemplateLayers ||
        upperVec->GetNoElements() != kLayerTemplateLayers ||
        centerVec->GetNoElements() != kLayerTemplateLayers)
        throw std::runtime_error("层模板 tier 向量长度不是 5");
    const int nu = duEdges->GetNoElements() - 1;
    const int nv = vEdges->GetNoElements() - 1;
    if (nu < 1 || nv < 1)
        throw std::runtime_error("层模板 du/v 边界数无效");
    StripLayerTemplate table;
    table.duCenters.resize(nu);
    for (int iu = 0; iu < nu; ++iu)
        table.duCenters[iu] = 0.5 * ((*duEdges)(iu) + (*duEdges)(iu + 1));
    table.vMin = (*vEdges)(0);
    table.vPeriod = (*vEdges)(nv) - table.vMin;
    if (!(table.vPeriod > 0.))
        throw std::runtime_error("层模板 v 周期无效");
    for (int layer = 0; layer < kLayerTemplateLayers; ++layer) {
        table.tierLower[layer] = (*lowerVec)(layer);
        table.tierUpper[layer] = (*upperVec)(layer);
        table.tierCenter[layer] = (*centerVec)(layer);
    }
    table.wave5ns.resize(nu);
    for (int iu = 0; iu < nu; ++iu) {
        table.wave5ns[iu].resize(nv);
        for (int iv = 0; iv < nv; ++iv) {
            const TString cellName = prefix + TString::Format("cell_%d_%d/wave5ns", iu, iv);
            const auto* cellWave = templateFile.Get<TMatrixD>(cellName.Data());
            if (!cellWave || cellWave->GetNrows() != kLayerTemplateSamples5ns ||
                cellWave->GetNcols() != kLayerTemplateLayers) {
                throw std::runtime_error("层模板 cell 波形缺失或维度不是 140×5");
            }
            table.wave5ns[iu][iv].ResizeTo(kLayerTemplateSamples5ns, kLayerTemplateLayers);
            table.wave5ns[iu][iv] = *cellWave;
        }
    }
    return table;
}

// 读取 data/global_<axis>/wave5ns(140×5)，返回 j=1..27 的 25 ns 采样矩阵 27×5。
inline TMatrixD LoadGlobalTemplate25ns(TFile& templateFile, const char* axis) {
    const TString name = TString::Format("data/global_%s/wave5ns", axis);
    const auto* wave = templateFile.Get<TMatrixD>(name.Data());
    if (!wave || wave->GetNrows() != kLayerTemplateSamples5ns ||
        wave->GetNcols() != kLayerTemplateLayers)
        throw std::runtime_error("全局 5 ns 模板缺失或维度不是 140×5");
    TMatrixD globalA27(kLayerTemplateSignal, kLayerTemplateLayers);
    for (int row = 0; row < kLayerTemplateSignal; ++row) {
        for (int layer = 0; layer < kLayerTemplateLayers; ++layer)
            globalA27(row, layer) = (*wave)(5 * (row + 1), layer);
    }
    return globalA27;
}

// 取单层 27 个 25 ns 样本(j=1..27)：v 周期折叠得 iv，Δu 在相邻 du 格中心间线性插值，
// 取 5 ns 网格 m=5*j 采样，与旧 linear_2p 无 z 查表一致；返回 27 维列向量。
inline TVectorD EvalLayerTemplate25ns(const StripLayerTemplate& table, double du, double v,
                                      int layer) {
    const int nu = static_cast<int>(table.duCenters.size());
    const int nv = static_cast<int>(table.wave5ns[0].size());
    const double vRaw = v - table.vMin;
    const double vFold = table.vMin + (vRaw - table.vPeriod * std::floor(vRaw / table.vPeriod));
    const double vScaled = (vFold - table.vMin) / table.vPeriod * nv;
    const int iv = std::clamp(static_cast<int>(std::floor(vScaled)), 0, nv - 1);
    const double lastCenter = table.duCenters[nu - 1];
    int leftCell = 0;
    if (du >= lastCenter) {
        leftCell = nu - 1;
    } else if (du > table.duCenters[0]) {
        while (leftCell + 1 < nu && du > table.duCenters[leftCell + 1])
            ++leftCell;
    }
    int rightCell = leftCell;
    double fraction = 0.;
    if (du > table.duCenters[0] && du < lastCenter) {
        rightCell = leftCell + 1;
        fraction = (du - table.duCenters[leftCell]) /
                   (table.duCenters[rightCell] - table.duCenters[leftCell]);
    }
    const TMatrixD& leftWave = table.wave5ns[leftCell][iv];
    const TMatrixD& rightWave = table.wave5ns[rightCell][iv];
    TVectorD column(kLayerTemplateSignal);
    for (int row = 0; row < kLayerTemplateSignal; ++row) {
        const int sample = 5 * (row + 1);
        const double leftValue = leftWave(sample, layer);
        const double rightValue = rightWave(sample, layer);
        column(row) = (1. - fraction) * leftValue + fraction * rightValue;
    }
    return column;
}
}  // namespace Track1StripSeg

#endif
