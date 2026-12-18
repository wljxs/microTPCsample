#ifndef TRACK1_STRIP_SEG_STRIP_SUBZ_TEMPLATE_AIINIT_H
#define TRACK1_STRIP_SEG_STRIP_SUBZ_TEMPLATE_AIINIT_H

#include <TFile.h>
#include <TMatrixD.h>
#include <TParameter.h>
#include <TString.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace Track1StripSeg {
constexpr int kSubZTemplateLayers = 5;
constexpr int kSubZTemplateSamples5ns = 140;
constexpr int kSubZTemplateSignal = 27;
constexpr int kSubZTemplateExpectedBins = 10;

// 子 z 桶模板：du 方向 8 格、v 方向 5(X)/4(Y) 格，每格 140×50（列 layer*10+iz）5 ns 平均波形；
// tierLower/Upper 为五层 z 界（mm，旧 zbin 8 位圆整值）。
struct StripSubZTemplate {
    std::vector<double> duCenters;                // du 方向单元中心（mm）
    double vMin;                                  // v 起点（mm）
    double vPeriod;                               // v 周期（mm）
    double tierLower[kSubZTemplateLayers];        // 各层 z 下界（mm）
    double tierUpper[kSubZTemplateLayers];        // 各层 z 上界（mm）
    int nSubZBins;                                // 每层 z 子桶数（固定 10）
    std::vector<std::vector<TMatrixD>> wave5ns;   // [iu][iv]，每 cell 140×50，列 layer*10+iz
};

// 读取 data/strip_subz_<axis> 的边界/层界/nz_sub 与全部 cell wave5ns(140×50)；对象缺失或维度错误抛异常。
inline StripSubZTemplate LoadStripSubZTemplate(TFile& templateFile, const char* axis) {
    const TString axisName(axis);
    if (axisName != "X" && axisName != "Y")
        throw std::runtime_error("子 z 模板方向名必须为 X 或 Y");
    const TString prefix = TString::Format("data/strip_subz_%s/", axis);
    const auto* duEdges = templateFile.Get<TVectorD>((prefix + "du_edges").Data());
    const auto* vEdges = templateFile.Get<TVectorD>((prefix + "v_edges").Data());
    const auto* lowerVec = templateFile.Get<TVectorD>((prefix + "tier_lower").Data());
    const auto* upperVec = templateFile.Get<TVectorD>((prefix + "tier_upper").Data());
    const auto* nzSubParam = templateFile.Get<TParameter<int>>((prefix + "nz_sub").Data());
    if (!duEdges || !vEdges || !lowerVec || !upperVec || !nzSubParam)
        throw std::runtime_error("子 z 模板缺少 du/v 边界、tier 元数据或 nz_sub");
    if (lowerVec->GetNoElements() != kSubZTemplateLayers ||
        upperVec->GetNoElements() != kSubZTemplateLayers)
        throw std::runtime_error("子 z 模板 tier 向量长度不是 5");
    const int nSubZ = nzSubParam->GetVal();
    if (nSubZ != kSubZTemplateExpectedBins)
        throw std::runtime_error("子 z 模板 nz_sub 不是 10");
    const int nu = duEdges->GetNoElements() - 1;
    const int nv = vEdges->GetNoElements() - 1;
    if (nu < 1 || nv < 1)
        throw std::runtime_error("子 z 模板 du/v 边界数无效");
    StripSubZTemplate table;
    table.vMin = (*vEdges)(0);
    table.vPeriod = (*vEdges)(nv) - table.vMin;
    if (!(table.vPeriod > 0.))
        throw std::runtime_error("子 z 模板 v 周期无效");
    table.nSubZBins = nSubZ;
    table.duCenters.resize(nu);
    for (int iu = 0; iu < nu; ++iu)
        table.duCenters[iu] = 0.5 * ((*duEdges)(iu) + (*duEdges)(iu + 1));
    for (int layer = 0; layer < kSubZTemplateLayers; ++layer) {
        table.tierLower[layer] = (*lowerVec)(layer);
        table.tierUpper[layer] = (*upperVec)(layer);
    }
    table.wave5ns.resize(nu);
    for (int iu = 0; iu < nu; ++iu) {
        table.wave5ns[iu].resize(nv);
        for (int iv = 0; iv < nv; ++iv) {
            const TString cellName = prefix + TString::Format("cell_%d_%d/wave5ns", iu, iv);
            const auto* cellWave = templateFile.Get<TMatrixD>(cellName.Data());
            if (!cellWave || cellWave->GetNrows() != kSubZTemplateSamples5ns ||
                cellWave->GetNcols() != kSubZTemplateLayers * nSubZ) {
                throw std::runtime_error("子 z 模板 cell 波形缺失或维度不是 140×50");
            }
            table.wave5ns[iu][iv].ResizeTo(kSubZTemplateSamples5ns,
                                           kSubZTemplateLayers * nSubZ);
            table.wave5ns[iu][iv] = *cellWave;
        }
    }
    return table;
}

// 取单层 27 个 25 ns 样本(j=1..27)：v 周期折叠得 iv，Δu 在相邻 du 格中心间线性插值，
// 按 z 取子 z 桶列 layer*10+iz，采样 5 ns 网格 m=5*j，与旧 zbin 查表一致；返回 27 维列向量。
inline TVectorD EvalSubZTemplate25ns(const StripSubZTemplate& table, double du, double v,
                                     int layer, double z) {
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
    const double low = table.tierLower[layer];
    const double high = table.tierUpper[layer];
    const int iz = std::clamp(
        static_cast<int>(std::floor((z - low) / (high - low) * table.nSubZBins)),
        0, table.nSubZBins - 1);
    const int sourceColumn = layer * table.nSubZBins + iz;
    const TMatrixD& leftWave = table.wave5ns[leftCell][iv];
    const TMatrixD& rightWave = table.wave5ns[rightCell][iv];
    TVectorD column(kSubZTemplateSignal);
    for (int row = 0; row < kSubZTemplateSignal; ++row) {
        const int sample = 5 * (row + 1);
        const double leftValue = leftWave(sample, sourceColumn);
        const double rightValue = rightWave(sample, sourceColumn);
        column(row) = (1. - fraction) * leftValue + fraction * rightValue;
    }
    return column;
}
}  // namespace Track1StripSeg

#endif
