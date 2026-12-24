#pragma once

#include <TH1D.h>

class TH2D;

// 只负责建立和绘制 ROOT 图形，不参与 cluster、协方差或径迹数值计算。
namespace AnalysisPlotUtils {

// 绘制二维矩阵，同时在每个 bin 中标出数值。
void DrawMatrixWithValues(TH2D* histogram, const char* format);

// 将 X/Y 两个残差直方图叠加绘制，并生成图例。
void DrawResidualPair(TH1D* x, TH1D* y);

}  // namespace AnalysisPlotUtils
