#pragma once

#include <TH1D.h>

#include <limits>
#include <memory>
#include <string>
#include <vector>

class TH2D;

// 只负责建立和绘制 ROOT 图形，不参与 cluster、协方差或径迹数值计算。
namespace AnalysisPlotUtils {

struct GaussianResult {
  double mean = std::numeric_limits<double>::quiet_NaN();
  double sigma = std::numeric_limits<double>::quiet_NaN();
  double meanError = std::numeric_limits<double>::quiet_NaN();
  double sigmaError = std::numeric_limits<double>::quiet_NaN();
  bool valid = false;
};

struct GaussianHistogramResult {
  std::unique_ptr<TH1D> histogram;
  GaussianResult fit;
};

// 用输入数据建立直方图并对峰中心做两步高斯拟合。最终拟合函数附着在直方图上。
GaussianHistogramResult FitGaussianHistogram(
    const std::vector<double>& values,
    const std::string& histogramName,
    const std::string& histogramTitle,
    int bins, double minimum, double maximum,
    const std::string& fitName);

// 绘制二维矩阵，同时在每个 bin 中标出数值。
void DrawMatrixWithValues(TH2D* histogram, const char* format);

// 将 X/Y 两个残差直方图叠加绘制，并生成图例。
void DrawResidualPair(TH1D* x, TH1D* y);

}  // namespace AnalysisPlotUtils
