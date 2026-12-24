#pragma once

#include <TH1D.h>

#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace AnalysisStatistics {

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

}  // namespace AnalysisStatistics
