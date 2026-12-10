#include "Algorithm/AnalysisPlotUtils.h"

#include <TF1.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>

#include <algorithm>
#include <cmath>

namespace AnalysisPlotUtils {

GaussianHistogramResult FitGaussianHistogram(
    const std::vector<double>& values,
    const std::string& histogramName,
    const std::string& histogramTitle,
    int bins, double minimum, double maximum,
    const std::string& fitName) {
  GaussianHistogramResult output;
  // 步骤 1：关闭 ROOT 自动目录登记，由返回值的 unique_ptr 明确持有直方图。
  // 这样在已有输出文件中创建同名拟合图时不会覆盖原直方图。
  const Bool_t addDirectory = TH1::AddDirectoryStatus();
  TH1::AddDirectory(kFALSE);
  output.histogram = std::make_unique<TH1D>(
      histogramName.c_str(), histogramTitle.c_str(), bins, minimum, maximum);
  TH1::AddDirectory(addDirectory);
  // 步骤 2：只填入有限数据；NaN/Inf 不进入统计量或拟合。
  for (const double value : values)
    if (std::isfinite(value)) output.histogram->Fill(value);

  TH1D& histogram = *output.histogram;
  // 步骤 3：低统计或无效坐标范围不强行拟合，返回 valid=false 的结果。
  if (histogram.GetEntries() < 20 || histogram.GetMaximum() <= 0. ||
      bins <= 0 || !(maximum > minimum))
    return output;
  // 步骤 4：从最高 bin 和 RMS 估计第一次拟合的中心、宽度及范围。
  const double binWidth = histogram.GetBinWidth(1);
  const double peak = histogram.GetBinCenter(histogram.GetMaximumBin());
  const double initialHalfWidth = std::min(
      0.25 * (maximum - minimum),
      std::max(8. * binWidth, histogram.GetRMS()));
  TF1 fitFunction(fitName.c_str(), "gaus",
                  std::max(minimum, peak - initialHalfWidth),
                  std::min(maximum, peak + initialHalfWidth));
  fitFunction.SetParameters(
      histogram.GetMaximum(), peak,
      std::max(4. * binWidth, 0.5 * initialHalfWidth));
  // 步骤 5：第一次拟合只定位高斯核心，不把临时拟合函数保存在直方图中。
  if (histogram.Fit(&fitFunction, "QNR") != 0 ||
      !(std::abs(fitFunction.GetParameter(2)) > 0.))
    return output;

  // 步骤 6：围绕第一次的 mean，以约 +/-2 sigma 对核心区再次拟合。
  const double firstMean = fitFunction.GetParameter(1);
  const double firstSigma = std::abs(fitFunction.GetParameter(2));
  const double finalHalfWidth = std::max(8. * binWidth, 2. * firstSigma);
  fitFunction.SetRange(std::max(minimum, firstMean - finalHalfWidth),
                       std::min(maximum, firstMean + finalHalfWidth));
  if (histogram.Fit(&fitFunction, "QRS0") != 0) return output;

  // 步骤 7：保存最终参数和误差；最终 TF1 已附着在返回的直方图上。
  output.fit.mean = fitFunction.GetParameter(1);
  output.fit.sigma = std::abs(fitFunction.GetParameter(2));
  output.fit.meanError = fitFunction.GetParError(1);
  output.fit.sigmaError = fitFunction.GetParError(2);
  output.fit.valid = std::isfinite(output.fit.mean) &&
                     std::isfinite(output.fit.sigma) && output.fit.sigma > 0.;
  return output;
}

void DrawMatrixWithValues(TH2D* histogram, const char* format) {
  histogram->DrawCopy("COLZ");
  TLatex valueLabel;
  valueLabel.SetTextAlign(22);
  valueLabel.SetTextFont(42);
  valueLabel.SetTextSize(0.035);
  valueLabel.SetTextColor(kBlack);
  for (int x = 1; x <= histogram->GetNbinsX(); ++x)
    for (int y = 1; y <= histogram->GetNbinsY(); ++y)
      valueLabel.DrawLatex(
          histogram->GetXaxis()->GetBinCenter(x),
          histogram->GetYaxis()->GetBinCenter(y),
          Form(format, histogram->GetBinContent(x, y)));
}

void DrawResidualPair(TH1D* x, TH1D* y) {
  x->SetStats(false);
  y->SetStats(false);
  x->SetLineColor(kBlue + 1);
  y->SetLineColor(kRed + 1);
  x->SetMaximum(1.15 * std::max(x->GetMaximum(), y->GetMaximum()));
  x->DrawCopy("HIST");
  y->DrawCopy("HIST SAME");
  TLegend legend(0.58, 0.76, 0.88, 0.88);
  legend.AddEntry(x, "X", "l");
  legend.AddEntry(y, "Y", "l");
  legend.DrawClone();
}

}  // namespace AnalysisPlotUtils
