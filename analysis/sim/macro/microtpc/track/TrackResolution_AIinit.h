#pragma once
// 旧 track_draw 的直接统计量与高斯核心拟合，供径迹绘图入口复用。
#include "../../../pubilc/ResidualStats_AIinit.h"
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TH1D.h>
#include <TMath.h>

#include <cmath>
#include <limits>
#include <vector>

namespace track_plot {
struct Resolution {
    int events = 0, gaussian_status = -1, gaussian_ndf = 0;
    double bias = std::numeric_limits<double>::quiet_NaN(), standard_deviation = bias, rmse = bias,
           gaussian_mean = bias, gaussian_mean_error = bias,
           gaussian_sigma = bias, gaussian_sigma_error = bias, gaussian_chi2 = bias;
};

// 先统计全部有效残差的 bias、样本标准差和 RMSE，再单独拟合 Gaussian 核心。
inline Resolution measure_resolution(const std::vector<double>& vec_res, const char* name, TF1& f_gaussian) {
    Resolution result;
    result.events = vec_res.size();
    if (vec_res.empty())
        return result;
    const auto summary = SimAnalysis::ComputeResidualSummary(vec_res, true);
    result.bias = summary.bias;
    result.standard_deviation = summary.sd;
    result.rmse = summary.rmse;

    // 少于 30 个样本只保留直接统计量；分位数用于确定 Gaussian 拟合尺度。
    if (vec_res.size() < 30)
        return result;
    auto vec_res_copy = vec_res;
    double probabilities[]{.16, .5, .84}, quantiles[3]{};
    TMath::Quantiles(vec_res_copy.size(), 3, vec_res_copy.data(), quantiles, probabilities, false);
    const double median = quantiles[1], scale = .5 * (quantiles[2] - quantiles[0]);
    if (!(scale > 0.))
        return result;
    // Gaussian 核心的分箱和拟合范围沿用原分析，与展示范围及长尾无关。
    TH1D h_core(name, "", 180, median - 5. * scale, median + 5. * scale);
    h_core.SetDirectory(nullptr);
    for (double value : vec_res)
        h_core.Fill(value);
    f_gaussian.SetRange(median - 2. * scale, median + 2. * scale);
    f_gaussian.SetParameters(h_core.GetMaximum(), median, scale);
    f_gaussian.SetParLimits(0, 0., 10. * vec_res.size());
    f_gaussian.SetParLimits(2, .05 * scale, 10. * scale);
    TFitResultPtr fit_result = h_core.Fit(&f_gaussian, "Q0RSIN");
    result.gaussian_status = int(fit_result);
    result.gaussian_ndf = f_gaussian.GetNDF();
    result.gaussian_chi2 = f_gaussian.GetChisquare();
    if (result.gaussian_status == 0 &&
        (fit_result->CovMatrixStatus() != 3 || result.gaussian_ndf <= 0 ||
         !std::isfinite(f_gaussian.GetParError(2)) || f_gaussian.GetParError(2) <= 0. ||
         f_gaussian.GetParameter(2) <= .0501 * scale || f_gaussian.GetParameter(2) >= 9.999 * scale))
        result.gaussian_status = -2;
    if (result.gaussian_status == 0) {
        result.gaussian_mean = f_gaussian.GetParameter(1);
        result.gaussian_mean_error = f_gaussian.GetParError(1);
        result.gaussian_sigma = f_gaussian.GetParameter(2);
        result.gaussian_sigma_error = f_gaussian.GetParError(2);
    }
    return result;
}
} // namespace track_plot
