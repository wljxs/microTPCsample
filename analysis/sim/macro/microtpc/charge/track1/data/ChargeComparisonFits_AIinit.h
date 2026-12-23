#ifndef TRACK1_CHARGE_COMPARISON_FITS_AIINIT_H
#define TRACK1_CHARGE_COMPARISON_FITS_AIINIT_H

#include "../../../../../pubilc/SimulationResponse.h"
#include <TF1.h>
#include <TFitResult.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TMath.h>
#include <array>
#include <map>

namespace Track1ChargeComparison {

constexpr int kLayers = SimWaveform::nLayers;
constexpr int kTotal = kLayers;
constexpr double kMissing = std::numeric_limits<double>::quiet_NaN();

struct ValidationEvent {
    std::array<double, kLayers + 1> truth{};
};

struct MethodEvent {
    bool is_success = false;
    std::array<double, kLayers + 1> charge{};
};

struct MethodResult {
    std::string name, source;
    bool is_layered = false;
    std::map<int, MethodEvent> rows[2];
};

struct ChargeResolution {
    int events = 0, gaussian_status = -1, gaussian_ndf = 0;
    double bias = std::numeric_limits<double>::quiet_NaN(), standard_deviation = bias, rmse = bias;
    double gaussian_amplitude = bias, gaussian_amplitude_error = bias, fit_low = bias, fit_high = bias;
    double gaussian_mean = bias, gaussian_mean_error = bias, gaussian_sigma = bias, gaussian_sigma_error = bias, gaussian_chi2 = bias;
};

// 全部有限样本计算直接统计；Gaussian仅拟合核心，分箱及拟合区间沿用track_draw。
inline ChargeResolution fit_charge_residual(const std::vector<double>& residuals, const char* name, TF1& f_gaussian) {
    ChargeResolution result;
    result.events = residuals.size();
    if (residuals.empty())
        return result;
    double sum = 0., squares = 0.;
    for (double res : residuals) {
        sum += res;
        squares += res * res;
    }
    result.bias = sum / residuals.size();
    double centered = 0.;
    for (double res : residuals)
        centered += (res - result.bias) * (res - result.bias);
    if (residuals.size() > 1)
        result.standard_deviation = std::sqrt(centered / (residuals.size() - 1));
    result.rmse = std::sqrt(squares / residuals.size());
    if (residuals.size() < 30)
        return result;
    auto copy = residuals;
    double probabilities[]{.16, .5, .84}, quantiles[3]{};
    TMath::Quantiles(copy.size(), 3, copy.data(), quantiles, probabilities, false);
    const double median = quantiles[1], scale = .5 * (quantiles[2] - quantiles[0]);
    if (!(scale > 0.))
        return result;
    TH1D h_histogram(name, "", 180, median - 5. * scale, median + 5. * scale);
    h_histogram.SetDirectory(nullptr);
    for (double res : residuals)
        h_histogram.Fill(res);
    result.fit_low = median - 2. * scale;
    result.fit_high = median + 2. * scale;
    f_gaussian.SetRange(result.fit_low, result.fit_high);
    f_gaussian.SetParameters(h_histogram.GetMaximum(), median, scale);
    f_gaussian.SetParLimits(0, 0., 10. * residuals.size());
    f_gaussian.SetParLimits(2, .05 * scale, 10. * scale);
    TFitResultPtr fitted = h_histogram.Fit(&f_gaussian, "Q0RSIN");
    result.gaussian_status = int(fitted);
    result.gaussian_ndf = f_gaussian.GetNDF();
    result.gaussian_chi2 = f_gaussian.GetChisquare();
    if (result.gaussian_status == 0 && (!fitted.Get() || fitted->CovMatrixStatus() != 3 || result.gaussian_ndf <= 0 ||
        !std::isfinite(f_gaussian.GetParError(2)) || f_gaussian.GetParError(2) <= 0. ||
        f_gaussian.GetParameter(2) <= .0501 * scale || f_gaussian.GetParameter(2) >= 9.999 * scale))
        result.gaussian_status = -2;
    if (result.gaussian_status == 0) {
        result.gaussian_amplitude = f_gaussian.GetParameter(0);
        result.gaussian_amplitude_error = f_gaussian.GetParError(0);
        result.gaussian_mean = f_gaussian.GetParameter(1);
        result.gaussian_mean_error = f_gaussian.GetParError(1);
        result.gaussian_sigma = f_gaussian.GetParameter(2);
        result.gaussian_sigma_error = f_gaussian.GetParError(2);
    }
    return result;
}

struct ResidualLineFit {
    int status = -1, events = 0, ndf = 0;
    double intercept = kMissing, slope = kMissing, intercept_error = kMissing, slope_error = kMissing;
    double chi2 = kMissing, low = kMissing, high = kMissing;
};

// 在全部配对点上用原来的无权 pol1 拟合绝对残差，保留拟合状态。
inline ResidualLineFit fit_residual_line(TGraph& graph) {
    ResidualLineFit fit;
    fit.events = graph.GetN();
    if (fit.events > 2 && graph.GetRMS(1) > 0.) {
        fit.low = *std::min_element(graph.GetX(), graph.GetX() + fit.events);
        fit.high = *std::max_element(graph.GetX(), graph.GetX() + fit.events);
        TF1 f_line("charge_residual_line", "pol1", fit.low, fit.high);
        fit.status = int(graph.Fit(&f_line, "QSN"));
        fit.ndf = f_line.GetNDF();
        fit.chi2 = f_line.GetChisquare();
        if (fit.status == 0) {
            fit.intercept = f_line.GetParameter(0);
            fit.slope = f_line.GetParameter(1);
            fit.intercept_error = f_line.GetParError(0);
            fit.slope_error = f_line.GetParError(1);
        }
    }
    return fit;
}

} // namespace Track1ChargeComparison
#endif
