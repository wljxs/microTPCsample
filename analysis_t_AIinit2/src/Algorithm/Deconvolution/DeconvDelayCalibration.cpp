#include "Algorithm/Deconvolution/DeconvDelayCalibration.h"

#include "Algorithm/AnalysisUtils.h"
#include "Algorithm/WaveformAnalysis.h"
#include "Detector/Detector.h"
#include "Script/Base/RawDataParser.h"

#include <TF1.h>
#include <TFile.h>
#include <TParameter.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>

namespace DeconvDelayCalibration {
namespace {

struct MeanWaveform {
  std::vector<double> sum;
  int count = 0;

  template <typename T>
  void Add(const std::vector<T>& waveform) {
    if (sum.empty()) sum.assign(waveform.size(), 0.);
    if (sum.size() != waveform.size()) return;
    for (size_t sample = 0; sample < waveform.size(); ++sample)
      sum[sample] += waveform[sample];
    ++count;
  }

  std::vector<double> Mean() const {
    std::vector<double> mean = sum;
    if (count > 0)
      for (double& value : mean) value /= count;
    return mean;
  }
};

// 用 CR-RC 连续电离积分前沿模型 y(t) = B(t-t0)^2 + A(t-t0)^3 提取波形起跳零点 t0 [ns]
// 只拟合上升沿至峰值（y >= 0.01），完全不受下降沿拖尾差异影响，避免多自由度 NNLS 延迟向左漂移。
// 注意：模板和波形 simSum 在 t=0 处天然零基线、k=1,2 已在上升沿上，因此必须传 subtractBaseline=false。
bool FitOnsetT0(const std::vector<double>& waveform, double sampleInterval,
                bool subtractBaseline, double& t0Out) {
  const int n = static_cast<int>(waveform.size());
  if (n < 6 || !(sampleInterval > 0.)) return false;
  double base = 0.;
  if (subtractBaseline) {
    const int nBase = std::min(3, n);
    for (int k = 0; k < nBase; ++k) base += waveform[k];
    base /= nBase;
  }

  std::vector<double> y(n, 0.);
  int pk = 0;
  for (int k = 0; k < n; ++k) {
    y[k] = waveform[k] - base;
    if (y[k] > y[pk]) pk = k;
  }
  if (pk < 2 || !(y[pk] > 0.)) return false;
  const double ymax = y[pk];
  for (double& v : y) v /= ymax;

  // 仅取上升沿前段（最多 6 个采样点，约前 150 ns）：
  // 对 5 层（500 V）覆盖整个上升沿，对 9 层（250 V，上升沿达 235 ns）则避开后段近似线性平台，防止三次多项式把 t0 拉负。
  constexpr int kMaxOnsetPoints = 6;
  std::vector<double> tx, yx;
  for (int k = 0; k <= pk; ++k) {
    if (y[k] >= 0.01) {
      tx.push_back(k * sampleInterval);
      yx.push_back(y[k]);
      if (static_cast<int>(tx.size()) >= kMaxOnsetPoints) break;
    }
  }
  if (tx.size() < 4) return false;

  TGraph g(static_cast<int>(tx.size()), tx.data(), yx.data());
  TF1 f("fOnsetDelay",
        "x > [0] ? ([1]*TMath::Power(x-[0],2) + [2]*TMath::Power(x-[0],3)) : 0.0",
        tx.front() - 30., tx.back() + 5.);
  f.SetParameters(tx.front() - 15., 1e-4, -4e-7);
  f.SetParLimits(1, 0., 1.);
  if (g.Fit(&f, "RQ0") != 0) return false;
  const double t0 = f.GetParameter(0);
  if (!std::isfinite(t0) || t0 < tx.front() - 100. || t0 > tx.back()) return false;
  t0Out = t0;
  return true;
}

double FitDelay(const std::vector<double>& waveform,
                const Eigen::MatrixXd& response,
                int fitPoint, double sampleInterval,
                double scanMin, double scanMax, double scanStep) {
  double bestDelay = std::numeric_limits<double>::quiet_NaN();
  double bestResidual = std::numeric_limits<double>::infinity();
  const double maximumDelay =
      (static_cast<double>(waveform.size()) - fitPoint) * sampleInterval;
  const double upper = std::min(scanMax, maximumDelay);
  for (double delay = std::max(0., scanMin); delay <= upper + 1.e-9;
       delay += scanStep) {
    const auto shifted =
        AnalysisUtils::DelaySignal(waveform, delay / sampleInterval);
    std::vector<double> sample(shifted.begin(), shifted.begin() + fitPoint);
    auto [charge, residual] =
        AnalysisUtils::SolveNNLSLawHanson(sample, response);
    const double norm = std::sqrt(std::inner_product(
        sample.begin(), sample.end(), sample.begin(), 0.));
    const double relativeResidual =
        norm > 0. ? residual / norm
                  : std::numeric_limits<double>::infinity();
    if (relativeResidual < bestResidual) {
      bestResidual = relativeResidual;
      bestDelay = delay;
    }
  }
  return bestDelay;
}

// Relative timing is identifiable even when the absolute template delay fit
// sits on its scan boundary. Compare normalized shapes to avoid gain bias.
double FitRelativeChannelDelay(const std::vector<double>& waveform,
                               const std::vector<double>& reference,
                               double sampleInterval, int fitPoint) {
  if (waveform.size() != reference.size() || waveform.empty()) return 0.;
  auto normalize = [](const std::vector<double>& input) {
    std::vector<double> result = input;
    const size_t baselineSamples = std::min<size_t>(5, result.size());
    const double baseline = std::accumulate(
        result.begin(), result.begin() + baselineSamples, 0.) /
        baselineSamples;
    for (auto& value : result) value -= baseline;
    const double peak = *std::max_element(result.begin(), result.end());
    if (peak > 0.) for (auto& value : result) value /= peak;
    return result;
  };
  const auto strip = normalize(waveform);
  const auto mean = normalize(reference);
  double bestShift = 0., bestDifference = std::numeric_limits<double>::infinity();
  for (double shift = -20.; shift <= 20.; shift += 1.) {
    const auto aligned = AnalysisUtils::DelaySignal(strip, shift / sampleInterval);
    double difference = 0.;
    for (int sample = 5;
         sample < fitPoint && sample < static_cast<int>(aligned.size());
         ++sample)
      difference += std::pow(aligned[sample] - mean[sample], 2);
    if (difference < bestDifference) {
      bestDifference = difference;
      bestShift = shift;
    }
  }
  return bestShift;
}

void WriteMeanWaveform(TGraph& graph, const std::vector<double>& waveform,
                       double sampleInterval) {
  for (size_t sample = 0; sample < waveform.size(); ++sample)
    graph.SetPoint(static_cast<int>(sample), sample * sampleInterval,
                   waveform[sample]);
}

}  // namespace

bool Calibrate(
    RawDataParser& parser,
    TTree& trackTree,
    const std::vector<std::shared_ptr<Detector>>& detectors,
    const std::map<int, std::map<int, std::vector<float>>>& pedestal,
    const Eigen::MatrixXd (&response)[kDirections],
    const DeconvCuts& cuts,
    const Settings& settings,
    Result& result) {
  if (settings.entries <= 0 ||
      !(settings.sampleInterval > 0.) || !(settings.scanStep > 0.) ||
      settings.scanMax < settings.scanMin || settings.minimumHits < 1 ||
      cuts.fit_point[0] <= 0 || cuts.fit_point[1] <= 0 || settings.outputFile.empty())
    return false;

  MeanWaveform stripMean[kDirections][kStrips];
  MeanWaveform directionMean[kDirections];
  MeanWaveform directionOnsetMean[kDirections]; // 排除弱边条 (<=300) 与压缩/饱和条 (>=1500)，专用于前沿 t0 标定

  int eventID = 0;
  trackTree.SetBranchAddress("eventID", &eventID);
  for (long long entry = 0; entry < settings.entries; ++entry) {
    trackTree.GetEntry(entry);
    double eventShift = 0.;
    if (settings.eventTimeShiftNs) {
      if (eventID < 0 ||
          eventID >= static_cast<int>(settings.eventTimeShiftNs->size()) ||
          !std::isfinite(settings.eventTimeShiftNs->at(eventID))) continue;
      eventShift = settings.eventTimeShiftNs->at(eventID);
    }
    const auto rawMap = parser.LoadEvent(eventID);
    for (const auto& detector : detectors) {
      if (!detector) continue;
      const auto rawIt = rawMap.find(detector->GetID());
      if (rawIt == rawMap.end()) continue;
      const auto pedestalIt = pedestal.find(detector->GetID());
      if (pedestalIt == pedestal.end()) continue;
      for (const auto& raw : rawIt->second) {
        if (raw.type < 0 || raw.type >= kDirections || raw.stripID < 1 ||
            raw.stripID > kStrips ||
            raw.adc.size() < static_cast<size_t>(cuts.fit_point[raw.type]))
          continue;
        if (detector->GetBadStripMask() &&
            detector->GetBadStripMask()->IsBad(raw.type, raw.stripID))
          continue;
        const auto pedestalType = pedestalIt->second.find(raw.type);
        if (pedestalType == pedestalIt->second.end()) continue;
        const auto& pedestalRms = pedestalType->second;
        const double noise =
            raw.stripID <= static_cast<int>(pedestalRms.size())
                ? 5. * pedestalRms[raw.stripID - 1]
                : 0.;
        const auto waveform = eventShift == 0. ?
            std::vector<double>(raw.adc.begin(), raw.adc.end()) :
            AnalysisUtils::DelaySignal(raw.adc, eventShift / settings.sampleInterval);
        StripHitDeconv feature{};
        if (!AnalyzeWaveformFeatures(waveform, noise, 0., &feature,
                                     settings.sampleInterval, nullptr,
                                     cuts.maxFwhmSamples, cuts.maxRiseSamples))
          continue;
        stripMean[raw.type][raw.stripID - 1].Add(waveform);
        directionMean[raw.type].Add(waveform);
        if (feature.amp > 300. && feature.amp < 1500.)
          directionOnsetMean[raw.type].Add(waveform);
      }
    }
  }
  trackTree.ResetBranchAddresses();

  // 方向绝对延迟优先使用前沿二次+三次起跳模型 y(t)=B(t-t0)^2+A(t-t0)^3（在未饱和高信噪比平均波形上标定），
  // 彻底避免多自由度 NNLS 延迟向搜索左边界漂移；若拟合失败则安全回退到原 FitDelay。
  const double searchHalfWidth = 0.4 * settings.sampleInterval;
  double directionSearchMin[kDirections]{};
  double directionSearchMax[kDirections]{};
  for (int type = 0; type < kDirections; ++type) {
    const double coarseDelay =
        cuts.delayindex2d[type] * settings.sampleInterval;
    directionSearchMin[type] =
        std::max(settings.scanMin, coarseDelay - searchHalfWidth);
    directionSearchMax[type] =
        std::min(settings.scanMax, coarseDelay + searchHalfWidth);

    const int fitPoints = cuts.fit_point[type];
    std::vector<double> simSum(fitPoints, 0.);
    for (int k = 0; k < fitPoints && k < response[type].rows(); ++k)
      for (int t = 0; t < response[type].cols(); ++t)
        simSum[k] += response[type](k, t);
    const auto& expMeanForOnset = (directionOnsetMean[type].count >= 50)
        ? directionOnsetMean[type].Mean() : directionMean[type].Mean();
    double t0Sim = 0., t0Exp = 0.;
    const bool onsetOk = FitOnsetT0(simSum, settings.sampleInterval, false, t0Sim) &&
                         FitOnsetT0(expMeanForOnset, settings.sampleInterval, true, t0Exp);
    if (onsetOk) {
      result.directionDelay[type] = std::clamp(
          t0Exp - t0Sim, settings.scanMin, settings.scanMax);
      directionSearchMin[type] = settings.scanMin;
      directionSearchMax[type] = settings.scanMax;
      std::cout << "[DeconvDelayCalibration] " << (type == 0 ? "X" : "Y")
                << " onset-poly23 fit (N=" << directionOnsetMean[type].count
                << "): t0_exp=" << t0Exp << " ns, t0_sim=" << t0Sim
                << " ns -> delay=" << result.directionDelay[type] << " ns\n";
    } else {
      result.directionDelay[type] = FitDelay(
          directionMean[type].Mean(), response[type], fitPoints,
          settings.sampleInterval, directionSearchMin[type],
          directionSearchMax[type], settings.scanStep);
      if (!std::isfinite(result.directionDelay[type]))
        result.directionDelay[type] = coarseDelay;
    }

    for (int strip = 0; strip < kStrips; ++strip) {
      result.delayMap[type][strip] = result.directionDelay[type];
      if (!settings.usePerStripDelay) continue;
      if (stripMean[type][strip].count < settings.minimumHits) continue;
      if (settings.useRelativeChannelDelay) {
        result.delayMap[type][strip] += FitRelativeChannelDelay(
            stripMean[type][strip].Mean(), directionMean[type].Mean(),
            settings.sampleInterval, std::max(fitPoints, 22));
        continue;
      }
      const double stripSearchMin = std::max(
          directionSearchMin[type],
          result.directionDelay[type] - searchHalfWidth);
      const double stripSearchMax = std::min(
          directionSearchMax[type],
          result.directionDelay[type] + searchHalfWidth);
      const double fitted = FitDelay(
          stripMean[type][strip].Mean(), response[type], fitPoints,
          settings.sampleInterval, stripSearchMin, stripSearchMax,
          settings.scanStep);
      if (std::isfinite(fitted)) result.delayMap[type][strip] = fitted;
    }
  }

  TFile output(settings.outputFile.c_str(), "RECREATE");
  if (output.IsZombie()) return false;
  TNamed timingMethod("timingMethod",
      !settings.usePerStripDelay
          ? "direction-only onset/template delay (no per-strip offset)"
          : (settings.useRelativeChannelDelay
                 ? "per-channel normalized mean-waveform shift"
                 : "template-fit direction and per-channel delay"));
  timingMethod.Write();
  TParameter<Long64_t>("inputTrackEntries", settings.entries).Write();
  const size_t nSamples = std::max(directionMean[0].sum.size(),
                                   directionMean[1].sum.size());
  if (nSamples == 0) return false;

  int direction = 0;
  double delay = 0.;
  double searchMinimum = 0., searchMaximum = 0.;
  int waveformCount = 0;
  TTree directionDelay("directionDelay", "Direction mean-waveform delay");
  directionDelay.Branch("type", &direction);
  directionDelay.Branch("delay", &delay);
  directionDelay.Branch("searchMin", &searchMinimum);
  directionDelay.Branch("searchMax", &searchMaximum);
  directionDelay.Branch("waveformCount", &waveformCount);

  for (int type = 0; type < kDirections; ++type) {
    const char name = type == 0 ? 'X' : 'Y';
    const auto mean = directionMean[type].Mean();
    TGraph meanGraph(static_cast<int>(mean.size()));
    meanGraph.SetName(Form("meanWaveform%c", name));
    meanGraph.SetTitle(
        Form("%c direction mean waveform;time [ns];mean ADC", name));
    WriteMeanWaveform(meanGraph, mean, settings.sampleInterval);

    TH2D stripHistogram(
        Form("meanWaveformStrip%c", name),
        Form("%c strip mean waveforms;strip ID;time [ns];mean ADC", name),
        kStrips, 0.5, kStrips + 0.5, static_cast<int>(nSamples),
        -0.5 * settings.sampleInterval,
        (static_cast<double>(nSamples) - 0.5) * settings.sampleInterval);
    TH1D delayDistribution(
        Form("delayDistribution%c", name),
        Form("%c strip delay;delay [ns];strips", name),
        std::max(1, static_cast<int>(std::ceil(
            (settings.scanMax - settings.scanMin) / settings.scanStep))),
        settings.scanMin, settings.scanMax);
    TH1D delayMap(Form("delayMap%c", name),
                  Form("%c delay map;strip ID;delay [ns]", name),
                  kStrips, 0.5, kStrips + 0.5);
    TH1D countMap(Form("waveformCount%c", name),
                  Form("%c delay calibration count;strip ID;waveforms", name),
                  kStrips, 0.5, kStrips + 0.5);
    for (int strip = 0; strip < kStrips; ++strip) {
      const auto stripWaveform = stripMean[type][strip].Mean();
      for (size_t sample = 0; sample < stripWaveform.size(); ++sample)
        stripHistogram.SetBinContent(strip + 1,
                                     static_cast<int>(sample) + 1,
                                     stripWaveform[sample]);
      delayDistribution.Fill(result.delayMap[type][strip]);
      delayMap.SetBinContent(strip + 1, result.delayMap[type][strip]);
      countMap.SetBinContent(strip + 1, stripMean[type][strip].count);
    }
    meanGraph.Write();
    stripHistogram.Write();
    delayDistribution.Write();
    delayMap.Write();
    countMap.Write();

    direction = type;
    delay = result.directionDelay[type];
    searchMinimum = directionSearchMin[type];
    searchMaximum = directionSearchMax[type];
    waveformCount = directionMean[type].count;
    directionDelay.Fill();
    std::cout << name << " direction delay=" << delay
              << " ns, search=[" << searchMinimum << ", "
              << searchMaximum << "] ns, accepted waveforms="
              << waveformCount << '\n';
    if (std::abs(delay - searchMinimum) < 0.5 * settings.scanStep ||
        std::abs(delay - searchMaximum) < 0.5 * settings.scanStep) {
      std::cerr << "[DeconvDelayCalibration] WARNING: " << name
                << " direction delay (" << delay
                << " ns) hit search boundary [" << searchMinimum << ", "
                << searchMaximum << "] ns; check delayindex2d initial value.\n";
    }
  }
  directionDelay.Write();
  TNamed timeUnit("timeUnit", "ns");
  TNamed waveformUnit("waveformUnit", "ADC");
  timeUnit.Write();
  waveformUnit.Write();
  output.Close();
  std::cout << "Deconvolution delay output: " << settings.outputFile << '\n';
  return true;
}

}  // namespace DeconvDelayCalibration
