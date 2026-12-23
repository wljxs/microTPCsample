#include "Script/DeconvDelayScript_AIinit.h"

#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <vector>

#include "Algorithm/AnalysisUtils.h"
#include "Algorithm/Deconvolution/DeconvInit_AIinit.h"
#include "Algorithm/WaveformAnalysis.h"
#include "Detector/Detector.h"
#include "Detector/DetectorFactory.h"
#include "Script/Base/RawDataParser.h"
#include "Script/Base/ScriptFactory.h"

namespace {

constexpr int kDirections = DeconvInit::kDirections;
constexpr int kStrips = DeconvInit::kStrips;

struct MeanWaveform {
  std::vector<double> sum;
  int count = 0;

  template <typename T>
  void Add(const std::vector<T>& waveform) {
    if (sum.empty()) sum.assign(waveform.size(), 0.);
    if (sum.size() != waveform.size()) return;
    for (size_t sample = 0; sample < waveform.size(); ++sample) sum[sample] += waveform[sample];
    ++count;
  }

  std::vector<double> Mean() const {
    std::vector<double> mean = sum;
    if (count > 0)
      for (double& value : mean) value /= count;
    return mean;
  }
};

// 用 CR-RC 连续电离积分前沿模型 y(t) = B(t-t0)^2 + A(t-t0)^3 提取波形起跳零点 t0 [ns]。
// 只拟合上升沿前段（y >= 0.01，最多 6 点），不受下降沿拖尾差异影响。
bool FitOnsetT0(const std::vector<double>& waveform, double sampleInterval, bool subtractBaseline, double& t0Out) {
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
  TF1 f("fOnsetDelay", "x > [0] ? ([1]*TMath::Power(x-[0],2) + [2]*TMath::Power(x-[0],3)) : 0.0", tx.front() - 30.,
        tx.back() + 5.);
  f.SetParameters(tx.front() - 15., 1e-4, -4e-7);
  f.SetParLimits(1, 0., 1.);
  if (g.Fit(&f, "RQ0") != 0) return false;
  const double t0 = f.GetParameter(0);
  if (!std::isfinite(t0) || t0 < tx.front() - 100. || t0 > tx.back()) return false;
  t0Out = t0;
  return true;
}

void WriteMeanWaveform(TGraph& graph, const std::vector<double>& waveform, double sampleInterval) {
  for (size_t sample = 0; sample < waveform.size(); ++sample)
    graph.SetPoint(static_cast<int>(sample), sample * sampleInterval, waveform[sample]);
}

}  // namespace

bool DeconvDelayScript_AIinit::Validate() const {
  const auto cfg = DeconvInit::LoadCommonConfig(GetConfig(), m_scriptConfig);
  const double scanMin = cfg.merged.value("delayScanMin", 0.);
  const double scanMax = cfg.merged.value("delayScanMax", 125.);
  if (!(cfg.waveformScale > 0.) || !(cfg.electronicsSampleInterval > 0.) || scanMax < scanMin ||
      cfg.cuts.fit_point[0] <= 0 || cfg.cuts.fit_point[1] <= 0) {
    std::cerr << "DeconvDelayScript_AIinit: invalid configuration.\n";
    return false;
  }
  return true;
}

void DeconvDelayScript_AIinit::Print() const {
  const auto cfg = DeconvInit::LoadCommonConfig(GetConfig(), m_scriptConfig);
  std::cout << "  DeconvDelayScript_AIinit Configuration:\n"
            << "  Track file: " << DeconvInit::ResolveTrackPath(GetOutputDir(), cfg.trackFile) << '\n'
            << "  Matrix: " << cfg.matrixFile << '\n'
            << "  Delay map output: " << DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.delayMapFile) << '\n'
            << "  Scintillator t1: " << (cfg.useScintillatorT1 ? "yes" : "no") << '\n'
            << "  Waveform scale: " << cfg.waveformScale << '\n'
            << "  Electronics sample interval: " << cfg.electronicsSampleInterval << " ns\n"
            << "  Delay range: [" << cfg.merged.value("delayScanMin", 0.) << ", "
            << cfg.merged.value("delayScanMax", 125.) << "] ns\n"
            << "  Max events: " << cfg.maxEvents << '\n';
  cfg.cuts.Print();
}

bool DeconvDelayScript_AIinit::Execute() {
  if (!Validate()) return false;
  auto parser = GetParser();
  if (!parser) return false;

  // ===== 1. 加载配置、Tracker 径迹、响应矩阵、基线与塑闪 t1 =====
  auto cfg = DeconvInit::LoadCommonConfig(GetConfig(), m_scriptConfig);
  const double scanMin = cfg.merged.value("delayScanMin", 0.);
  const double scanMax = cfg.merged.value("delayScanMax", 125.);
  const double dt = cfg.electronicsSampleInterval;

  const std::string trackPath = DeconvInit::ResolveTrackPath(GetOutputDir(), cfg.trackFile);
  TFile trackFile(trackPath.c_str(), "READ");
  auto* trackTree = trackFile.Get<TTree>("Tracks");
  if (!trackTree) {
    std::cerr << "DeconvDelayScript_AIinit: run Track Analysis first.\n";
    return false;
  }

  Eigen::MatrixXd response[kDirections];
  if (!DeconvInit::LoadResponseMatrices(cfg.matrixFile, dt, cfg.waveformScale, cfg.cuts, response)) {
    return false;
  }

  const auto& deconvs = DetectorFactory::GetInstance().GetDetectorsByRole(Detector::Role::DeConv);
  std::map<int, std::map<int, std::vector<float>>> pedestal;
  if (!DeconvInit::LoadDeconvPedestals(*parser, deconvs, pedestal)) {
    return false;
  }

  std::vector<double> eventTimeShift;
  if (cfg.useScintillatorT1 && !DeconvInit::LoadEventTimeShifts(*parser, eventTimeShift)) {
    return false;
  }

  const Long64_t entries =
      cfg.maxEvents > 0 ? std::min<Long64_t>(cfg.maxEvents, trackTree->GetEntries()) : trackTree->GetEntries();
  if (entries <= 0) return false;

  // ===== 2. 事例循环：累加 X/Y 方向平均波形与未饱和起跳平均波形 =====
  int eventID = 0;
  trackTree->SetBranchAddress("eventID", &eventID);
  MeanWaveform directionMean[kDirections];
  MeanWaveform directionOnsetMean[kDirections];
  std::array<std::array<MeanWaveform, kStrips>, kDirections> stripMean;

  const double onsetMaxAmp = cfg.cuts.clusterMaxMaxAmp > 0 ? static_cast<double>(cfg.cuts.clusterMaxMaxAmp) : 1500.;
  for (Long64_t entry = 0; entry < entries; ++entry) {
    trackTree->GetEntry(entry);
    double eventShift = 0.;
    if (cfg.useScintillatorT1) {
      if (eventID < 0 || eventID >= static_cast<int>(eventTimeShift.size()) ||
          !std::isfinite(eventTimeShift[eventID])) {
        continue;
      }
      eventShift = eventTimeShift[eventID];
    }
    const auto rawMap = parser->LoadEvent(eventID);
    for (const auto& detector : deconvs) {
      if (!detector) continue;
      const auto rawIt = rawMap.find(detector->GetID());
      if (rawIt == rawMap.end()) continue;
      const auto pedestalIt = pedestal.find(detector->GetID());
      if (pedestalIt == pedestal.end()) continue;
      for (const auto& raw : rawIt->second) {
        if (raw.type < 0 || raw.type >= kDirections || raw.stripID < 1 || raw.stripID > kStrips ||
            raw.adc.size() < static_cast<size_t>(cfg.cuts.fit_point[raw.type])) {
          continue;
        }
        if (detector->GetBadStripMask() && detector->GetBadStripMask()->IsBad(raw.type, raw.stripID)) {
          continue;
        }
        const auto pedestalType = pedestalIt->second.find(raw.type);
        if (pedestalType == pedestalIt->second.end()) continue;
        const auto& pedestalRms = pedestalType->second;
        const double noise =
            raw.stripID <= static_cast<int>(pedestalRms.size()) ? 5. * pedestalRms[raw.stripID - 1] : 0.;
        const auto waveform = eventShift == 0. ? std::vector<double>(raw.adc.begin(), raw.adc.end())
                                               : AnalysisUtils::DelaySignal(raw.adc, eventShift / dt);
        StripHitDeconv feature{};
        if (!AnalyzeWaveformFeatures(waveform, noise, 0., &feature, dt, nullptr, cfg.cuts.maxFwhmSamples,
                                     cfg.cuts.maxRiseSamples)) {
          continue;
        }
        stripMean[raw.type][raw.stripID - 1].Add(waveform);
        directionMean[raw.type].Add(waveform);
        if (feature.amp > 300. && feature.amp < onsetMaxAmp) {
          directionOnsetMean[raw.type].Add(waveform);
        }
      }
    }
  }
  trackTree->ResetBranchAddresses();

  // ===== 3. 前沿起跳拟合：标定 X/Y 方向公共延迟 =====
  std::array<double, kDirections> directionDelay{};
  for (int type = 0; type < kDirections; ++type) {
    const int fitPoints = cfg.cuts.fit_point[type];
    std::vector<double> simSum(fitPoints, 0.);
    for (int k = 0; k < fitPoints && k < response[type].rows(); ++k)
      for (int t = 0; t < response[type].cols(); ++t) simSum[k] += response[type](k, t);

    const auto& expMeanForOnset =
        (directionOnsetMean[type].count >= 50) ? directionOnsetMean[type].Mean() : directionMean[type].Mean();
    double t0Sim = 0., t0Exp = 0.;
    if (!FitOnsetT0(simSum, dt, false, t0Sim) || !FitOnsetT0(expMeanForOnset, dt, true, t0Exp)) {
      std::cerr << "[DeconvDelayScript_AIinit] " << (type == 0 ? "X" : "Y") << " onset-poly23 fit failed.\n";
      return false;
    }
    directionDelay[type] = std::clamp(t0Exp - t0Sim, scanMin, scanMax);
    std::cout << "[DeconvDelayCalibration] " << (type == 0 ? "X" : "Y")
              << " onset-poly23 fit (N=" << directionOnsetMean[type].count << "): t0_exp=" << t0Exp
              << " ns, t0_sim=" << t0Sim << " ns -> delay=" << directionDelay[type] << " ns\n";
  }

  // ===== 4. 写出 DeconvDelay_t0.root =====
  const std::string delayPath = DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.delayMapFile);
  TFile output(delayPath.c_str(), "RECREATE");
  if (output.IsZombie()) return false;
  TNamed("timingMethod", "direction-only onset-poly23 delay").Write();
  TParameter<Long64_t>("inputTrackEntries", entries).Write();
  const size_t nSamples = std::max(directionMean[0].sum.size(), directionMean[1].sum.size());
  if (nSamples == 0) return false;

  int direction = 0;
  double delay = 0.;
  double searchMinimum = scanMin, searchMaximum = scanMax;
  int waveformCount = 0;
  TTree delayTree("directionDelay", "Direction mean-waveform delay");
  delayTree.Branch("type", &direction);
  delayTree.Branch("delay", &delay);
  delayTree.Branch("searchMin", &searchMinimum);
  delayTree.Branch("searchMax", &searchMaximum);
  delayTree.Branch("waveformCount", &waveformCount);

  for (int type = 0; type < kDirections; ++type) {
    const char name = type == 0 ? 'X' : 'Y';
    const auto mean = directionMean[type].Mean();
    TGraph meanGraph(static_cast<int>(mean.size()));
    meanGraph.SetName(Form("meanWaveform%c", name));
    meanGraph.SetTitle(Form("%c direction mean waveform;time [ns];mean ADC", name));
    WriteMeanWaveform(meanGraph, mean, dt);

    TH2D stripHistogram(Form("meanWaveformStrip%c", name),
                        Form("%c strip mean waveforms;strip ID;time [ns];mean ADC", name), kStrips, 0.5, kStrips + 0.5,
                        static_cast<int>(nSamples), -0.5 * dt, (static_cast<double>(nSamples) - 0.5) * dt);
    TH1D delayDistribution(Form("delayDistribution%c", name), Form("%c strip delay;delay [ns];strips", name),
                           std::max(1, static_cast<int>(std::ceil(scanMax - scanMin))), scanMin, scanMax);
    TH1D delayMap(Form("delayMap%c", name), Form("%c delay map;strip ID;delay [ns]", name), kStrips, 0.5,
                  kStrips + 0.5);
    TH1D countMap(Form("waveformCount%c", name), Form("%c delay calibration count;strip ID;waveforms", name), kStrips,
                  0.5, kStrips + 0.5);
    for (int strip = 0; strip < kStrips; ++strip) {
      const auto stripWaveform = stripMean[type][strip].Mean();
      for (size_t sample = 0; sample < stripWaveform.size(); ++sample)
        stripHistogram.SetBinContent(strip + 1, static_cast<int>(sample) + 1, stripWaveform[sample]);
      delayDistribution.Fill(directionDelay[type]);
      delayMap.SetBinContent(strip + 1, directionDelay[type]);
      countMap.SetBinContent(strip + 1, stripMean[type][strip].count);
    }
    meanGraph.Write();
    stripHistogram.Write();
    delayDistribution.Write();
    delayMap.Write();
    countMap.Write();

    direction = type;
    delay = directionDelay[type];
    waveformCount = directionMean[type].count;
    delayTree.Fill();
    std::cout << name << " direction delay=" << delay << " ns, range=[" << scanMin << ", " << scanMax
              << "] ns, accepted waveforms=" << waveformCount << '\n';
    if (std::abs(delay - scanMin) < 0.5 || std::abs(delay - scanMax) < 0.5) {
      std::cerr << "[DeconvDelayScript_AIinit] WARNING: " << name << " direction delay (" << delay
                << " ns) hit range boundary [" << scanMin << ", " << scanMax << "] ns.\n";
    }
  }
  delayTree.Write();
  TNamed("timeUnit", "ns").Write();
  TNamed("waveformUnit", "ADC").Write();
  output.Close();
  std::cout << "Deconvolution delay output: " << delayPath << '\n';
  return true;
}

REGISTER_SCRIPT("DeconvDelayScript_AIinit", DeconvDelayScript_AIinit);
