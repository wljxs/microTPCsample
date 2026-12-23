#include "Script/DeconvNNLSScript_AIinit.h"

#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <vector>

#include "Algorithm/AnalysisUtils.h"
#include "Algorithm/Deconvolution/DeconvInit_AIinit.h"
#include "Algorithm/WaveformAnalysis.h"
#include "Detector/Detector.h"
#include "Detector/DetectorFactory.h"
#include "Event/DataModel.h"
#include "Script/Base/RawDataParser.h"
#include "Script/Base/ScriptFactory.h"

namespace {

bool LoadCsvSquareSubmatrix(const std::string& path, int dim, Eigen::MatrixXd& out) {
  std::ifstream input(path);
  if (!input) {
    std::cerr << "DeconvNNLSScript_AIinit: cannot open covariance CSV " << path << '\n';
    return false;
  }
  out.resize(dim, dim);
  std::string line;
  int row = 0;
  while (row < dim && std::getline(input, line)) {
    if (line.empty()) continue;
    std::stringstream ss(line);
    std::string token;
    int col = 0;
    while (col < dim && std::getline(ss, token, ',')) {
      out(row, col) = std::stod(token);
      ++col;
    }
    if (col < dim) {
      std::cerr << "DeconvNNLSScript_AIinit: covariance CSV " << path << " row " << row << " has only " << col
                << " columns (need " << dim << ")\n";
      return false;
    }
    ++row;
  }
  if (row < dim) {
    std::cerr << "DeconvNNLSScript_AIinit: covariance CSV " << path << " has only " << row << " rows (need " << dim
              << ")\n";
    return false;
  }
  out = 0.5 * (out + out.transpose());
  return out.allFinite();
}

std::array<int, DeconvInit::kDirections> LoadOptionalFitPointPair(const json& merged, const char* key) {
  std::array<int, DeconvInit::kDirections> out{0, 0};
  if (!merged.contains(key)) return out;
  const auto& v = merged.at(key);
  if (v.is_number_integer()) {
    const int n = v.get<int>();
    out = {n, n};
  } else if (v.is_array() && v.size() == 2) {
    out = {v[0].get<int>(), v[1].get<int>()};
  }
  return out;
}

}  // namespace

bool DeconvNNLSScript_AIinit::Validate() const {
  const auto cfg = DeconvInit::LoadCommonConfig(GetConfig(), m_scriptConfig);
  const int clusterMaxSize = cfg.merged.value("clusterMaxSize", 10);
  const double saturatedAmpThreshold = cfg.merged.value("saturatedAmpThreshold", 0.0);
  const auto saturatedFitPoint = LoadOptionalFitPointPair(cfg.merged, "saturatedFitPoint");
  if (!(cfg.waveformScale > 0.) || !(cfg.electronicsSampleInterval > 0.) || clusterMaxSize < 0 ||
      cfg.cuts.fit_point[0] <= 0 || cfg.cuts.fit_point[1] <= 0 || saturatedAmpThreshold < 0. ||
      saturatedFitPoint[0] < 0 || saturatedFitPoint[1] < 0) {
    std::cerr << "DeconvNNLSScript_AIinit: invalid configuration.\n";
    return false;
  }
  return true;
}

void DeconvNNLSScript_AIinit::Print() const {
  const auto cfg = DeconvInit::LoadCommonConfig(GetConfig(), m_scriptConfig);
  const std::string covX = cfg.merged.value("waveformCovFileX", std::string());
  const std::string covY = cfg.merged.value("waveformCovFileY", std::string());
  const bool covAddPed = cfg.merged.value("covAddPedestal", true);
  const double saturatedAmpThreshold = cfg.merged.value("saturatedAmpThreshold", 0.0);
  const auto saturatedFitPoint = LoadOptionalFitPointPair(cfg.merged, "saturatedFitPoint");
  std::cout << "  DeconvNNLSScript_AIinit Configuration:\n"
            << "  Track file: " << DeconvInit::ResolveTrackPath(GetOutputDir(), cfg.trackFile) << '\n'
            << "  Matrix: " << cfg.matrixFile << '\n'
            << "  Delay map input: " << DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.delayMapFile) << '\n'
            << "  Deconv output: " << DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.deconvFile) << '\n'
            << "  Scintillator t1: " << (cfg.useScintillatorT1 ? "yes" : "no") << '\n'
            << "  Waveform scale: " << cfg.waveformScale << '\n'
            << "  Electronics sample interval: " << cfg.electronicsSampleInterval << " ns\n"
            << "  Maximum cluster size: " << cfg.merged.value("clusterMaxSize", 10) << '\n'
            << "  Max events: " << cfg.maxEvents << '\n';
  if (saturatedAmpThreshold > 0.) {
    std::cout << "  Saturated strip window: amp >= " << saturatedAmpThreshold << " ADC -> fit_point ["
              << saturatedFitPoint[0] << ", " << saturatedFitPoint[1] << "]\n";
  }
  std::cout << "  Deconv solver: "
            << ((!covX.empty() || !covY.empty())
                    ? (covAddPed ? "GLS-NNLS (external covariance + pedestal)"
                                 : "Whitened-NNLS (external covariance, no extra pedestal)")
                    : "NNLS")
            << '\n';
  if (!covX.empty()) std::cout << "  Waveform cov X: " << covX << '\n';
  if (!covY.empty()) std::cout << "  Waveform cov Y: " << covY << '\n';
  cfg.cuts.Print();
}

bool DeconvNNLSScript_AIinit::Execute() {
  if (!Validate()) return false;
  auto parser = GetParser();
  if (!parser) return false;

  auto cfg = DeconvInit::LoadCommonConfig(GetConfig(), m_scriptConfig);
  const std::string waveformCovFile[2] = {cfg.merged.value("waveformCovFileX", std::string()),
                                          cfg.merged.value("waveformCovFileY", std::string())};
  const bool covAddPedestal = cfg.merged.value("covAddPedestal", true);
  const int clusterMaxSize = cfg.merged.value("clusterMaxSize", 10);
  const int progressInterval = cfg.merged.value("progressInterval", 1000);
  const double saturatedAmpThreshold = cfg.merged.value("saturatedAmpThreshold", 0.0);
  const auto saturatedFitPoint = LoadOptionalFitPointPair(cfg.merged, "saturatedFitPoint");

  const std::string trackPath = DeconvInit::ResolveTrackPath(GetOutputDir(), cfg.trackFile);
  TFile trackFile(trackPath.c_str(), "READ");
  auto* trackTree = trackFile.Get<TTree>("Tracks");
  if (!trackTree) {
    std::cerr << "DeconvNNLSScript_AIinit: run Track Analysis first.\n";
    return false;
  }

  Eigen::MatrixXd response[DeconvInit::kDirections];
  if (!DeconvInit::LoadResponseMatrices(cfg.matrixFile, cfg.electronicsSampleInterval, cfg.waveformScale, cfg.cuts,
                                        response)) {
    return false;
  }
  Eigen::MatrixXd responseSat[DeconvInit::kDirections];
  int satPointsEffective[DeconvInit::kDirections]{0, 0};
  for (int type = 0; type < DeconvInit::kDirections; ++type) {
    if (saturatedAmpThreshold > 0. && saturatedFitPoint[type] > 0 && saturatedFitPoint[type] < cfg.cuts.fit_point[type]) {
      satPointsEffective[type] = saturatedFitPoint[type];
      responseSat[type] = response[type].topRows(satPointsEffective[type]);
    }
  }

  bool useCovWhiten[DeconvInit::kDirections]{false, false};
  Eigen::VectorXd covEigenvals[DeconvInit::kDirections];
  Eigen::MatrixXd covQt[DeconvInit::kDirections];
  Eigen::MatrixXd covQtResponse[DeconvInit::kDirections];
  for (int type = 0; type < DeconvInit::kDirections; ++type) {
    if (waveformCovFile[type].empty()) continue;
    Eigen::MatrixXd covMat;
    if (!LoadCsvSquareSubmatrix(waveformCovFile[type], cfg.cuts.fit_point[type], covMat)) {
      return false;
    }
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(covMat);
    if (es.info() != Eigen::Success) {
      std::cerr << "DeconvNNLSScript_AIinit: eigendecomposition failed for " << waveformCovFile[type] << '\n';
      return false;
    }
    covEigenvals[type] = es.eigenvalues().cwiseMax(0.);
    covQt[type] = es.eigenvectors().transpose();
    covQtResponse[type] = covQt[type] * response[type];
    useCovWhiten[type] = true;
    std::cout << "[DeconvNNLS] Loaded waveform covariance type=" << type << " (" << cfg.cuts.fit_point[type] << "x"
              << cfg.cuts.fit_point[type] << ", minEig=" << es.eigenvalues().minCoeff()
              << ", maxEig=" << es.eigenvalues().maxCoeff() << ")\n";
  }

  const auto& deconvs = DetectorFactory::GetInstance().GetDetectorsByRole(Detector::Role::DeConv);
  std::map<int, std::map<int, std::vector<float>>> pedestal;
  if (!DeconvInit::LoadDeconvPedestals(*parser, deconvs, pedestal)) {
    return false;
  }

  const std::string delayPath = DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.delayMapFile);
  std::array<std::array<double, DeconvInit::kStrips>, DeconvInit::kDirections> delayMap{};
  if (!DeconvInit::LoadDelayMap(delayPath, delayMap)) return false;

  std::vector<double> eventTimeShift;
  if (cfg.useScintillatorT1 && !DeconvInit::LoadEventTimeShifts(*parser, eventTimeShift)) {
    return false;
  }

  int eventID = 0;
  Track* inputTrack = nullptr;
  trackTree->SetBranchAddress("eventID", &eventID);
  trackTree->SetBranchAddress("track", &inputTrack);
  const Long64_t entries =
      cfg.maxEvents > 0 ? std::min<Long64_t>(cfg.maxEvents, trackTree->GetEntries()) : trackTree->GetEntries();

  const std::string deconvFile = DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.deconvFile);
  TFile fDeconv(deconvFile.c_str(), "RECREATE");
  if (fDeconv.IsZombie()) return false;

  int dutID = 0;
  int clusternum[2]{};
  Track track{};
  std::vector<StripHitDeconv> stripHitDeconvs;
  std::vector<ClusterDeconv> clusterDeconvs;
  TTree deconvTree("DeconvTree_Normal", "全部逐条电荷与 cluster 候选");
  deconvTree.Branch("eventID", &eventID);
  deconvTree.Branch("dutID", &dutID);
  deconvTree.Branch("StripHitDeconvs", &stripHitDeconvs);
  deconvTree.Branch("ClusterDeconvs", &clusterDeconvs);
  deconvTree.Branch("track", &track);
  deconvTree.Branch("clusternum_X", &clusternum[0]);
  deconvTree.Branch("clusternum_Y", &clusternum[1]);

  long long waveformAccepted[2]{}, waveformRejected[2]{};
  long long saturatedTotal[2]{}, saturatedAccepted[2]{};
  std::vector<double> waveformSum[2] = {std::vector<double>(cfg.cuts.fit_point[0], 0.),
                                        std::vector<double>(cfg.cuts.fit_point[1], 0.)};
  long long clusterValid[2]{}, clusterAll[2]{};

  for (Long64_t entry = 0; entry < entries; ++entry) {
    if (progressInterval > 0 && entry % progressInterval == 0) {
      std::cout << "\r[DeconvNNLS] " << entry << "/" << entries << std::flush;
    }
    trackTree->GetEntry(entry);
    if (!inputTrack) continue;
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
      const auto rawIt = rawMap.find(detector->GetID());
      if (rawIt == rawMap.end()) continue;
      dutID = detector->GetID();
      track = *inputTrack;
      stripHitDeconvs.clear();
      clusterDeconvs.clear();
      clusternum[0] = 0;
      clusternum[1] = 0;

      std::vector<StripHitDeconv> strips[2];
      for (const auto& raw : rawIt->second) {
        if (raw.type < 0 || raw.type > 1 || raw.stripID < 1 || raw.stripID > DeconvInit::kStrips) {
          continue;
        }
        const int fitPoints = cfg.cuts.fit_point[raw.type];
        if (raw.adc.size() < static_cast<size_t>(fitPoints)) continue;
        const auto& ped = pedestal[dutID][raw.type];
        const double noise = raw.stripID <= static_cast<int>(ped.size()) ? 5. * ped[raw.stripID - 1] : 0.;
        StripHitDeconv strip{};
        strip.ID = raw.stripID;
        strip.type = raw.type;
        strip.isBad = detector->GetBadStripMask() && detector->GetBadStripMask()->IsBad(raw.type, raw.stripID);
        const double delay = delayMap[raw.type][raw.stripID - 1] + eventShift;
        const double delaySamples = delay / cfg.electronicsSampleInterval;
        if (!AnalyzeWaveformFeatures(raw.adc, noise, delay, &strip, cfg.electronicsSampleInterval, nullptr,
                                     cfg.cuts.maxFwhmSamples, cfg.cuts.maxRiseSamples) ||
            delaySamples < 0. || delaySamples + fitPoints > raw.adc.size()) {
          ++waveformRejected[raw.type];
          continue;
        }
        const auto delayed = AnalysisUtils::DelaySignal(raw.adc, delaySamples);
        const bool isSaturated = (saturatedAmpThreshold > 0. && strip.amp >= saturatedAmpThreshold);
        if (isSaturated) ++saturatedTotal[raw.type];
        const int effectiveFitPoints =
            (isSaturated && satPointsEffective[raw.type] > 0) ? satPointsEffective[raw.type] : fitPoints;
        std::vector<double> waveform(delayed.begin(), delayed.begin() + effectiveFitPoints);
        std::vector<double> charge;
        double residual = std::numeric_limits<double>::quiet_NaN();
        if (useCovWhiten[raw.type] && effectiveFitPoints == fitPoints) {
          Eigen::VectorXd invSqrt(fitPoints);
          if (covAddPedestal) {
            const double pedSigma = (raw.stripID <= static_cast<int>(ped.size()) && ped[raw.stripID - 1] > 0.)
                                        ? static_cast<double>(ped[raw.stripID - 1])
                                        : 1.0;
            const double pedVar = pedSigma * pedSigma;
            invSqrt = (covEigenvals[raw.type].array() + pedVar).rsqrt().matrix();
          } else {
            const double floorEig = 1e-6 * std::max(covEigenvals[raw.type].maxCoeff(), 1e-12);
            invSqrt = covEigenvals[raw.type].cwiseMax(floorEig).array().rsqrt().matrix();
          }
          const Eigen::Map<const Eigen::VectorXd> yEig(waveform.data(), fitPoints);
          const Eigen::VectorXd yWhite = invSqrt.asDiagonal() * (covQt[raw.type] * yEig);
          const Eigen::MatrixXd aWhite = invSqrt.asDiagonal() * covQtResponse[raw.type];
          std::vector<double> yWhiteVec(yWhite.data(), yWhite.data() + yWhite.size());
          auto [qW, resW] = AnalysisUtils::SolveNNLSLawHanson(yWhiteVec, aWhite);
          charge = std::move(qW);
          if (charge.size() == static_cast<size_t>(cfg.cuts.n_tier) && std::isfinite(resW)) {
            const Eigen::Map<const Eigen::VectorXd> qEig(charge.data(), charge.size());
            residual = (yEig - response[raw.type] * qEig).norm();
          }
        } else {
          const Eigen::MatrixXd& activeResponse =
              (effectiveFitPoints < fitPoints) ? responseSat[raw.type] : response[raw.type];
          auto [qN, resN] = AnalysisUtils::SolveNNLSLawHanson(waveform, activeResponse);
          charge = std::move(qN);
          residual = resN;
        }
        const double waveformNorm =
            std::sqrt(std::inner_product(waveform.begin(), waveform.end(), waveform.begin(), 0.));
        if (charge.size() != static_cast<size_t>(cfg.cuts.n_tier) || !(waveformNorm > 0.) || !std::isfinite(residual)) {
          ++waveformRejected[raw.type];
          continue;
        }
        strip.chargetier = std::move(charge);
        strip.rnorm_no = residual;
        strip.rnorm = residual / waveformNorm;
        strip.rawIndices = &raw - rawIt->second.data();
        if (strip.rnorm > cfg.cuts.rnormlim[raw.type]) {
          ++waveformRejected[raw.type];
          continue;
        }
        strips[raw.type].push_back(strip);
        if (isSaturated) ++saturatedAccepted[raw.type];
        for (int sample = 0; sample < fitPoints; ++sample) {
          waveformSum[raw.type][sample] += delayed[sample];
        }
        ++waveformAccepted[raw.type];
      }

      for (int type = 0; type < 2; ++type) {
        std::sort(strips[type].begin(), strips[type].end(), [](const auto& a, const auto& b) { return a.ID < b.ID; });
        int validClusterCount = 0;
        std::vector<ClusterDeconv> clusters;
        ClusterStripHits(strips[type], detector->GetBadStripMask(), cfg.cuts, eventID, type, validClusterCount,
                         clusters);
        if (clusterMaxSize > 0) {
          for (auto& cluster : clusters) {
            if (cluster.size > clusterMaxSize && cluster.isValid) {
              cluster.isValid = false;
            }
          }
        }
        for (const auto& cluster : clusters) {
          ++clusterAll[type];
          clusterDeconvs.push_back(cluster);
          ++clusternum[type];
          for (const int stripIndex : cluster.stripHitIndices) {
            if (stripIndex >= 0 && stripIndex < static_cast<int>(strips[type].size())) {
              stripHitDeconvs.push_back(strips[type][stripIndex]);
            }
          }
          if (cluster.isValid) ++clusterValid[type];
        }
      }
      deconvTree.Fill();
    }
  }
  std::cout << "\r[DeconvNNLS] " << entries << "/" << entries << '\n';
  deconvTree.Write();
  deconvTree.SetDirectory(nullptr);

  for (int type = 0; type < 2; ++type) {
    TH1D hPedestal(type ? "h_pedestal_type1" : "h_pedestal_type0", "Pedestal RMS;strip ID;ADC", DeconvInit::kStrips, .5,
                   DeconvInit::kStrips + 0.5);
    const auto pedestalIt = pedestal.find(dutID);
    if (pedestalIt != pedestal.end()) {
      for (int strip = 0; strip < DeconvInit::kStrips && strip < static_cast<int>(pedestalIt->second[type].size());
           ++strip) {
        hPedestal.SetBinContent(strip + 1, pedestalIt->second[type][strip]);
      }
    }
    hPedestal.Write();

    const char direction = type == 0 ? 'X' : 'Y';
    TGraph meanWaveform(cfg.cuts.fit_point[type]);
    meanWaveform.SetName(Form("meanWaveform%c", direction));
    meanWaveform.SetTitle(Form("%c accepted delay-corrected mean waveform;time [ns];mean ADC", direction));
    for (int sample = 0; sample < cfg.cuts.fit_point[type]; ++sample) {
      meanWaveform.SetPoint(sample, sample * cfg.electronicsSampleInterval,
                            waveformAccepted[type] > 0 ? waveformSum[type][sample] / waveformAccepted[type] : 0.);
    }
    meanWaveform.Write();
    TParameter<Long64_t>(Form("meanWaveformCount%c", direction), waveformAccepted[type]).Write();
    TParameter<Long64_t>(Form("saturatedTotal%c", direction), saturatedTotal[type]).Write();
    TParameter<Long64_t>(Form("saturatedAccepted%c", direction), saturatedAccepted[type]).Write();
    TParameter<int>(Form("saturatedFitPoint%c", direction),
                    satPointsEffective[type] > 0 ? satPointsEffective[type] : cfg.cuts.fit_point[type])
        .Write();
  }
  TParameter<double>("saturatedAmpThreshold", saturatedAmpThreshold).Write();
  TNamed("rnormDefinition", "||Aq-b||_2/||b||_2").Write();
  TNamed("timeUnit", "ns").Write();
  TNamed("waveformUnit", "ADC").Write();
  fDeconv.Close();

  std::cout << "DeconvNNLSScript_AIinit candidates: " << deconvFile << '\n';
  for (int type = 0; type < 2; ++type) {
    std::cout << (type ? "Y" : "X") << ": waveform accepted/rejected=" << waveformAccepted[type] << "/"
              << waveformRejected[type] << ", valid/all clusters=" << clusterValid[type] << "/" << clusterAll[type];
    if (saturatedAmpThreshold > 0.) {
      std::cout << ", saturated accepted/total=" << saturatedAccepted[type] << "/" << saturatedTotal[type]
                << " (fit_point=" << (satPointsEffective[type] > 0 ? satPointsEffective[type] : cfg.cuts.fit_point[type])
                << ")";
    }
    std::cout << '\n';
  }
  return true;
}

REGISTER_SCRIPT("DeconvNNLSScript_AIinit", DeconvNNLSScript_AIinit);
