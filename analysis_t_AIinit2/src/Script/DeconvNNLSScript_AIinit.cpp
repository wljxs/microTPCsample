#include "Script/DeconvNNLSScript_AIinit.h"

#include "Algorithm/AnalysisUtils.h"
#include "Algorithm/Deconvolution/DeconvInit_AIinit.h"
#include "Algorithm/WaveformAnalysis.h"
#include "Detector/Detector.h"
#include "Detector/DetectorFactory.h"
#include "Event/DataModel.h"
#include "Script/Base/RawDataParser.h"
#include "Script/Base/ScriptFactory.h"

#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>

void DeconvNNLSScript_AIinit::LoadConfig(const json& config) {
  m_scriptConfig = config;
  m_configResolved = false;
}

void DeconvNNLSScript_AIinit::ApplyMergedConfig() const {
  if (m_configResolved) return;
  const json merged = DeconvInit::MergeDeconvConfig(GetConfig(), m_scriptConfig);
  m_trackFile = merged.value("trackFile", m_trackFile);
  m_matrixFile = merged.value("matrixFile", m_matrixFile);
  m_delayMapFile = merged.value("delayMapFile", m_delayMapFile);
  if (merged.contains("deconvFile")) {
    m_deconvFile = merged.value("deconvFile", m_deconvFile);
  } else {
    m_deconvFile = merged.value("inputFile", m_deconvFile);
  }
  m_useScintillatorT1 = merged.value("useScintillatorT1", m_useScintillatorT1);
  m_waveformScale = merged.value("waveformScale", m_waveformScale);
  m_electronicsSampleInterval =
      merged.value("electronicsSampleInterval", m_electronicsSampleInterval);
  m_clusterMaxSize = merged.value("clusterMaxSize", m_clusterMaxSize);
  m_maxEvents = merged.value("maxEvents", m_maxEvents);
  m_progressInterval = merged.value("progressInterval", m_progressInterval);
  m_cuts.LoadFromJson(merged);
  m_configResolved = true;
}

bool DeconvNNLSScript_AIinit::Validate() const {
  ApplyMergedConfig();
  if (!(m_waveformScale > 0.) || !(m_electronicsSampleInterval > 0.) ||
      m_clusterMaxSize < 1 || m_cuts.fit_point[0] <= 0 ||
      m_cuts.fit_point[1] <= 0) {
    std::cerr << "DeconvNNLSScript_AIinit: invalid configuration.\n";
    return false;
  }
  return true;
}

void DeconvNNLSScript_AIinit::Print() const {
  ApplyMergedConfig();
  std::cout << "  DeconvNNLSScript_AIinit Configuration:\n"
            << "  Track file: "
            << DeconvInit::ResolveTrackPath(GetOutputDir(), m_trackFile) << '\n'
            << "  Matrix: " << m_matrixFile << '\n'
            << "  Delay map input: "
            << DeconvInit::ResolveOutputPath(GetOutputDir(), m_delayMapFile)
            << '\n'
            << "  Deconv output: "
            << DeconvInit::ResolveOutputPath(GetOutputDir(), m_deconvFile)
            << '\n'
            << "  Scintillator t1: " << (m_useScintillatorT1 ? "yes" : "no")
            << '\n'
            << "  Waveform scale: " << m_waveformScale << '\n'
            << "  Electronics sample interval: " << m_electronicsSampleInterval
            << " ns\n"
            << "  Maximum cluster size: " << m_clusterMaxSize << '\n'
            << "  Max events: " << m_maxEvents << '\n'
            << "  Deconv solver: NNLS\n";
  m_cuts.Print();
}

bool DeconvNNLSScript_AIinit::Execute() {
  if (!Validate()) return false;
  auto parser = GetParser();
  if (!parser) return false;

  const std::string trackPath =
      DeconvInit::ResolveTrackPath(GetOutputDir(), m_trackFile);
  TFile trackFile(trackPath.c_str(), "READ");
  auto* trackTree = trackFile.Get<TTree>("Tracks");
  if (!trackTree) {
    std::cerr << "DeconvNNLSScript_AIinit: run Track Analysis first.\n";
    return false;
  }

  Eigen::MatrixXd response[DeconvInit::kDirections];
  if (!DeconvInit::LoadResponseMatrices(
          m_matrixFile, m_electronicsSampleInterval, m_waveformScale, m_cuts,
          response)) {
    return false;
  }

  const auto& deconvs =
      DetectorFactory::GetInstance().GetDetectorsByRole(Detector::Role::DeConv);
  std::map<int, std::map<int, std::vector<float>>> pedestal;
  if (!DeconvInit::LoadDeconvPedestals(*parser, deconvs, pedestal)) {
    return false;
  }

  const std::string delayPath =
      DeconvInit::ResolveOutputPath(GetOutputDir(), m_delayMapFile);
  std::array<std::array<double, DeconvInit::kStrips>, DeconvInit::kDirections>
      delayMap{};
  if (!DeconvInit::LoadDelayMap(delayPath, delayMap)) return false;

  DeconvInit::ScintillatorShiftData shiftData;
  if (m_useScintillatorT1) {
    TFile delayFile(delayPath.c_str(), "READ");
    if (delayFile.IsZombie()) return false;
    if (!DeconvInit::LoadScintillatorTimeShifts(*parser, delayFile, shiftData)) {
      return false;
    }
  }

  int eventID = 0;
  Track* inputTrack = nullptr;
  trackTree->SetBranchAddress("eventID", &eventID);
  trackTree->SetBranchAddress("track", &inputTrack);
  const Long64_t entries = m_maxEvents > 0
                               ? std::min<Long64_t>(m_maxEvents,
                                                    trackTree->GetEntries())
                               : trackTree->GetEntries();

  const std::string deconvFile =
      DeconvInit::ResolveOutputPath(GetOutputDir(), m_deconvFile);
  TFile fDeconv(deconvFile.c_str(), "RECREATE");
  if (fDeconv.IsZombie()) return false;

  // 兼容旧下游脚本：同时在 DeConvInfo.root 保留一份 scopeFileTiming。
  if (m_useScintillatorT1) {
    DeconvInit::WriteScopeFileTimingTree(fDeconv, shiftData);
  }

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
  std::vector<double> waveformSum[2] = {
      std::vector<double>(m_cuts.fit_point[0], 0.),
      std::vector<double>(m_cuts.fit_point[1], 0.)};
  long long clusterValid[2]{}, clusterAll[2]{};

  for (Long64_t entry = 0; entry < entries; ++entry) {
    if (m_progressInterval > 0 && entry % m_progressInterval == 0) {
      std::cout << "\r[DeconvNNLS] " << entry << "/" << entries << std::flush;
    }
    trackTree->GetEntry(entry);
    if (!inputTrack) continue;
    double eventShift = 0.;
    if (m_useScintillatorT1) {
      if (eventID < 0 ||
          eventID >= static_cast<int>(shiftData.eventTimeShift.size()) ||
          !std::isfinite(shiftData.eventTimeShift[eventID])) {
        continue;
      }
      eventShift = shiftData.eventTimeShift[eventID];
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
        if (raw.type < 0 || raw.type > 1 || raw.stripID < 1 ||
            raw.stripID > DeconvInit::kStrips) {
          continue;
        }
        const int fitPoints = m_cuts.fit_point[raw.type];
        if (raw.adc.size() < static_cast<size_t>(fitPoints)) continue;
        const auto& ped = pedestal[dutID][raw.type];
        const double noise = raw.stripID <= static_cast<int>(ped.size())
                                 ? 5. * ped[raw.stripID - 1]
                                 : 0.;
        StripHitDeconv strip{};
        strip.ID = raw.stripID;
        strip.type = raw.type;
        strip.isBad = detector->GetBadStripMask() &&
                      detector->GetBadStripMask()->IsBad(raw.type, raw.stripID);
        const double delay = delayMap[raw.type][raw.stripID - 1] + eventShift;
        const double delaySamples = delay / m_electronicsSampleInterval;
        if (!AnalyzeWaveformFeatures(raw.adc, noise, delay, &strip,
                                     m_electronicsSampleInterval) ||
            delaySamples < 0. ||
            delaySamples + fitPoints > raw.adc.size()) {
          ++waveformRejected[raw.type];
          continue;
        }
        const auto delayed = AnalysisUtils::DelaySignal(raw.adc, delaySamples);
        std::vector<double> waveform(delayed.begin(),
                                     delayed.begin() + fitPoints);
        auto [charge, residual] =
            AnalysisUtils::SolveNNLSLawHanson(waveform, response[raw.type]);
        const double waveformNorm = std::sqrt(std::inner_product(
            waveform.begin(), waveform.end(), waveform.begin(), 0.));
        if (charge.size() != static_cast<size_t>(m_cuts.n_tier) ||
            !(waveformNorm > 0.) || !std::isfinite(residual)) {
          ++waveformRejected[raw.type];
          continue;
        }
        strip.chargetier = std::move(charge);
        strip.rnorm_no = residual;
        strip.rnorm = residual / waveformNorm;
        strip.rawIndices = &raw - rawIt->second.data();
        if (strip.rnorm > m_cuts.rnormlim[raw.type]) {
          ++waveformRejected[raw.type];
          continue;
        }
        strips[raw.type].push_back(strip);
        for (int sample = 0; sample < fitPoints; ++sample) {
          waveformSum[raw.type][sample] += waveform[sample];
        }
        ++waveformAccepted[raw.type];
      }

      for (int type = 0; type < 2; ++type) {
        std::sort(strips[type].begin(), strips[type].end(),
                  [](const auto& a, const auto& b) { return a.ID < b.ID; });
        int validClusterCount = 0;
        std::vector<ClusterDeconv> clusters;
        ClusterStripHits(strips[type], detector->GetBadStripMask(), m_cuts,
                         eventID, type, validClusterCount, clusters);
        for (auto& cluster : clusters) {
          if (cluster.size > m_clusterMaxSize && cluster.isValid) {
            cluster.isValid = false;
          }
        }
        for (const auto& cluster : clusters) {
          ++clusterAll[type];
          clusterDeconvs.push_back(cluster);
          ++clusternum[type];
          for (const int stripIndex : cluster.stripHitIndices) {
            if (stripIndex >= 0 &&
                stripIndex < static_cast<int>(strips[type].size())) {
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
    TH1D hPedestal(type ? "h_pedestal_type1" : "h_pedestal_type0",
                   "Pedestal RMS;strip ID;ADC", DeconvInit::kStrips, .5,
                   DeconvInit::kStrips + 0.5);
    const auto pedestalIt = pedestal.find(dutID);
    if (pedestalIt != pedestal.end()) {
      for (int strip = 0;
           strip < DeconvInit::kStrips &&
           strip < static_cast<int>(pedestalIt->second[type].size());
           ++strip) {
        hPedestal.SetBinContent(strip + 1, pedestalIt->second[type][strip]);
      }
    }
    hPedestal.Write();

    const char direction = type == 0 ? 'X' : 'Y';
    TGraph meanWaveform(m_cuts.fit_point[type]);
    meanWaveform.SetName(Form("meanWaveform%c", direction));
    meanWaveform.SetTitle(
        Form("%c accepted delay-corrected mean waveform;time [ns];mean ADC",
             direction));
    for (int sample = 0; sample < m_cuts.fit_point[type]; ++sample) {
      meanWaveform.SetPoint(
          sample, sample * m_electronicsSampleInterval,
          waveformAccepted[type] > 0
              ? waveformSum[type][sample] / waveformAccepted[type]
              : 0.);
    }
    meanWaveform.Write();
    TParameter<Long64_t>(Form("meanWaveformCount%c", direction),
                         waveformAccepted[type])
        .Write();
  }
  TNamed("rnormDefinition", "||Aq-b||_2/||b||_2").Write();
  TNamed("timeUnit", "ns").Write();
  TNamed("waveformUnit", "ADC").Write();
  fDeconv.Close();

  std::cout << "DeconvNNLSScript_AIinit candidates: " << deconvFile << '\n';
  for (int type = 0; type < 2; ++type) {
    std::cout << (type ? "Y" : "X") << ": waveform accepted/rejected="
              << waveformAccepted[type] << "/" << waveformRejected[type]
              << ", valid/all clusters=" << clusterValid[type] << "/"
              << clusterAll[type] << '\n';
  }
  return true;
}

REGISTER_SCRIPT("DeconvNNLSScript_AIinit", DeconvNNLSScript_AIinit);
