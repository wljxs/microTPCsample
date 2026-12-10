#include "Script/DeconvDelayScript_AIinit.h"

#include "Algorithm/Deconvolution/DeconvDelayCalibration.h"
#include "Algorithm/Deconvolution/DeconvInit_AIinit.h"
#include "Detector/Detector.h"
#include "Detector/DetectorFactory.h"
#include "Script/Base/RawDataParser.h"
#include "Script/Base/ScriptFactory.h"

#include <TFile.h>
#include <TTree.h>

#include <algorithm>
#include <iostream>
#include <map>
#include <vector>

void DeconvDelayScript_AIinit::LoadConfig(const json& config) {
  m_scriptConfig = config;
  m_configResolved = false;
}

void DeconvDelayScript_AIinit::ApplyMergedConfig() const {
  if (m_configResolved) return;
  const json merged = DeconvInit::MergeDeconvConfig(GetConfig(), m_scriptConfig);
  m_trackFile = merged.value("trackFile", m_trackFile);
  m_matrixFile = merged.value("matrixFile", m_matrixFile);
  m_delayMapFile = merged.value("delayMapFile", m_delayMapFile);
  m_useScintillatorT1 = merged.value("useScintillatorT1", m_useScintillatorT1);
  m_usePerStripDelay = merged.value("usePerStripDelay", m_usePerStripDelay);
  m_useRelativeChannelDelay =
      merged.value("useRelativeChannelDelay", m_useRelativeChannelDelay);
  m_waveformScale = merged.value("waveformScale", m_waveformScale);
  m_electronicsSampleInterval =
      merged.value("electronicsSampleInterval", m_electronicsSampleInterval);
  m_delayScanMin = merged.value("delayScanMin", m_delayScanMin);
  m_delayScanMax = merged.value("delayScanMax", m_delayScanMax);
  m_delayScanStep = merged.value("delayScanStep", m_delayScanStep);
  m_delayCalibrationMinHits =
      merged.value("delayCalibrationMinHits", m_delayCalibrationMinHits);
  m_maxEvents = merged.value("maxEvents", m_maxEvents);
  m_cuts.LoadFromJson(merged);
  m_configResolved = true;
}

bool DeconvDelayScript_AIinit::Validate() const {
  ApplyMergedConfig();
  if (!(m_waveformScale > 0.) || !(m_electronicsSampleInterval > 0.) ||
      !(m_delayScanStep > 0.) || m_delayScanMax < m_delayScanMin ||
      m_delayCalibrationMinHits < 1 || m_cuts.fit_point[0] <= 0 ||
      m_cuts.fit_point[1] <= 0) {
    std::cerr << "DeconvDelayScript_AIinit: invalid configuration.\n";
    return false;
  }
  return true;
}

void DeconvDelayScript_AIinit::Print() const {
  ApplyMergedConfig();
  std::cout << "  DeconvDelayScript_AIinit Configuration:\n"
            << "  Track file: "
            << DeconvInit::ResolveTrackPath(GetOutputDir(), m_trackFile) << '\n'
            << "  Matrix: " << m_matrixFile << '\n'
            << "  Delay map output: "
            << DeconvInit::ResolveOutputPath(GetOutputDir(), m_delayMapFile)
            << '\n'
            << "  Scintillator t1: " << (m_useScintillatorT1 ? "yes" : "no")
            << '\n'
            << "  Per-strip delay: " << (m_usePerStripDelay ? "yes" : "no")
            << '\n'
            << "  Relative channel delay: "
            << (m_useRelativeChannelDelay ? "yes" : "no") << '\n'
            << "  Waveform scale: " << m_waveformScale << '\n'
            << "  Electronics sample interval: " << m_electronicsSampleInterval
            << " ns\n"
            << "  Delay scan: [" << m_delayScanMin << ", " << m_delayScanMax
            << "] ns, step " << m_delayScanStep << " ns\n"
            << "  Delay calibration minimum hits: " << m_delayCalibrationMinHits
            << '\n'
            << "  Max events: " << m_maxEvents << '\n';
  m_cuts.Print();
}

bool DeconvDelayScript_AIinit::Execute() {
  if (!Validate()) return false;
  auto parser = GetParser();
  if (!parser) return false;

  const std::string trackPath =
      DeconvInit::ResolveTrackPath(GetOutputDir(), m_trackFile);
  TFile trackFile(trackPath.c_str(), "READ");
  auto* trackTree = trackFile.Get<TTree>("Tracks");
  if (!trackTree) {
    std::cerr << "DeconvDelayScript_AIinit: run Track Analysis first.\n";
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

  const Long64_t entries = m_maxEvents > 0
                               ? std::min<Long64_t>(m_maxEvents,
                                                    trackTree->GetEntries())
                               : trackTree->GetEntries();

  DeconvInit::ScintillatorShiftData shiftData;
  if (m_useScintillatorT1 &&
      !DeconvInit::ComputeScintillatorTimeShifts(*parser, shiftData)) {
    return false;
  }

  const std::string delayPath =
      DeconvInit::ResolveOutputPath(GetOutputDir(), m_delayMapFile);
  DeconvDelayCalibration::Settings delaySettings;
  delaySettings.entries = entries;
  delaySettings.sampleInterval = m_electronicsSampleInterval;
  delaySettings.scanMin = m_delayScanMin;
  delaySettings.scanMax = m_delayScanMax;
  delaySettings.scanStep = m_delayScanStep;
  delaySettings.minimumHits = m_delayCalibrationMinHits;
  delaySettings.outputFile = delayPath;
  if (m_useScintillatorT1) {
    delaySettings.eventTimeShiftNs = &shiftData.eventTimeShift;
  }
  delaySettings.usePerStripDelay = m_usePerStripDelay;
  delaySettings.useRelativeChannelDelay = m_useRelativeChannelDelay;

  DeconvDelayCalibration::Result delayResult;
  if (!DeconvDelayCalibration::Calibrate(*parser, *trackTree, deconvs, pedestal,
                                         response, m_cuts, delaySettings,
                                         delayResult)) {
    return false;
  }

  // 将 scope 文件 t1 中位数统一存入 DeconvDelay_t0.root，供下游 NNLS / MAP-NNLS 共用。
  if (m_useScintillatorT1) {
    TFile delayFile(delayPath.c_str(), "UPDATE");
    if (delayFile.IsZombie()) return false;
    if (!DeconvInit::WriteScopeFileTimingTree(delayFile, shiftData)) {
      return false;
    }
    delayFile.Close();
  }
  return true;
}

REGISTER_SCRIPT("DeconvDelayScript_AIinit", DeconvDelayScript_AIinit);
