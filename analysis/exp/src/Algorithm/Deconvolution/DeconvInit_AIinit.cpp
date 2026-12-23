#include "Algorithm/Deconvolution/DeconvInit_AIinit.h"

#include <TFile.h>
#include <TH1D.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>

#include "Algorithm/AnalysisUtils.h"
#include "Detector/Detector.h"
#include "Script/Base/RawDataParser.h"

namespace DeconvInit {

nlohmann::json MergeDeconvConfig(const nlohmann::json& rootConfig, const nlohmann::json& scriptConfig) {
  nlohmann::json merged = nlohmann::json::object();
  if (rootConfig.is_object() && rootConfig.contains("deconvCommon") && rootConfig["deconvCommon"].is_object()) {
    merged = rootConfig["deconvCommon"];
  }
  if (!scriptConfig.is_object()) return merged;

  for (auto it = scriptConfig.begin(); it != scriptConfig.end(); ++it) {
    if (it.key() == "cuts" && it.value().is_object() && merged.contains("cuts") && merged["cuts"].is_object()) {
      for (auto cutIt = it.value().begin(); cutIt != it.value().end(); ++cutIt) {
        merged["cuts"][cutIt.key()] = cutIt.value();
      }
    } else {
      merged[it.key()] = it.value();
    }
  }
  return merged;
}

CommonConfig LoadCommonConfig(const nlohmann::json& rootConfig, const nlohmann::json& scriptConfig) {
  CommonConfig cfg;
  cfg.merged = MergeDeconvConfig(rootConfig, scriptConfig);
  cfg.trackFile = cfg.merged.value("trackFile", cfg.trackFile);
  cfg.matrixFile = cfg.merged.value("matrixFile", cfg.matrixFile);
  cfg.delayMapFile = cfg.merged.value("delayMapFile", cfg.delayMapFile);
  cfg.deconvFile = cfg.merged.value("deconvFile", cfg.deconvFile);
  cfg.alignedFile = cfg.merged.value("alignedFile", cfg.alignedFile);
  cfg.analysisFile = cfg.merged.value("analysisFile", cfg.analysisFile);
  cfg.plotFile = cfg.merged.value("plotFile", cfg.plotFile);
  cfg.useScintillatorT1 = cfg.merged.value("useScintillatorT1", cfg.useScintillatorT1);
  cfg.waveformScale = cfg.merged.value("waveformScale", cfg.waveformScale);
  cfg.electronicsSampleInterval = cfg.merged.value("electronicsSampleInterval", cfg.electronicsSampleInterval);
  cfg.maxEvents = cfg.merged.value("maxEvents", cfg.maxEvents);
  cfg.cuts.LoadFromJson(cfg.merged);
  return cfg;
}

std::string ResolveOutputPath(const std::string& outputDir, const std::string& filename) {
  return (std::filesystem::path(outputDir) / filename).string();
}

std::string ResolveTrackPath(const std::string& outputDir, const std::string& trackFile) {
  return trackFile.empty() ? (std::filesystem::path(outputDir) / "TrackInfo.root").string() : trackFile;
}

bool LoadResponseMatrices(const std::string& matrixFilePath, double sampleInterval, double waveformScale,
                          DeconvCuts& cuts, Eigen::MatrixXd (&response)[kDirections]) {
  TFile matrixFile(matrixFilePath.c_str(), "READ");
  auto* matrixTree = matrixFile.Get<TTree>("matrix_tree");
  if (!matrixTree || matrixTree->GetEntries() < 2 || !matrixTree->GetBranch("t") ||
      !matrixTree->GetBranch("sigx_conv") || !matrixTree->GetBranch("sigy_conv") ||
      !matrixTree->GetBranch("templateZ")) {
    std::cerr << "DeconvInit: invalid matrix " << matrixFilePath << '\n';
    return false;
  }

  cuts.n_tier = static_cast<int>(matrixTree->GetEntries());
  const int maxFitPoints = std::max(cuts.fit_point[0], cuts.fit_point[1]);
  std::vector<double>* time = nullptr;
  std::vector<double>* signal[kDirections]{nullptr, nullptr};
  double templateZ = 0.;
  matrixTree->SetBranchAddress("t", &time);
  matrixTree->SetBranchAddress("sigx_conv", &signal[0]);
  matrixTree->SetBranchAddress("sigy_conv", &signal[1]);
  matrixTree->SetBranchAddress("templateZ", &templateZ);

  std::vector<std::vector<double>> templates[kDirections];
  cuts.z_vec.clear();
  for (int tier = 0; tier < cuts.n_tier; ++tier) {
    matrixTree->GetEntry(tier);
    if (!time || !signal[0] || !signal[1] || time->size() != signal[0]->size() || time->size() != signal[1]->size() ||
        time->empty() || time->back() < (maxFitPoints - 1) * sampleInterval) {
      std::cerr << "DeconvInit: invalid matrix tier " << tier << '\n';
      return false;
    }
    cuts.z_vec.push_back(templateZ);
    for (int type = 0; type < kDirections; ++type) {
      std::vector<double> tierResponse(cuts.fit_point[type]);
      for (int sample = 0; sample < cuts.fit_point[type]; ++sample) {
        tierResponse[sample] =
            AnalysisUtils::InterpolateSignal(*time, *signal[type], sample * sampleInterval) * waveformScale;
        if (type == 1) tierResponse[sample] = -tierResponse[sample];
      }
      templates[type].push_back(std::move(tierResponse));
    }
  }

  std::cout << "DeconvInit: loaded " << cuts.n_tier << " response tiers; z [mm]:";
  for (double z : cuts.z_vec) std::cout << ' ' << z;
  std::cout << std::endl;

  for (int type = 0; type < kDirections; ++type) {
    response[type] = AnalysisUtils::DeconvBaseMatrix(templates[type], cuts.fit_point[type]);
  }
  return true;
}

bool LoadDeconvPedestals(RawDataParser& parser, const std::vector<std::shared_ptr<Detector>>& detectors,
                         std::map<int, std::map<int, std::vector<float>>>& pedestal) {
  if (detectors.empty()) return false;
  pedestal.clear();
  for (const auto& detector : detectors) {
    for (int type : detector->getConfig().readoutPlaneType) {
      pedestal[detector->GetID()][type] = parser.GetPedstd(detector->GetID(), type);
    }
  }
  return true;
}

bool LoadEventTimeShifts(RawDataParser& parser, std::vector<double>& eventTimeShift) {
  const auto scintillatorTimings = parser.LoadScintillatorTimings();
  if (scintillatorTimings.size() != static_cast<size_t>(parser.GetTotalEvents())) {
    std::cerr << "DeconvInit: t1 branch missing or misaligned.\n";
    return false;
  }

  eventTimeShift.assign(scintillatorTimings.size(), std::numeric_limits<double>::quiet_NaN());
  long long usable = 0;
  for (size_t event = 0; event < scintillatorTimings.size(); ++event) {
    const double t1 = scintillatorTimings[event].t1;
    if (!std::isfinite(t1)) continue;
    eventTimeShift[event] = t1;
    ++usable;
  }
  std::cout << "[DeconvInit] Scintillator t1: " << usable << "/" << eventTimeShift.size() << " usable events [ns].\n";
  return true;
}

bool LoadDelayMap(const std::string& delayFile, std::array<std::array<double, kStrips>, kDirections>& delayMap) {
  TFile file(delayFile.c_str(), "READ");
  if (file.IsZombie()) {
    std::cerr << "DeconvInit: cannot open delay map file " << delayFile << '\n';
    return false;
  }
  for (int type = 0; type < kDirections; ++type) {
    const char direction = type == 0 ? 'X' : 'Y';
    auto* hist = file.Get<TH1D>(Form("delayMap%c", direction));
    if (!hist || hist->GetNbinsX() != kStrips) {
      std::cerr << "DeconvInit: missing or invalid delayMap" << direction << " in " << delayFile << '\n';
      return false;
    }
    for (int strip = 0; strip < kStrips; ++strip) {
      delayMap[type][strip] = hist->GetBinContent(strip + 1);
    }
  }
  return true;
}

}  // namespace DeconvInit
