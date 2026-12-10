#include "Algorithm/Deconvolution/DeconvInit_AIinit.h"

#include "Algorithm/AnalysisUtils.h"
#include "Detector/Detector.h"
#include "Script/Base/RawDataParser.h"

#include <TFile.h>
#include <TH1D.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>

namespace DeconvInit {

nlohmann::json MergeDeconvConfig(const nlohmann::json& rootConfig,
                                 const nlohmann::json& scriptConfig) {
  nlohmann::json merged = nlohmann::json::object();
  if (rootConfig.is_object() && rootConfig.contains("deconvCommon") &&
      rootConfig["deconvCommon"].is_object()) {
    merged = rootConfig["deconvCommon"];
  }
  if (!scriptConfig.is_object()) return merged;

  for (auto it = scriptConfig.begin(); it != scriptConfig.end(); ++it) {
    if (it.key() == "cuts" && it.value().is_object() &&
        merged.contains("cuts") && merged["cuts"].is_object()) {
      for (auto cutIt = it.value().begin(); cutIt != it.value().end(); ++cutIt) {
        merged["cuts"][cutIt.key()] = cutIt.value();
      }
    } else {
      merged[it.key()] = it.value();
    }
  }
  return merged;
}

std::string ResolveOutputPath(const std::string& outputDir,
                              const std::string& filename) {
  return (std::filesystem::path(outputDir) / filename).string();
}

std::string ResolveTrackPath(const std::string& outputDir,
                             const std::string& trackFile) {
  return trackFile.empty()
             ? (std::filesystem::path(outputDir) / "TrackInfo.root").string()
             : trackFile;
}

bool LoadResponseMatrices(const std::string& matrixFilePath,
                          double sampleInterval,
                          double waveformScale,
                          DeconvCuts& cuts,
                          Eigen::MatrixXd (&response)[kDirections]) {
  TFile matrixFile(matrixFilePath.c_str(), "READ");
  auto* matrixTree = matrixFile.Get<TTree>("matrix_tree");
  if (!matrixTree || matrixTree->GetEntries() < 2 ||
      !matrixTree->GetBranch("t") ||
      !matrixTree->GetBranch("sigx_conv") ||
      !matrixTree->GetBranch("sigy_conv") ||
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
    if (!time || !signal[0] || !signal[1] ||
        time->size() != signal[0]->size() ||
        time->size() != signal[1]->size() || time->empty() ||
        time->back() < (maxFitPoints - 1) * sampleInterval) {
      std::cerr << "DeconvInit: invalid matrix tier " << tier << '\n';
      return false;
    }
    cuts.z_vec.push_back(templateZ);
    for (int type = 0; type < kDirections; ++type) {
      std::vector<double> tierResponse(cuts.fit_point[type]);
      for (int sample = 0; sample < cuts.fit_point[type]; ++sample) {
        tierResponse[sample] =
            AnalysisUtils::InterpolateSignal(*time, *signal[type],
                                             sample * sampleInterval) *
            waveformScale;
        if (type == 1) tierResponse[sample] = -tierResponse[sample];
      }
      templates[type].push_back(std::move(tierResponse));
    }
  }

  std::cout << "DeconvInit: loaded " << cuts.n_tier
            << " response tiers; z [mm]:";
  for (double z : cuts.z_vec) std::cout << ' ' << z;
  std::cout << std::endl;

  for (int type = 0; type < kDirections; ++type) {
    response[type] =
        AnalysisUtils::DeconvBaseMatrix(templates[type], cuts.fit_point[type]);
  }
  return true;
}

bool LoadDeconvPedestals(
    RawDataParser& parser,
    const std::vector<std::shared_ptr<Detector>>& detectors,
    std::map<int, std::map<int, std::vector<float>>>& pedestal) {
  if (detectors.empty()) return false;
  pedestal.clear();
  for (const auto& detector : detectors) {
    for (int type : detector->getConfig().readoutPlaneType) {
      pedestal[detector->GetID()][type] =
          parser.GetPedstd(detector->GetID(), type);
    }
  }
  return true;
}

bool ComputeScintillatorTimeShifts(RawDataParser& parser,
                                   ScintillatorShiftData& output) {
  output = ScintillatorShiftData{};
  const auto scintillatorTimings = parser.LoadScintillatorTimings();
  if (scintillatorTimings.size() !=
      static_cast<size_t>(parser.GetTotalEvents())) {
    std::cerr << "DeconvInit: t1 or scope_file_index missing.\n";
    return false;
  }

  constexpr double kSegmentJumpThresholdNs = 12.0;
  constexpr double kMaxValidShiftNs = 13.5;

  std::map<int, std::vector<double>> scopeTimes;
  for (const auto& timing : scintillatorTimings) {
    if (std::isfinite(timing.t1)) {
      ++output.scopeFileCounts[timing.scopeFileIndex];
      if (timing.scopeFileIndex >= 0) {
        scopeTimes[timing.scopeFileIndex].push_back(timing.t1);
      }
    }
  }

  // 按 scopeFileIndex 顺序合并连续零点平台，消除单文件（N=50）中位数的统计涨落。
  struct PlateauSegment {
    std::vector<int> fileIndices;
    std::vector<double> values;
    double anchorMedian = 0.;
  };
  std::vector<PlateauSegment> segments;
  for (auto& [fileIndex, times] : scopeTimes) {
    if (times.size() < 10) continue;
    std::vector<double> sorted = times;
    const size_t middle = sorted.size() / 2;
    std::nth_element(sorted.begin(), sorted.begin() + middle, sorted.end());
    const double fileMedian = sorted[middle];
    if (segments.empty() ||
        std::abs(fileMedian - segments.back().anchorMedian) >
            kSegmentJumpThresholdNs) {
      PlateauSegment seg;
      seg.anchorMedian = fileMedian;
      segments.push_back(std::move(seg));
    }
    segments.back().fileIndices.push_back(fileIndex);
    segments.back().values.insert(segments.back().values.end(),
                                  times.begin(), times.end());
  }

  for (size_t segIdx = 0; segIdx < segments.size(); ++segIdx) {
    auto& seg = segments[segIdx];
    std::sort(seg.values.begin(), seg.values.end());
    const size_t n = seg.values.size();
    const size_t idx01 = std::min(n - 1, static_cast<size_t>(0.01 * n));
    const size_t idx99 = std::min(n - 1, static_cast<size_t>(0.99 * n));
    const double plateauMid = 0.5 * (seg.values[idx01] + seg.values[idx99]);
    for (int fileIndex : seg.fileIndices) {
      output.scopeFileMedian[fileIndex] = plateauMid;
    }
    std::cout << "[DeconvInit] t1 plateau " << segIdx << ": files ["
              << seg.fileIndices.front() << ".." << seg.fileIndices.back()
              << "] (N=" << n << "), mid=" << plateauMid << " ns\n";
  }

  output.eventTimeShift.assign(scintillatorTimings.size(),
                               std::numeric_limits<double>::quiet_NaN());
  long long rejectedOutliers = 0;
  for (size_t event = 0; event < scintillatorTimings.size(); ++event) {
    const auto& timing = scintillatorTimings[event];
    const auto file = output.scopeFileMedian.find(timing.scopeFileIndex);
    if (!std::isfinite(timing.t1) || file == output.scopeFileMedian.end()) {
      continue;
    }
    const double shift = timing.t1 - file->second;
    if (std::abs(shift) > kMaxValidShiftNs) {
      ++rejectedOutliers;
      continue;
    }
    output.eventTimeShift[event] = shift;
    ++output.usableEvents;
  }
  std::cout << "[DeconvInit] Scintillator t1: " << output.usableEvents << "/"
            << output.eventTimeShift.size() << " usable events in "
            << segments.size() << " plateaus (" << output.scopeFileMedian.size()
            << " scope files, rejected " << rejectedOutliers
            << " outliers >" << kMaxValidShiftNs
            << " ns); shift=t1-plateau mid [ns].\n";
  return true;
}

bool WriteScopeFileTimingTree(TFile& file, const ScintillatorShiftData& data) {
  file.cd();
  int scopeFile = 0;
  int fileCount = 0;
  double fileMedian = 0.;
  TTree fileTiming("scopeFileTiming", "Scope file t1 zero [ns]");
  fileTiming.Branch("scopeFileIndex", &scopeFile);
  fileTiming.Branch("usableEvents", &fileCount);
  fileTiming.Branch("t1MedianNs", &fileMedian);
  for (const auto& [index, median] : data.scopeFileMedian) {
    scopeFile = index;
    const auto countIt = data.scopeFileCounts.find(index);
    fileCount = countIt != data.scopeFileCounts.end() ? countIt->second : 0;
    fileMedian = median;
    fileTiming.Fill();
  }
  fileTiming.Write("", TObject::kOverwrite);
  return true;
}

bool LoadScintillatorTimeShifts(RawDataParser& parser,
                                TFile& timingFile,
                                ScintillatorShiftData& output) {
  output = ScintillatorShiftData{};
  auto* fileTiming = timingFile.Get<TTree>("scopeFileTiming");
  if (!fileTiming) {
    std::cerr << "DeconvInit: missing scopeFileTiming tree in "
              << timingFile.GetName() << '\n';
    return false;
  }

  int scopeFile = 0;
  int fileCount = 0;
  double fileMedian = 0.;
  if (fileTiming->SetBranchAddress("scopeFileIndex", &scopeFile) < 0 ||
      fileTiming->SetBranchAddress("t1MedianNs", &fileMedian) < 0) {
    std::cerr << "DeconvInit: invalid scopeFileTiming branches.\n";
    return false;
  }
  const bool hasCounts = fileTiming->GetBranch("usableEvents") != nullptr;
  if (hasCounts) {
    fileTiming->SetBranchAddress("usableEvents", &fileCount);
  }
  for (Long64_t i = 0; i < fileTiming->GetEntries(); ++i) {
    if (fileTiming->GetEntry(i) <= 0 || !std::isfinite(fileMedian)) {
      return false;
    }
    output.scopeFileMedian[scopeFile] = fileMedian;
    if (hasCounts) output.scopeFileCounts[scopeFile] = fileCount;
  }
  fileTiming->ResetBranchAddresses();

  const auto scintillatorTimings = parser.LoadScintillatorTimings();
  if (scintillatorTimings.size() !=
      static_cast<size_t>(parser.GetTotalEvents())) {
    std::cerr << "DeconvInit: t1 or scope_file_index missing.\n";
    return false;
  }

  constexpr double kMaxValidShiftNs = 13.5;
  output.eventTimeShift.assign(scintillatorTimings.size(),
                               std::numeric_limits<double>::quiet_NaN());
  for (size_t event = 0; event < scintillatorTimings.size(); ++event) {
    const auto& timing = scintillatorTimings[event];
    const auto file = output.scopeFileMedian.find(timing.scopeFileIndex);
    if (!std::isfinite(timing.t1) || file == output.scopeFileMedian.end()) {
      continue;
    }
    const double shift = timing.t1 - file->second;
    if (std::abs(shift) > kMaxValidShiftNs) continue;
    output.eventTimeShift[event] = shift;
    ++output.usableEvents;
  }
  return true;
}

bool LoadDelayMap(const std::string& delayFile,
                  std::array<std::array<double, kStrips>, kDirections>& delayMap) {
  TFile file(delayFile.c_str(), "READ");
  if (file.IsZombie()) {
    std::cerr << "DeconvInit: cannot open delay map file " << delayFile << '\n';
    return false;
  }
  for (int type = 0; type < kDirections; ++type) {
    const char direction = type == 0 ? 'X' : 'Y';
    auto* hist = file.Get<TH1D>(Form("delayMap%c", direction));
    if (!hist || hist->GetNbinsX() != kStrips) {
      std::cerr << "DeconvInit: missing or invalid delayMap" << direction
                << " in " << delayFile << '\n';
      return false;
    }
    for (int strip = 0; strip < kStrips; ++strip) {
      delayMap[type][strip] = hist->GetBinContent(strip + 1);
    }
  }
  return true;
}

}  // namespace DeconvInit
