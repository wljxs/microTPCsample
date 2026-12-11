// 合并示波器 T0（C1 塑闪前沿时间 t1 与 C4 16-bit 事例号）到 APV 原始 ROOT 文件，
// 并在准备阶段完成 t1 连续零点平台阶梯修正（0.5*(p01+p99)，剔除 |shift| > 13.5 ns 异常点）。
// 输出文件的 raw 树直接提供居中后的 t1（[-13.5, +13.5] ns），同时保留 t1_raw、
// t1_plateau_mid 分支和 t1PlateauSummary 树备查。
//
// 用法（建议加 '+' 用 ACLiC 编译执行）：
//   root -l -b -q 'analysis_t_AIinit2/scripts/merge_scope_t1_AIinit.C+("/mnt/f/202607TestBeam/20/338/run338.root","/mnt/f/202607TestBeam/20/338/338","analysis/raw/t1_plateau/run338_t.root")'

#include <TFile.h>
#include <TNamed.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

using Wave = std::vector<std::pair<double, double>>;  // time [s], voltage [V]

std::vector<Wave> ReadWaves(const std::string& file) {
  std::ifstream in(file);
  if (!in) throw std::runtime_error("Cannot open " + file);
  std::vector<Wave> waves(1);
  waves.reserve(50);
  std::string line;
  while (std::getline(in, line)) {
    const auto comma = line.find(',');
    if (comma == std::string::npos) continue;
    try {
      const double t = std::stod(line.substr(0, comma));
      const double v = std::stod(line.substr(comma + 1));
      if (!waves.back().empty() && t < waves.back().back().first) {
        waves.emplace_back();
      }
      waves.back().emplace_back(t, v);
    } catch (...) {
      // 跳过 LeCroy CSV 文件头行
    }
  }
  if (!waves.empty() && waves.back().empty()) waves.pop_back();
  return waves;
}

double Time20Ns(const Wave& wave,
                double target = std::numeric_limits<double>::quiet_NaN()) {
  std::vector<double> baseline;
  baseline.reserve(wave.size());
  for (const auto& [t, v] : wave) {
    if (v > -0.1) baseline.push_back(v);
  }
  if (baseline.empty()) return std::numeric_limits<double>::quiet_NaN();
  const size_t mid = baseline.size() / 2;
  std::nth_element(baseline.begin(), baseline.begin() + mid, baseline.end());
  const double zero = baseline[mid];

  double peak = zero;
  for (const auto& [t, v] : wave) {
    if (t >= -320e-9 && t <= 0.) peak = std::min(peak, v);
  }
  const double level = zero + 0.2 * (peak - zero);

  double chosen = std::numeric_limits<double>::quiet_NaN();
  for (size_t i = 1; i < wave.size(); ++i) {
    const auto& [t0, v0] = wave[i - 1];
    const auto& [t1, v1] = wave[i];
    if (t0 >= -320e-9 && t1 <= 0. && v0 > level && v1 <= level) {
      const double time = 1e9 * (t0 + (level - v0) / (v1 - v0) * (t1 - t0));
      if (!std::isfinite(target)) return time;
      if (!std::isfinite(chosen) ||
          std::abs(time - target) < std::abs(chosen - target)) {
        chosen = time;
      }
    }
  }
  return std::isfinite(chosen) && std::abs(chosen - target) <= 25.
             ? chosen
             : std::numeric_limits<double>::quiet_NaN();
}

double MedianTime(const std::vector<Wave>& waves) {
  std::vector<double> times;
  times.reserve(waves.size());
  for (const auto& wave : waves) {
    const double t = Time20Ns(wave);
    if (std::isfinite(t)) times.push_back(t);
  }
  if (times.empty()) return std::numeric_limits<double>::quiet_NaN();
  const size_t mid = times.size() / 2;
  std::nth_element(times.begin(), times.begin() + mid, times.end());
  return times[mid];
}

int ReadC4Word(const Wave& wave) {
  // 首个稳定低电平为起始位，其后 16 个 cell（每 cell 约 25 采样点）按 MSB 优先读出。
  if (wave.size() < 900) return -1;
  int start = -1;
  for (int i = 200; i < 450 && i + 12 < static_cast<int>(wave.size()); ++i) {
    bool low = true;
    for (int j = 0; j < 12; ++j) low &= wave[i + j].second < -0.35;
    if (low) {
      start = i;
      break;
    }
  }
  if (start < 0 || start + 37 + 25 * 15 >= static_cast<int>(wave.size())) {
    return -1;
  }
  int word = 0;
  for (int bit = 0; bit < 16; ++bit) {
    word = (word << 1) | (wave[start + 37 + 25 * bit].second > -0.35);
  }
  return word;
}

std::vector<int> FindScopeFileIndices(const std::string& scopeDir) {
  namespace fs = std::filesystem;
  std::vector<int> indices;
  for (const auto& entry : fs::directory_iterator(scopeDir)) {
    if (!entry.is_regular_file()) continue;
    const std::string fname = entry.path().filename().string();
    int idx = -1;
    char tail = 0;
    if (std::sscanf(fname.c_str(), "C1--test--%d.csv%c", &idx, &tail) == 1 &&
        idx >= 0) {
      char c4name[64];
      std::snprintf(c4name, sizeof(c4name), "C4--test--%05d.csv", idx);
      if (fs::exists(fs::path(scopeDir) / c4name)) {
        indices.push_back(idx);
      }
    }
  }
  std::sort(indices.begin(), indices.end());
  return indices;
}

struct ScopeEntry {
  double t1Raw = std::numeric_limits<double>::quiet_NaN();
  int fileIndex = -1;
  int segment = -1;
  int c4Word = -1;
};

struct PlateauSegment {
  std::vector<int> fileIndices;
  std::vector<double> values;
  double anchorMedian = 0.;
  double plateauMid = 0.;
};

}  // namespace

void merge_scope_t1_AIinit(const char* apv_path,
                           const char* scope_dir,
                           const char* output_path) {
  namespace fs = std::filesystem;
  const std::vector<int> fileIndices = FindScopeFileIndices(scope_dir);
  if (fileIndices.empty()) {
    throw std::runtime_error(
        std::string("No matching C1/C4 CSV pairs found in ") + scope_dir);
  }
  std::cout << "[merge_scope_t1] Found " << fileIndices.size()
            << " C1/C4 CSV pairs in " << scope_dir << std::endl;

  std::unordered_map<int, ScopeEntry> byId;
  byId.reserve(fileIndices.size() * 50);
  std::map<int, std::vector<double>> fileT1;
  long long badC4 = 0;
  long long duplicateId = 0;
  long long nonConsecutiveFiles = 0;

  for (size_t k = 0; k < fileIndices.size(); ++k) {
    const int fileIndex = fileIndices[k];
    char c1buf[64], c4buf[64];
    std::snprintf(c1buf, sizeof(c1buf), "C1--test--%05d.csv", fileIndex);
    std::snprintf(c4buf, sizeof(c4buf), "C4--test--%05d.csv", fileIndex);
    const std::string c1Path = (fs::path(scope_dir) / c1buf).string();
    const std::string c4Path = (fs::path(scope_dir) / c4buf).string();

    const auto ch1 = ReadWaves(c1Path);
    const auto ch4 = ReadWaves(c4Path);
    if (ch1.size() != ch4.size() || ch1.empty()) {
      std::cerr << "[merge_scope_t1] Warning: skipping file " << fileIndex
                << " (C1=" << ch1.size() << ", C4=" << ch4.size() << ")\n";
      continue;
    }

    const double center1 = MedianTime(ch1);
    int previous = -1;
    bool fileConsecutiveOk = true;
    for (size_t i = 0; i < ch1.size(); ++i) {
      const int c4Word = ReadC4Word(ch4[i]);
      if (c4Word < 0) {
        ++badC4;
        continue;
      }
      const int eventNumber = 0xffff - c4Word;
      if (previous >= 0 && eventNumber != previous + 1) {
        fileConsecutiveOk = false;
      }
      previous = eventNumber;
      const double t1Raw = Time20Ns(ch1[i], center1);
      if (!byId.emplace(eventNumber,
                        ScopeEntry{t1Raw, fileIndex, static_cast<int>(i + 1),
                                   c4Word})
               .second) {
        ++duplicateId;
      }
      if (std::isfinite(t1Raw)) {
        fileT1[fileIndex].push_back(t1Raw);
      }
    }
    if (!fileConsecutiveOk) ++nonConsecutiveFiles;
  }

  // ===== 连续平台阶梯修正（跳变 > 12 ns 切段，每段取 0.5*(p01+p99)）=====
  constexpr double kJumpThresholdNs = 12.0;
  constexpr double kMaxValidShiftNs = 13.5;

  std::vector<PlateauSegment> segments;
  for (const auto& [fileIndex, times] : fileT1) {
    if (times.size() < 10) continue;
    std::vector<double> sorted = times;
    const size_t mid = sorted.size() / 2;
    std::nth_element(sorted.begin(), sorted.begin() + mid, sorted.end());
    const double fileMedian = sorted[mid];
    if (segments.empty() ||
        std::abs(fileMedian - segments.back().anchorMedian) >
            kJumpThresholdNs) {
      PlateauSegment seg;
      seg.anchorMedian = fileMedian;
      segments.push_back(std::move(seg));
    }
    segments.back().fileIndices.push_back(fileIndex);
    segments.back().values.insert(segments.back().values.end(), times.begin(),
                                  times.end());
  }

  std::map<int, double> filePlateauMid;
  for (size_t s = 0; s < segments.size(); ++s) {
    auto& seg = segments[s];
    std::sort(seg.values.begin(), seg.values.end());
    const size_t n = seg.values.size();
    const size_t idx01 = std::min(n - 1, static_cast<size_t>(0.01 * n));
    const size_t idx99 = std::min(n - 1, static_cast<size_t>(0.99 * n));
    seg.plateauMid = 0.5 * (seg.values[idx01] + seg.values[idx99]);
    for (int fidx : seg.fileIndices) filePlateauMid[fidx] = seg.plateauMid;
    std::cout << "[merge_scope_t1] Plateau " << s << ": files ["
              << seg.fileIndices.front() << ".." << seg.fileIndices.back()
              << "] (N=" << n << "), mid=" << seg.plateauMid << " ns\n";
  }

  // ===== 匹配写入 APV ROOT =====
  TFile apvFile(apv_path, "READ");
  if (apvFile.IsZombie()) {
    throw std::runtime_error(std::string("Cannot open APV file ") + apv_path);
  }
  auto* raw = apvFile.Get<TTree>("raw");
  auto* data = apvFile.Get<TTree>("data");
  if (!raw || !data || raw->GetEntries() != data->GetEntries()) {
    throw std::runtime_error("APV raw and data trees are missing or misaligned");
  }
  UInt_t apvEvt = 0;
  raw->SetBranchAddress("apv_evt", &apvEvt);

  const fs::path outPath(output_path);
  if (!outPath.parent_path().empty()) {
    fs::create_directories(outPath.parent_path());
  }
  TFile output(output_path, "RECREATE");
  if (output.IsZombie()) {
    throw std::runtime_error(std::string("Cannot create output ") +
                             output_path);
  }
  output.cd();
  auto* selectedRaw = raw->CloneTree(0);
  auto* selectedData = data->CloneTree(0);
  selectedRaw->SetAutoSave(0);
  selectedData->SetAutoSave(0);

  double matchedT1 = std::numeric_limits<double>::quiet_NaN();
  double matchedT1Raw = std::numeric_limits<double>::quiet_NaN();
  double matchedPlateauMid = std::numeric_limits<double>::quiet_NaN();
  int scopeFileIndex = -1, scopeSegment = -1, scopeC4Word = -1;
  selectedRaw->Branch("t1", &matchedT1);
  selectedRaw->Branch("t1_raw", &matchedT1Raw);
  selectedRaw->Branch("t1_plateau_mid", &matchedPlateauMid);
  selectedRaw->Branch("scope_file_index", &scopeFileIndex);
  selectedRaw->Branch("scope_segment", &scopeSegment);
  selectedRaw->Branch("scope_c4_word", &scopeC4Word);

  long long invalidT1 = 0;
  long long outlierT1 = 0;
  for (Long64_t i = 0; i < raw->GetEntries(); ++i) {
    raw->GetEntry(i);
    const auto found = byId.find(static_cast<int>(apvEvt));
    if (found == byId.end()) continue;
    data->GetEntry(i);

    matchedT1Raw = found->second.t1Raw;
    scopeFileIndex = found->second.fileIndex;
    scopeSegment = found->second.segment;
    scopeC4Word = found->second.c4Word;
    const auto midIt = filePlateauMid.find(scopeFileIndex);
    matchedPlateauMid = midIt != filePlateauMid.end()
                            ? midIt->second
                            : std::numeric_limits<double>::quiet_NaN();
    if (std::isfinite(matchedT1Raw) && std::isfinite(matchedPlateauMid)) {
      const double shift = matchedT1Raw - matchedPlateauMid;
      if (std::abs(shift) <= kMaxValidShiftNs) {
        matchedT1 = shift;
      } else {
        matchedT1 = std::numeric_limits<double>::quiet_NaN();
        ++outlierT1;
      }
    } else {
      matchedT1 = std::numeric_limits<double>::quiet_NaN();
      ++invalidT1;
    }
    selectedRaw->Fill();
    selectedData->Fill();
  }

  selectedRaw->Write();
  selectedData->Write();
  for (const char* name : {"pedestals", "run_info"}) {
    if (auto* tree = apvFile.Get<TTree>(name)) {
      tree->CloneTree(-1, "fast")->Write();
    }
  }
  if (auto* environment = apvFile.Get("config/TEnv")) {
    output.mkdir("config")->cd();
    environment->Write("TEnv");
  }

  output.cd();
  int segIdx = 0, firstFile = 0, lastFile = 0, segN = 0;
  double segMid = 0.;
  TTree plateauTree("t1PlateauSummary",
                    "t1 plateau zero-point centers [ns] used for centering t1");
  plateauTree.Branch("segmentIndex", &segIdx);
  plateauTree.Branch("firstFileIndex", &firstFile);
  plateauTree.Branch("lastFileIndex", &lastFile);
  plateauTree.Branch("nEvents", &segN);
  plateauTree.Branch("plateauMidNs", &segMid);
  for (size_t s = 0; s < segments.size(); ++s) {
    segIdx = static_cast<int>(s);
    firstFile = segments[s].fileIndices.front();
    lastFile = segments[s].fileIndices.back();
    segN = static_cast<int>(segments[s].values.size());
    segMid = segments[s].plateauMid;
    plateauTree.Fill();
  }
  plateauTree.Write();
  TNamed("t1Corrected", "plateau_mid_01_99_cut_13p5ns").Write();

  const Long64_t matched = selectedRaw->GetEntries();
  output.Close();
  std::cout << "[merge_scope_t1] Wrote " << output_path << ": " << matched
            << " matched events (invalid t1=" << invalidT1
            << ", outliers >13.5ns=" << outlierT1 << ", badC4=" << badC4
            << ", dupID=" << duplicateId
            << ", nonConsecFiles=" << nonConsecutiveFiles << ")" << std::endl;
}
