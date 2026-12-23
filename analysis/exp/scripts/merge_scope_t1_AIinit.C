// 合并示波器 T0（C1 塑闪前沿时间 t1 与 C4 16-bit 事例号）到 APV 原始 ROOT 文件，
// 并在准备阶段完成 t1 连续零点平台阶梯修正（0.5*(p01+p99)，剔除 |shift| > 13.5 ns 异常点）。
// 输出文件的 raw 树直接提供居中后的 t1（[-13.5, +13.5] ns），同时保留 t1_raw、
// t1_plateau_mid 分支和 t1PlateauSummary 树备查。
//
// 用法（纯 Cling 直接执行）：
//   root -l -b -q 'analysis/exp/scripts/merge_scope_t1_AIinit.C("/mnt/f/202607TestBeam/20/338/run338.root","/mnt/f/202607TestBeam/20/338/338","data/exp_raw/t1_plateau/run338_t.root")'

#include <TFile.h>
#include <TNamed.h>
#include <TObject.h>
#include <TSystem.h>
#include <TString.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using Wave = std::vector<std::pair<double, double>>;  // time [s], voltage [V]

std::vector<Wave> read_waves(const char* csv_file) {
  std::ifstream in_file(csv_file);
  if (!in_file) throw std::runtime_error(std::string("Cannot open ") + csv_file);
  std::vector<Wave> vec_waves(1);
  vec_waves.reserve(50);
  std::string line;
  while (std::getline(in_file, line)) {
    const size_t comma = line.find(',');
    if (comma == std::string::npos) continue;
    try {
      const double time = std::stod(line.substr(0, comma));
      const double voltage = std::stod(line.substr(comma + 1));
      if (!vec_waves.back().empty() && time < vec_waves.back().back().first) {
        vec_waves.push_back(Wave());
      }
      vec_waves.back().push_back(std::make_pair(time, voltage));
    } catch (...) {
      // 跳过 LeCroy CSV 文件头行
    }
  }
  if (!vec_waves.empty() && vec_waves.back().empty()) vec_waves.pop_back();
  return vec_waves;
}

// 取 20% 幅度处的前沿过阈时间（ns）。
double time_20_percent(const Wave& wave,
                       double target = std::numeric_limits<double>::quiet_NaN()) {
  std::vector<double> vec_baseline;
  vec_baseline.reserve(wave.size());
  for (size_t i_sample = 0; i_sample < wave.size(); ++i_sample) {
    const double voltage = wave[i_sample].second;
    if (voltage > -0.1) vec_baseline.push_back(voltage);
  }
  if (vec_baseline.empty()) return std::numeric_limits<double>::quiet_NaN();
  const size_t mid = vec_baseline.size() / 2;
  // 取中位数作为基线零点（排序后取中间元素，与选择算法的第 mid 位元素一致）。
  std::sort(vec_baseline.begin(), vec_baseline.end());
  const double zero = vec_baseline[mid];

  double peak = zero;
  for (size_t i_sample = 0; i_sample < wave.size(); ++i_sample) {
    const double time = wave[i_sample].first;
    const double voltage = wave[i_sample].second;
    if (time >= -320e-9 && time <= 0.) peak = std::min(peak, voltage);
  }
  const double level = zero + 0.2 * (peak - zero);

  double chosen = std::numeric_limits<double>::quiet_NaN();
  for (size_t i_sample = 1; i_sample < wave.size(); ++i_sample) {
    const double time_0 = wave[i_sample - 1].first;
    const double voltage_0 = wave[i_sample - 1].second;
    const double time_1 = wave[i_sample].first;
    const double voltage_1 = wave[i_sample].second;
    if (time_0 >= -320e-9 && time_1 <= 0. && voltage_0 > level && voltage_1 <= level) {
      const double crossing_time = 1e9 * (time_0 + (level - voltage_0) / (voltage_1 - voltage_0) * (time_1 - time_0));
      if (!std::isfinite(target)) return crossing_time;
      if (!std::isfinite(chosen) ||
          std::abs(crossing_time - target) < std::abs(chosen - target)) {
        chosen = crossing_time;
      }
    }
  }
  return std::isfinite(chosen) && std::abs(chosen - target) <= 25.
             ? chosen
             : std::numeric_limits<double>::quiet_NaN();
}

double median_time(const std::vector<Wave>& vec_waves) {
  std::vector<double> vec_times;
  vec_times.reserve(vec_waves.size());
  for (size_t i_wave = 0; i_wave < vec_waves.size(); ++i_wave) {
    const double time = time_20_percent(vec_waves[i_wave]);
    if (std::isfinite(time)) vec_times.push_back(time);
  }
  if (vec_times.empty()) return std::numeric_limits<double>::quiet_NaN();
  const size_t mid = vec_times.size() / 2;
  std::sort(vec_times.begin(), vec_times.end());
  return vec_times[mid];
}

int read_c4_word(const Wave& wave) {
  // 首个稳定低电平为起始位，其后 16 个 cell（每 cell 约 25 采样点）按 MSB 优先读出。
  if (wave.size() < 900) return -1;
  int start = -1;
  for (int i_sample = 200; i_sample < 450 && i_sample + 12 < static_cast<int>(wave.size()); ++i_sample) {
    bool is_low = true;
    for (int i_point = 0; i_point < 12; ++i_point) is_low &= wave[i_sample + i_point].second < -0.35;
    if (is_low) {
      start = i_sample;
      break;
    }
  }
  if (start < 0 || start + 37 + 25 * 15 >= static_cast<int>(wave.size())) {
    return -1;
  }
  int word = 0;
  for (int i_bit = 0; i_bit < 16; ++i_bit) {
    word = (word << 1) | (wave[start + 37 + 25 * i_bit].second > -0.35);
  }
  return word;
}

std::vector<int> find_scope_file_indices(const std::string& scope_dir) {
  std::vector<int> vec_indices;
  void* dir_handle = gSystem->OpenDirectory(scope_dir.c_str());
  if (!dir_handle) return vec_indices;
  const char* name_entry = 0;
  while ((name_entry = gSystem->GetDirEntry(dir_handle)) != 0) {
    TString full_path = TString::Format("%s/%s", scope_dir.c_str(), name_entry);
    FileStat_t file_info;
    if (gSystem->GetPathInfo(full_path.Data(), file_info) != 0 || !R_ISREG(file_info.fMode)) {
      continue;
    }
    int file_index = -1;
    char tail_char = 0;
    if (std::sscanf(name_entry, "C1--test--%d.csv%c", &file_index, &tail_char) == 1 && file_index >= 0) {
      TString c4_name = TString::Format("C4--test--%05d.csv", file_index);
      TString c4_path = TString::Format("%s/%s", scope_dir.c_str(), c4_name.Data());
      if (!gSystem->AccessPathName(c4_path)) {
        vec_indices.push_back(file_index);
      }
    }
  }
  gSystem->FreeDirectory(dir_handle);
  std::sort(vec_indices.begin(), vec_indices.end());
  return vec_indices;
}

struct ScopeEntry {
  double t1_raw_ = std::numeric_limits<double>::quiet_NaN();
  int file_index_ = -1;
  int segment_ = -1;
  int c4_word_ = -1;
};

struct PlateauSegment {
  std::vector<int> vec_file_indices_;
  std::vector<double> vec_values_;
  double anchor_median_ = 0.;
  double plateau_mid_ = 0.;
};

}  // namespace

void merge_scope_t1_AIinit(const char* apv_path,
                           const char* scope_dir,
                           const char* output_path) {
  const std::vector<int> vec_file_indices = find_scope_file_indices(scope_dir);
  if (vec_file_indices.empty()) {
    throw std::runtime_error(
        std::string("No matching C1/C4 CSV pairs found in ") + scope_dir);
  }
  std::cout << "[merge_scope_t1] Found " << vec_file_indices.size()
            << " C1/C4 CSV pairs in " << scope_dir << std::endl;

  // ===== 1. 读取 C1/C4 波形，匹配事例号并提取 t1 =====
  std::map<int, ScopeEntry> map_by_id;
  std::map<int, std::vector<double>> map_file_t1;
  long long n_bad_c4 = 0;
  long long n_duplicate_id = 0;
  long long n_nonconsecutive_files = 0;

  for (size_t i_file = 0; i_file < vec_file_indices.size(); ++i_file) {
    const int file_index = vec_file_indices[i_file];
    char c1_name[64], c4_name[64];
    std::snprintf(c1_name, sizeof(c1_name), "C1--test--%05d.csv", file_index);
    std::snprintf(c4_name, sizeof(c4_name), "C4--test--%05d.csv", file_index);
    TString c1_path = TString::Format("%s/%s", scope_dir, c1_name);
    TString c4_path = TString::Format("%s/%s", scope_dir, c4_name);

    const std::vector<Wave> vec_ch1 = read_waves(c1_path.Data());
    const std::vector<Wave> vec_ch4 = read_waves(c4_path.Data());
    if (vec_ch1.size() != vec_ch4.size() || vec_ch1.empty()) {
      std::cerr << "[merge_scope_t1] Warning: skipping file " << file_index
                << " (C1=" << vec_ch1.size() << ", C4=" << vec_ch4.size() << ")\n";
      continue;
    }

    const double center = median_time(vec_ch1);
    int previous_event = -1;
    bool is_file_consecutive_ok = true;
    for (size_t i_wave = 0; i_wave < vec_ch1.size(); ++i_wave) {
      const int c4_word = read_c4_word(vec_ch4[i_wave]);
      if (c4_word < 0) {
        ++n_bad_c4;
        continue;
      }
      const int event_number = 0xffff - c4_word;
      if (previous_event >= 0 && event_number != previous_event + 1) {
        is_file_consecutive_ok = false;
      }
      previous_event = event_number;
      const double t1_raw_val = time_20_percent(vec_ch1[i_wave], center);
      ScopeEntry entry;
      entry.t1_raw_ = t1_raw_val;
      entry.file_index_ = file_index;
      entry.segment_ = static_cast<int>(i_wave + 1);
      entry.c4_word_ = c4_word;
      if (!map_by_id.insert(std::make_pair(event_number, entry)).second) {
        ++n_duplicate_id;
      }
      if (std::isfinite(t1_raw_val)) {
        map_file_t1[file_index].push_back(t1_raw_val);
      }
    }
    if (!is_file_consecutive_ok) ++n_nonconsecutive_files;
  }

  // ===== 2. 连续平台阶梯修正（跳变 > 12 ns 切段，每段取 0.5*(p01+p99)）=====
  constexpr double kJumpThreshold = 12.0;
  constexpr double kMaxValidShift = 13.5;

  std::vector<PlateauSegment> vec_segments;
  for (std::map<int, std::vector<double>>::const_iterator it_file = map_file_t1.begin();
       it_file != map_file_t1.end(); ++it_file) {
    const int file_index = it_file->first;
    const std::vector<double>& vec_times = it_file->second;
    if (vec_times.size() < 10) continue;
    std::vector<double> vec_sorted = vec_times;
    const size_t mid = vec_sorted.size() / 2;
    std::sort(vec_sorted.begin(), vec_sorted.end());
    const double file_median = vec_sorted[mid];
    if (vec_segments.empty() ||
        std::abs(file_median - vec_segments.back().anchor_median_) >
            kJumpThreshold) {
      PlateauSegment seg;
      seg.anchor_median_ = file_median;
      vec_segments.push_back(seg);
    }
    vec_segments.back().vec_file_indices_.push_back(file_index);
    vec_segments.back().vec_values_.insert(vec_segments.back().vec_values_.end(), vec_times.begin(),
                                           vec_times.end());
  }

  std::map<int, double> map_file_plateau_mid;
  for (size_t i_seg = 0; i_seg < vec_segments.size(); ++i_seg) {
    PlateauSegment& seg = vec_segments[i_seg];
    std::sort(seg.vec_values_.begin(), seg.vec_values_.end());
    const size_t n = seg.vec_values_.size();
    const size_t idx_01 = std::min(n - 1, static_cast<size_t>(0.01 * n));
    const size_t idx_99 = std::min(n - 1, static_cast<size_t>(0.99 * n));
    seg.plateau_mid_ = 0.5 * (seg.vec_values_[idx_01] + seg.vec_values_[idx_99]);
    for (size_t i_file = 0; i_file < seg.vec_file_indices_.size(); ++i_file) {
      map_file_plateau_mid[seg.vec_file_indices_[i_file]] = seg.plateau_mid_;
    }
    std::cout << "[merge_scope_t1] Plateau " << i_seg << ": files ["
              << seg.vec_file_indices_.front() << ".." << seg.vec_file_indices_.back()
              << "] (N=" << n << "), mid=" << seg.plateau_mid_ << " ns\n";
  }

  // ===== 3. 匹配并写入 APV ROOT =====
  TFile file_apv(apv_path, "READ");
  if (file_apv.IsZombie()) {
    throw std::runtime_error(std::string("Cannot open APV file ") + apv_path);
  }
  TTree* t_raw = file_apv.Get<TTree>("raw");
  TTree* t_data = file_apv.Get<TTree>("data");
  if (!t_raw || !t_data || t_raw->GetEntries() != t_data->GetEntries()) {
    throw std::runtime_error("APV raw and data trees are missing or misaligned");
  }
  UInt_t apv_evt = 0;
  t_raw->SetBranchAddress("apv_evt", &apv_evt);

  TString out_dir = gSystem->DirName(output_path);
  if (out_dir.Length() > 0 && out_dir != ".") {
    gSystem->mkdir(out_dir.Data(), true);
  }
  TFile file_out(output_path, "RECREATE");
  if (file_out.IsZombie()) {
    throw std::runtime_error(std::string("Cannot create output ") +
                             output_path);
  }
  file_out.cd();
  TTree* t_raw_out = t_raw->CloneTree(0);
  TTree* t_data_out = t_data->CloneTree(0);
  t_raw_out->SetAutoSave(0);
  t_data_out->SetAutoSave(0);

  // 分支名沿用既有输出协议：raw 树 t1（已居中）、t1_raw、t1_plateau_mid 等。
  double t1 = std::numeric_limits<double>::quiet_NaN();
  double t1_raw = std::numeric_limits<double>::quiet_NaN();
  double t1_plateau_mid = std::numeric_limits<double>::quiet_NaN();
  int scope_file_index = -1, scope_segment = -1, scope_c4_word = -1;
  t_raw_out->Branch("t1", &t1);
  t_raw_out->Branch("t1_raw", &t1_raw);
  t_raw_out->Branch("t1_plateau_mid", &t1_plateau_mid);
  t_raw_out->Branch("scope_file_index", &scope_file_index);
  t_raw_out->Branch("scope_segment", &scope_segment);
  t_raw_out->Branch("scope_c4_word", &scope_c4_word);

  long long n_invalid_t1 = 0;
  long long n_outlier_t1 = 0;
  for (Long64_t i_evt = 0; i_evt < t_raw->GetEntries(); ++i_evt) {
    t_raw->GetEntry(i_evt);
    std::map<int, ScopeEntry>::const_iterator it_found =
        map_by_id.find(static_cast<int>(apv_evt));
    if (it_found == map_by_id.end()) continue;
    t_data->GetEntry(i_evt);

    t1_raw = it_found->second.t1_raw_;
    scope_file_index = it_found->second.file_index_;
    scope_segment = it_found->second.segment_;
    scope_c4_word = it_found->second.c4_word_;
    std::map<int, double>::const_iterator it_mid =
        map_file_plateau_mid.find(scope_file_index);
    t1_plateau_mid = it_mid != map_file_plateau_mid.end()
                         ? it_mid->second
                         : std::numeric_limits<double>::quiet_NaN();
    if (std::isfinite(t1_raw) && std::isfinite(t1_plateau_mid)) {
      const double shift = t1_raw - t1_plateau_mid;
      if (std::abs(shift) <= kMaxValidShift) {
        t1 = shift;
      } else {
        t1 = std::numeric_limits<double>::quiet_NaN();
        ++n_outlier_t1;
      }
    } else {
      t1 = std::numeric_limits<double>::quiet_NaN();
      ++n_invalid_t1;
    }
    t_raw_out->Fill();
    t_data_out->Fill();
  }

  t_raw_out->Write();
  t_data_out->Write();
  const char* extra_tree_names[] = {"pedestals", "run_info"};
  for (int i_tree = 0; i_tree < 2; ++i_tree) {
    TTree* t_extra = file_apv.Get<TTree>(extra_tree_names[i_tree]);
    if (t_extra) {
      t_extra->CloneTree(-1, "fast")->Write();
    }
  }
  TObject* env_obj = file_apv.Get("config/TEnv");
  if (env_obj) {
    file_out.mkdir("config")->cd();
    env_obj->Write("TEnv");
  }

  // ===== 4. 输出连续平台摘要 =====
  file_out.cd();
  int segment_index = 0, first_file_index = 0, last_file_index = 0, n_events = 0;
  double plateau_mid = 0.;
  TTree t_plateau_summary("t1PlateauSummary",
                          "t1 plateau zero-point centers [ns] used for centering t1");
  t_plateau_summary.Branch("segmentIndex", &segment_index);
  t_plateau_summary.Branch("firstFileIndex", &first_file_index);
  t_plateau_summary.Branch("lastFileIndex", &last_file_index);
  t_plateau_summary.Branch("nEvents", &n_events);
  t_plateau_summary.Branch("plateauMidNs", &plateau_mid);
  for (size_t i_seg = 0; i_seg < vec_segments.size(); ++i_seg) {
    segment_index = static_cast<int>(i_seg);
    first_file_index = vec_segments[i_seg].vec_file_indices_.front();
    last_file_index = vec_segments[i_seg].vec_file_indices_.back();
    n_events = static_cast<int>(vec_segments[i_seg].vec_values_.size());
    plateau_mid = vec_segments[i_seg].plateau_mid_;
    t_plateau_summary.Fill();
  }
  t_plateau_summary.Write();
  TNamed("t1Corrected", "plateau_mid_01_99_cut_13p5ns").Write();

  const Long64_t n_matched = t_raw_out->GetEntries();
  file_out.Close();
  std::cout << "[merge_scope_t1] Wrote " << output_path << ": " << n_matched
            << " matched events (invalid t1=" << n_invalid_t1
            << ", outliers >13.5ns=" << n_outlier_t1 << ", badC4=" << n_bad_c4
            << ", dupID=" << n_duplicate_id
            << ", nonConsecFiles=" << n_nonconsecutive_files << ")" << std::endl;
}
