/*
 * 40deg run350 ADC<1400 实验 Y 层平均波形提取与 n=1 Garfield unipolar shaper 拟合
 *
 * 用途:
 *   1) 提取 40deg run350 实验 Y 层平均波形: 80 <= max ADC < 1400, 5 层 x 22 点;
 *   2) 在 ADC<1400 波形上做单阶 n=1 Garfield unipolar shaper 拟合。
 *
 * 输入（相对仓库根目录解析）：
 *   raw       : data/exp_raw/t1_plateau/run350_t.root (tree raw: t1, apv_id, apv_ch, apv_q)
 *   tracks    : result/exp/study/angle_scan/350t/DeconvAnalysis_t0.root
 *               (tree selectedClusters: event, cluster.type, residual.trueK/trueB)
 *   delay     : result/exp/study/angle_scan/350t/DeconvDelay_t0.root
 *               (histogram delayMapY, bins 1..256)
 *   geometry  : data/exp_raw/Geometry.json (detectorId=10, planeId=1)
 *   matrix    : data/template/matrix_drift500_uniform_total_AIinit.root
 *               (tree matrix_tree.templateZ)
 *   sim raw   : data/sim/raw_adc_full_AIinit/
 *               tier{0..4}/part00..04/tier{i}.root (tree tree: ne, t, sigy0..4)
 *   shaper 定义: analysis/common/StripCurrentShape_AIinit.C::ShapeStripCurrent
 *
 * 输出(目录自动创建, 仅一个 ROOT 文件):
 *   result/exp/macro/shaper_fit_adc1400_n1_AIinit.root
 *     TGraph   data_adc1400_tier0..4  (22 点, x=0..525 ns, 归一化 ADC<1400 层平均)
 *     TGraph   fit_n1_tier0..4        (0.5 ns 密网格 1051 点, n=1 拟合曲线)
 *     TNamed   shaper_model           (n=1 shaper 公式说明)
 *     TParameter: shaper_n, tau_ns, tau_err_plus_ns, tau_err_minus_ns,
 *       tau_profile_low_ns, tau_profile_high_ns, ssr, dof, rmse_overall,
 *       amplitude_tier0..4, rmse_tier0..4,
 *       extraction_selected/rejected/rejection_fraction_tier0..4,
 *       extraction_selected_total, extraction_rejected_total,
 *       extraction_accepted_before_cut_total, extraction_rejection_fraction_total,
 *       simulation_selected_tier0..4, simulation_selected_total
 *
 * 约定:
 *   - max ADC 是 delay 对齐/线性插值前原始采样最大值; 命中波形不单条归一化,
 *     按层等权平均后除以均值峰值; delay_idx=(delayMapY[strip_id]+t1)/25.0。
 *   - 模拟: ne>0 且长度/有限/时间轴合法事例等权平均, S(t)=sum(sigy0..4), 不除 ne, 取负转正极性。
 *   - h_1(t;tau)=exp(1)*(t/tau)*exp(-t/tau) (t>0), 否则 0; 卷积乘 dt=0.5 ns,
 *     截断 1400 点, 取索引 0,50,...,1050; 5 层共用 tau in [5,200] ns;
 *     A_tier>=0 变量投影; 5x22 等权最小二乘; profile Delta chi^2=1 用 s^2=SSR/dof, dof=104。
 *
 * 运行(从项目根目录, 无参数, 纯 Cling 直接执行):
 *   root -l -b -q analysis/exp/macro/fit_shaper_adc1400_n1_AIinit.C
 *
 * 作者: AIinit    日期: 2026-12-20
 */

#include <TFile.h>
#include <TGraph.h>
#include <TH1.h>
#include <TInterpreter.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TString.h>
#include <TTree.h>
#include <unistd.h>
#include <dirent.h>
#include <sys/stat.h>
#include <nlohmann/json.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <limits.h>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../../common/StripCurrentShape_AIinit.C"
#include "../../common/TierRawMean_AIinit.C"

namespace {

constexpr int kNTiers = 5;
constexpr int kNSample = 22;
constexpr int kNSim = 1400;
constexpr int kSampleStride = 50;
constexpr int kNDense = 1051;
constexpr int kFitDof = kNTiers * kNSample - 1 - kNTiers;
constexpr double kTimeStep = 0.5;
constexpr double kSampleStep = 25.0;
constexpr double kTauMin = 5.0;
constexpr double kTauMax = 200.0;

inline std::string resolve_repo_root() {
  char resolved[PATH_MAX];
  TString path = __FILE__;
  if (realpath(__FILE__, resolved)) {
    path = resolved;
  } else if (!path.BeginsWith("/")) {
    path = TString::Format("%s/%s", gSystem->WorkingDirectory(), path.Data());
  }
  for (int i = 0; i < 4; ++i) {
    path = gSystem->DirName(path.Data());
  }
  return std::string(path.Data());
}

const std::string kRepoRoot = resolve_repo_root();
const std::string kRawPath = kRepoRoot + "/data/exp_raw/t1_plateau/run350_t.root";
const std::string kTracksPath = kRepoRoot + "/result/exp/study/angle_scan/350t/DeconvAnalysis_t0.root";
const std::string kDelayPath = kRepoRoot + "/result/exp/study/angle_scan/350t/DeconvDelay_t0.root";
const std::string kGeometryPath = kRepoRoot + "/data/exp_raw/Geometry.json";
const std::string kMatrixPath = kRepoRoot + "/data/template/matrix_drift500_uniform_total_AIinit.root";
const std::string kSimBase = kRepoRoot + "/data/sim/raw_adc_full_AIinit";
const std::string kOutputDir = kRepoRoot + "/result/exp/macro";
const std::string kOutputRoot = kOutputDir + "/shaper_fit_adc1400_n1_AIinit.root";

using WaveArray = std::array<std::array<double, kNSample>, kNTiers>;
using DenseArray = std::array<std::array<double, kNDense>, kNTiers>;

struct ExtractedWaveforms {
  std::array<int, kNTiers> vec_counts_{};
  std::array<int, kNTiers> vec_rejected_{};
  std::array<double, kNTiers> vec_rejection_fraction_{};
  WaveArray mat_y_{};
  int total_selected_ = 0;
  int total_rejected_ = 0;
  int total_before_cut_ = 0;
  double total_rejection_fraction_ = 0.0;
};

struct SimTierStats {
  int entries_ = 0;
  int selected_ = 0;
  long long total_ne_ = 0;
  double mean_gain_ = 0.0;
};

struct SimData {
  std::array<std::array<double, kNSim>, kNTiers> mat_mean_raw_{};
  std::array<SimTierStats, kNTiers> vec_stats_{};
};

struct FitResult {
  double tau_ = 0.0;
  double tau_plus_ = 0.0;
  double tau_minus_ = 0.0;
  double tau_low_ = 0.0;
  double tau_high_ = 0.0;
  bool is_lower_hits_bound_ = false;
  bool is_upper_hits_bound_ = false;
  double s2_per_dof_ = 0.0;
  double ssr_ = 0.0;
  double overall_rmse_ = 0.0;
  int dof_ = kFitDof;
  std::array<double, kNTiers> vec_amplitudes_{};
  std::array<double, kNTiers> vec_rmse_tier_{};
};

std::map<int, std::vector<int>> load_dut_y_map() {
  std::ifstream in_file(kGeometryPath);
  if (!in_file) {
    throw std::runtime_error("无法打开 geometry 文件: " + kGeometryPath);
  }
  nlohmann::json doc;
  try {
    in_file >> doc;
  } catch (const std::exception& err) {
    throw std::runtime_error("解析 geometry JSON 失败: " + std::string(err.what()));
  }
  if (!doc.is_array()) {
    throw std::runtime_error("Geometry.json 顶层不是数组");
  }
  std::map<int, std::vector<int>> dut_map;
  for (const auto& det : doc) {
    if (!det.is_object() || !det.contains("detectorId") || !det.contains("planeId") ||
        !det.contains("chipId") || !det.contains("id0")) {
      throw std::runtime_error("Geometry.json 条目缺少 detectorId/planeId/chipId/id0");
    }
    if (det.at("detectorId").get<int>() != 10 || det.at("planeId").get<int>() != 1) {
      continue;
    }
    const int chip_id = det.at("chipId").get<int>();
    std::vector<int> vec_strips;
    for (const auto& id_value : det.at("id0")) {
      vec_strips.push_back(id_value.get<int>());
    }
    dut_map[chip_id] = vec_strips;
  }
  if (dut_map.find(10) == dut_map.end() || dut_map.find(11) == dut_map.end()) {
    throw std::runtime_error("Geometry.json 未找到 detectorId=10, planeId=1 的 chipId 10/11");
  }
  return dut_map;
}

std::map<long long, std::pair<double, double>> load_selected_tracks() {
  TFile file_in(kTracksPath.c_str(), "READ");
  if (file_in.IsZombie()) {
    throw std::runtime_error("无法打开 tracks 文件: " + kTracksPath);
  }
  TTree* t_clusters = file_in.Get<TTree>("selectedClusters");
  if (!t_clusters) {
    throw std::runtime_error("tracks 文件缺少 tree selectedClusters: " + kTracksPath);
  }
  if (!t_clusters->GetBranch("event") || !t_clusters->GetBranch("cluster.type") ||
      !t_clusters->GetBranch("residual.trueK") || !t_clusters->GetBranch("residual.trueB")) {
    throw std::runtime_error("selectedClusters 缺少 event/cluster.type/residual.trueK/residual.trueB 分支");
  }
  Int_t event = 0;
  Int_t cluster_type = 0;
  Double_t true_k = 0.0;
  Double_t true_b = 0.0;
  t_clusters->SetBranchStatus("*", 0);
  t_clusters->SetBranchStatus("event", 1);
  t_clusters->SetBranchStatus("cluster.type", 1);
  t_clusters->SetBranchStatus("residual.trueK", 1);
  t_clusters->SetBranchStatus("residual.trueB", 1);
  t_clusters->SetBranchAddress("event", &event);
  t_clusters->SetBranchAddress("cluster.type", &cluster_type);
  t_clusters->SetBranchAddress("residual.trueK", &true_k);
  t_clusters->SetBranchAddress("residual.trueB", &true_b);

  std::map<long long, std::pair<double, double>> tracks_map;
  for (Long64_t i_evt = 0; i_evt < t_clusters->GetEntries(); ++i_evt) {
    if (t_clusters->GetEntry(i_evt) <= 0 || cluster_type != 1) {
      continue;
    }
    if (!std::isfinite(true_k) || !std::isfinite(true_b) || std::fabs(true_k) < 0.15) {
      continue;
    }
    tracks_map[static_cast<long long>(event)] = {true_b, true_k};
  }
  return tracks_map;
}

std::array<double, 257> load_delay_map_y() {
  TFile file_in(kDelayPath.c_str(), "READ");
  if (file_in.IsZombie()) {
    throw std::runtime_error("无法打开 delay 文件: " + kDelayPath);
  }
  TH1* h_delay = file_in.Get<TH1>("delayMapY");
  if (!h_delay) {
    throw std::runtime_error("delay 文件缺少 histogram delayMapY: " + kDelayPath);
  }
  if (h_delay->GetNbinsX() < 256) {
    throw std::runtime_error("delayMapY bin 数小于 256");
  }
  std::array<double, 257> vec_delay{};
  for (int i_strip = 1; i_strip <= 256; ++i_strip) {
    vec_delay[i_strip] = h_delay->GetBinContent(i_strip);
  }
  return vec_delay;
}

std::array<double, kNTiers> load_z_vector() {
  TFile file_in(kMatrixPath.c_str(), "READ");
  if (file_in.IsZombie()) {
    throw std::runtime_error("无法打开 matrix 文件: " + kMatrixPath);
  }
  TTree* t_matrix = file_in.Get<TTree>("matrix_tree");
  if (!t_matrix) {
    throw std::runtime_error("matrix 文件缺少 tree matrix_tree: " + kMatrixPath);
  }
  if (!t_matrix->GetBranch("templateZ")) {
    throw std::runtime_error("matrix_tree 缺少 templateZ 分支");
  }
  Double_t template_z = 0.0;
  t_matrix->SetBranchStatus("*", 0);
  t_matrix->SetBranchStatus("templateZ", 1);
  t_matrix->SetBranchAddress("templateZ", &template_z);
  std::vector<double> vec_z_raw;
  for (Long64_t i_evt = 0; i_evt < t_matrix->GetEntries(); ++i_evt) {
    if (t_matrix->GetEntry(i_evt) <= 0) {
      continue;
    }
    if (!std::isfinite(template_z)) {
      throw std::runtime_error("templateZ 出现非有限值");
    }
    vec_z_raw.push_back(static_cast<double>(template_z));
  }
  if (static_cast<int>(vec_z_raw.size()) != kNTiers) {
    throw std::runtime_error("templateZ 层数不等于 5");
  }
  std::array<double, kNTiers> vec_z{};
  for (int i_tier = 0; i_tier < kNTiers; ++i_tier) {
    vec_z[i_tier] = vec_z_raw[i_tier];
  }
  return vec_z;
}

double interpolate_linear(const std::vector<short>& vec_adc, double index) {
  const int n_pts = static_cast<int>(vec_adc.size());
  if (n_pts <= 0 || index < 0.0 || index > static_cast<double>(n_pts - 1)) {
    return 0.0;
  }
  const int i_floor = static_cast<int>(std::floor(index));
  if (i_floor >= n_pts - 1) {
    return static_cast<double>(vec_adc[n_pts - 1]);
  }
  const double frac = index - static_cast<double>(i_floor);
  return static_cast<double>(vec_adc[i_floor]) * (1.0 - frac) +
         static_cast<double>(vec_adc[i_floor + 1]) * frac;
}

void remove_directory_recursive(const char* path_dir) {
  DIR* dir_handle = opendir(path_dir);
  if (!dir_handle) {
    rmdir(path_dir);
    return;
  }
  struct dirent* dir_entry = 0;
  while ((dir_entry = readdir(dir_handle)) != 0) {
    if (std::strcmp(dir_entry->d_name, ".") == 0 || std::strcmp(dir_entry->d_name, "..") == 0) {
      continue;
    }
    const TString full_path = TString::Format("%s/%s", path_dir, dir_entry->d_name);
    struct stat file_info;
    if (stat(full_path.Data(), &file_info) == 0 && S_ISDIR(file_info.st_mode)) {
      remove_directory_recursive(full_path.Data());
    } else {
      unlink(full_path.Data());
    }
  }
  closedir(dir_handle);
  rmdir(path_dir);
}

void ensure_apv_q_dictionary() {
  const TString original_cwd = gSystem->WorkingDirectory();
  const char* tmp_env = std::getenv("TMPDIR");
  const char* tmp_base = (tmp_env && *tmp_env) ? tmp_env : "/tmp";
  const TString temp_dir = TString::Format("%s/fit_shaper_adc1400_n1_AIinit_dict_%lld",
                                           tmp_base, static_cast<long long>(::getpid()));
  gSystem->mkdir(temp_dir.Data(), true);
  if (gSystem->AccessPathName(temp_dir.Data())) {
    throw std::runtime_error("无法创建临时字典目录: " + std::string(temp_dir.Data()));
  }
  bool is_success = false;
  std::string error_message;
  try {
    if (chdir(temp_dir.Data()) != 0) {
      throw std::runtime_error("无法进入临时字典目录");
    }
    gInterpreter->GenerateDictionary("std::vector<std::vector<short>>", "vector");
    is_success = true;
  } catch (const std::exception& err) {
    error_message = err.what();
  } catch (...) {
    error_message = "未知异常";
  }
  const bool is_restore_ok = (chdir(original_cwd.Data()) == 0);
  remove_directory_recursive(temp_dir.Data());
  if (!is_restore_ok) {
    throw std::runtime_error("无法恢复当前工作目录");
  }
  if (!is_success) {
    throw std::runtime_error("生成 apv_q 字典失败: " + error_message);
  }
}

ExtractedWaveforms extract_waveforms(
    const std::map<int, std::vector<int>>& dut_map,
    const std::map<long long, std::pair<double, double>>& tracks_map,
    const std::array<double, 257>& vec_delay,
    const std::array<double, kNTiers>& vec_z) {
  ensure_apv_q_dictionary();

  TFile file_in(kRawPath.c_str(), "READ");
  if (file_in.IsZombie()) {
    throw std::runtime_error("无法打开 raw 文件: " + kRawPath);
  }
  TTree* t_raw = file_in.Get<TTree>("raw");
  if (!t_raw) {
    throw std::runtime_error("raw 文件缺少 tree raw: " + kRawPath);
  }
  if (!t_raw->GetBranch("t1") || !t_raw->GetBranch("apv_id") ||
      !t_raw->GetBranch("apv_ch") || !t_raw->GetBranch("apv_q")) {
    throw std::runtime_error("raw tree 缺少 t1/apv_id/apv_ch/apv_q 分支");
  }
  Double_t t1 = 0.0;
  std::vector<unsigned int>* vec_apv_id = nullptr;
  std::vector<unsigned int>* vec_apv_ch = nullptr;
  std::vector<std::vector<short>>* mat_apv_q = nullptr;
  t_raw->SetBranchStatus("*", 0);
  t_raw->SetBranchStatus("t1", 1);
  t_raw->SetBranchStatus("apv_id", 1);
  t_raw->SetBranchStatus("apv_ch", 1);
  t_raw->SetBranchStatus("apv_q", 1);
  if (t_raw->SetBranchAddress("t1", &t1) != 0 ||
      t_raw->SetBranchAddress("apv_id", &vec_apv_id) != 0 ||
      t_raw->SetBranchAddress("apv_ch", &vec_apv_ch) != 0 ||
      t_raw->SetBranchAddress("apv_q", &mat_apv_q) != 0) {
    throw std::runtime_error("raw tree 分支地址设置失败");
  }

  ExtractedWaveforms ext;
  WaveArray mat_sum_wave{};
  const Long64_t n_raw_entries = t_raw->GetEntries();
  for (const auto& track : tracks_map) {
    const long long event = track.first;
    if (event < 0 || event >= n_raw_entries) {
      continue;
    }
    if (t_raw->GetEntry(static_cast<Long64_t>(event)) <= 0 || !std::isfinite(t1)) {
      continue;
    }
    const double true_b = track.second.first;
    const double true_k = track.second.second;
    for (size_t i_ch = 0; i_ch < vec_apv_id->size(); ++i_ch) {
      const auto it_dut = dut_map.find(static_cast<int>((*vec_apv_id)[i_ch]));
      if (it_dut == dut_map.end() || i_ch >= vec_apv_ch->size() || i_ch >= mat_apv_q->size()) {
        continue;
      }
      const int channel = static_cast<int>((*vec_apv_ch)[i_ch]);
      if (channel < 0 || channel >= static_cast<int>(it_dut->second.size())) {
        continue;
      }
      const int strip_id = it_dut->second[channel];
      if (strip_id < 1 || strip_id > 256) {
        continue;
      }
      const double y_strip = static_cast<double>(strip_id) * 0.4;
      const double z_strip = (y_strip - true_b) / true_k;
      int best_tier = -1;
      double best_dz = 1.0e9;
      for (int i_tier = 0; i_tier < kNTiers; ++i_tier) {
        const double dz = std::fabs(z_strip - vec_z[i_tier]);
        if (dz < best_dz) {
          best_dz = dz;
          best_tier = i_tier;
        }
      }
      if (best_tier < 0 || best_dz > 0.3) {
        continue;
      }
      const std::vector<short>& vec_adc = (*mat_apv_q)[i_ch];
      const int n_samples = static_cast<int>(vec_adc.size());
      if (n_samples < kNSample) {
        continue;
      }
      double max_adc = -std::numeric_limits<double>::infinity();
      for (int i_sample = 0; i_sample < n_samples; ++i_sample) {
        const double value = static_cast<double>(vec_adc[i_sample]);
        if (value > max_adc) {
          max_adc = value;
        }
      }
      if (max_adc < 80.0) {
        continue;
      }
      const double delay_index = (vec_delay[strip_id] + t1) / kSampleStep;
      if (delay_index < 0.0 || delay_index + static_cast<double>(kNSample) > static_cast<double>(n_samples)) {
        continue;
      }
      std::array<double, kNSample> vec_shifted{};
      for (int i_sample = 0; i_sample < kNSample; ++i_sample) {
        vec_shifted[i_sample] = interpolate_linear(vec_adc, static_cast<double>(i_sample) + delay_index);
      }
      double peak_value = vec_shifted[0];
      for (int i_sample = 1; i_sample < kNSample; ++i_sample) {
        if (vec_shifted[i_sample] > peak_value) {
          peak_value = vec_shifted[i_sample];
        }
      }
      if (peak_value <= 0.0) {
        continue;
      }
      if (max_adc < 1400.0) {
        ++ext.vec_counts_[best_tier];
        for (int i_sample = 0; i_sample < kNSample; ++i_sample) {
          mat_sum_wave[best_tier][i_sample] += vec_shifted[i_sample];
        }
      } else {
        ++ext.vec_rejected_[best_tier];
      }
    }
  }

  for (int i_tier = 0; i_tier < kNTiers; ++i_tier) {
    const int n_before_cut = ext.vec_counts_[i_tier] + ext.vec_rejected_[i_tier];
    ext.total_selected_ += ext.vec_counts_[i_tier];
    ext.total_rejected_ += ext.vec_rejected_[i_tier];
    ext.total_before_cut_ += n_before_cut;
    if (n_before_cut > 0) {
      ext.vec_rejection_fraction_[i_tier] =
          static_cast<double>(ext.vec_rejected_[i_tier]) / static_cast<double>(n_before_cut);
    }
    if (ext.vec_counts_[i_tier] <= 0) {
      throw std::runtime_error(Form("tier %d ADC<1400 选中事例数为 0", i_tier));
    }
    for (int i_sample = 0; i_sample < kNSample; ++i_sample) {
      ext.mat_y_[i_tier][i_sample] = mat_sum_wave[i_tier][i_sample] / static_cast<double>(ext.vec_counts_[i_tier]);
    }
    double peak = ext.mat_y_[i_tier][0];
    for (int i_sample = 1; i_sample < kNSample; ++i_sample) {
      if (ext.mat_y_[i_tier][i_sample] > peak) {
        peak = ext.mat_y_[i_tier][i_sample];
      }
    }
    for (int i_sample = 0; i_sample < kNSample; ++i_sample) {
      ext.mat_y_[i_tier][i_sample] = peak > 0.0 ? ext.mat_y_[i_tier][i_sample] / peak : 0.0;
    }
  }
  if (ext.total_before_cut_ > 0) {
    ext.total_rejection_fraction_ =
        static_cast<double>(ext.total_rejected_) / static_cast<double>(ext.total_before_cut_);
  }
  return ext;
}

SimData load_simulation_mean_raw() {
  SimData sim_data;
  for (int i_tier = 0; i_tier < kNTiers; ++i_tier) {
    const auto tier_mean = TierRawMean::LoadTierRawMean(kSimBase, i_tier, 5, false, true);
    SimTierStats& stats = sim_data.vec_stats_[i_tier];
    stats.entries_ = static_cast<int>(tier_mean.total_entries_);
    stats.selected_ = static_cast<int>(tier_mean.selected_entries_);
    stats.total_ne_ = static_cast<long long>(tier_mean.total_ne_);
    stats.mean_gain_ = tier_mean.mean_gain_;
    for (int i_sample = 0; i_sample < kNSim; ++i_sample) {
      sim_data.mat_mean_raw_[i_tier][i_sample] = -tier_mean.vec_mean_y_[i_sample];
    }
  }
  return sim_data;
}

WaveArray build_templates(const SimData& sim, double tau) {
  WaveArray mat_templates{};
  const size_t n_len = static_cast<size_t>((kNSample - 1) * kSampleStride + 1);
  for (int i_tier = 0; i_tier < kNTiers; ++i_tier) {
    const auto vec_shaped = ShapeStripCurrent(sim.mat_mean_raw_[i_tier].data(), n_len, kTimeStep, tau);
    for (int i_sample = 0; i_sample < kNSample; ++i_sample) {
      mat_templates[i_tier][i_sample] = vec_shaped[i_sample * kSampleStride];
    }
  }
  return mat_templates;
}

struct SolveResult {
  std::array<double, kNTiers> vec_amplitudes_{};
  std::array<double, kNTiers> vec_ssr_tier_{};
  double ssr_ = 0.0;
};

SolveResult solve_nonnegative(const WaveArray& mat_templates, const WaveArray& mat_y_obs) {
  SolveResult result;
  for (int i_tier = 0; i_tier < kNTiers; ++i_tier) {
    double denom = 0.0;
    double numer = 0.0;
    for (int i_sample = 0; i_sample < kNSample; ++i_sample) {
      const double tpl_val = mat_templates[i_tier][i_sample];
      denom += tpl_val * tpl_val;
      numer += tpl_val * mat_y_obs[i_tier][i_sample];
    }
    double amplitude = 0.0;
    if (denom > 0.0) {
      amplitude = numer / denom;
      if (amplitude < 0.0) {
        amplitude = 0.0;
      }
    }
    result.vec_amplitudes_[i_tier] = amplitude;
    double ssr_tier = 0.0;
    for (int i_sample = 0; i_sample < kNSample; ++i_sample) {
      const double residual = mat_y_obs[i_tier][i_sample] - amplitude * mat_templates[i_tier][i_sample];
      ssr_tier += residual * residual;
    }
    result.vec_ssr_tier_[i_tier] = ssr_tier;
    result.ssr_ += ssr_tier;
  }
  return result;
}

double evaluate_ssr(const SimData& sim, const WaveArray& mat_y_obs, double tau) {
  return solve_nonnegative(build_templates(sim, tau), mat_y_obs).ssr_;
}

double evaluate_log_ssr(const SimData& sim, const WaveArray& mat_y_obs, double log_tau) {
  return evaluate_ssr(sim, mat_y_obs, std::exp(log_tau));
}

double find_tau_side(const SimData& sim, const WaveArray& mat_y_obs, double best_log_final,
                     int direction, double log_min, double log_max, double target,
                     bool& is_hits_bound) {
  const double edge = (direction < 0) ? log_min : log_max;
  const int n_steps = 400;
  double prev_log = best_log_final;
  for (int i_step = 1; i_step <= n_steps; ++i_step) {
    const double cur_log = best_log_final +
                           (edge - best_log_final) * static_cast<double>(i_step) /
                               static_cast<double>(n_steps);
    const double cur_val = evaluate_ssr(sim, mat_y_obs, std::exp(cur_log));
    if (cur_val > target) {
      double log_left = std::min(prev_log, cur_log);
      double log_right = std::max(prev_log, cur_log);
      double f_left = evaluate_ssr(sim, mat_y_obs, std::exp(log_left)) - target;
      double f_right = evaluate_ssr(sim, mat_y_obs, std::exp(log_right)) - target;
      double log_root = cur_log;
      if (f_left == 0.0) {
        log_root = log_left;
      } else if (f_right == 0.0) {
        log_root = log_right;
      } else if ((f_left < 0.0 && f_right > 0.0) || (f_left > 0.0 && f_right < 0.0)) {
        for (int i_iter = 0; i_iter < 200 && (log_right - log_left) > 1.0e-12; ++i_iter) {
          const double log_mid = 0.5 * (log_left + log_right);
          const double f_mid = evaluate_ssr(sim, mat_y_obs, std::exp(log_mid)) - target;
          if (f_mid == 0.0) {
            log_left = log_mid;
            log_right = log_mid;
            break;
          }
          if ((f_mid > 0.0) == (f_left > 0.0)) {
            log_left = log_mid;
            f_left = f_mid;
          } else {
            log_right = log_mid;
            f_right = f_mid;
          }
        }
        log_root = 0.5 * (log_left + log_right);
      }
      is_hits_bound = false;
      return std::exp(log_root);
    }
    prev_log = cur_log;
  }
  is_hits_bound = true;
  return (direction < 0) ? kTauMin : kTauMax;
}

FitResult fit_n1(const SimData& sim, const WaveArray& mat_y_obs) {
  FitResult fit;
  fit.dof_ = kFitDof;
  const double log_min = std::log(kTauMin);
  const double log_max = std::log(kTauMax);
  std::array<double, 61> vec_grid{};
  for (int i_grid = 0; i_grid < 61; ++i_grid) {
    vec_grid[i_grid] = log_min + (log_max - log_min) * static_cast<double>(i_grid) / 60.0;
  }
  double best_grid_ssr = std::numeric_limits<double>::infinity();
  int best_grid_index = -1;
  for (int i_grid = 0; i_grid < 61; ++i_grid) {
    const double ssr = evaluate_ssr(sim, mat_y_obs, std::exp(vec_grid[i_grid]));
    if (ssr < best_grid_ssr) {
      best_grid_ssr = ssr;
      best_grid_index = i_grid;
    }
  }
  const double log_lo = vec_grid[std::max(0, best_grid_index - 2)];
  const double log_hi = vec_grid[std::min(60, best_grid_index + 2)];
  const double golden = (std::sqrt(5.0) - 1.0) / 2.0;
  double log_a = log_lo;
  double log_b = log_hi;
  double log_c = log_b - golden * (log_b - log_a);
  double log_d = log_a + golden * (log_b - log_a);
  double fc = evaluate_log_ssr(sim, mat_y_obs, log_c);
  double fd = evaluate_log_ssr(sim, mat_y_obs, log_d);
  for (int i_iter = 0; i_iter < 200 && (log_b - log_a) > 1.0e-12; ++i_iter) {
    if (fc < fd) {
      log_b = log_d;
      log_d = log_c;
      fd = fc;
      log_c = log_b - golden * (log_b - log_a);
      fc = evaluate_log_ssr(sim, mat_y_obs, log_c);
    } else {
      log_a = log_c;
      log_c = log_d;
      fc = fd;
      log_d = log_a + golden * (log_b - log_a);
      fd = evaluate_log_ssr(sim, mat_y_obs, log_d);
    }
  }
  const double log_best = 0.5 * (log_a + log_b);
  const double ssr_best = evaluate_log_ssr(sim, mat_y_obs, log_best);
  fit.tau_ = std::exp(ssr_best <= best_grid_ssr ? log_best : vec_grid[best_grid_index]);

  const WaveArray mat_templates = build_templates(sim, fit.tau_);
  const SolveResult solved = solve_nonnegative(mat_templates, mat_y_obs);
  fit.vec_amplitudes_ = solved.vec_amplitudes_;
  fit.ssr_ = solved.ssr_;
  for (int i_tier = 0; i_tier < kNTiers; ++i_tier) {
    fit.vec_rmse_tier_[i_tier] = std::sqrt(solved.vec_ssr_tier_[i_tier] / static_cast<double>(kNSample));
  }
  fit.overall_rmse_ = std::sqrt(fit.ssr_ / static_cast<double>(kNTiers * kNSample));
  fit.s2_per_dof_ = fit.ssr_ / static_cast<double>(fit.dof_);
  const double target = fit.ssr_ + fit.s2_per_dof_;
  const double log_best_final = std::log(fit.tau_);
  fit.tau_low_ = find_tau_side(sim, mat_y_obs, log_best_final, -1, log_min, log_max, target,
                               fit.is_lower_hits_bound_);
  fit.tau_high_ = find_tau_side(sim, mat_y_obs, log_best_final, +1, log_min, log_max, target,
                                fit.is_upper_hits_bound_);
  fit.tau_minus_ = fit.tau_ - fit.tau_low_;
  fit.tau_plus_ = fit.tau_high_ - fit.tau_;
  return fit;
}

DenseArray build_dense_fit_curves(const SimData& sim, const FitResult& fit) {
  DenseArray mat_dense{};
  for (int i_tier = 0; i_tier < kNTiers; ++i_tier) {
    const auto vec_shaped = ShapeStripCurrent(sim.mat_mean_raw_[i_tier].data(), kNDense, kTimeStep, fit.tau_);
    for (int i_index = 0; i_index < kNDense; ++i_index) {
      mat_dense[i_tier][i_index] = fit.vec_amplitudes_[i_tier] * vec_shaped[i_index];
    }
  }
  return mat_dense;
}

void write_parameter(TFile& file_out, const char* name, int value) {
  TParameter<int> param(name, value);
  if (param.Write() <= 0) {
    throw std::runtime_error(std::string("写入参数失败: ") + name);
  }
}

void write_parameter(TFile& file_out, const char* name, double value) {
  TParameter<double> param(name, value);
  if (param.Write() <= 0) {
    throw std::runtime_error(std::string("写入参数失败: ") + name);
  }
}

void write_root_output(const ExtractedWaveforms& ext, const SimData& sim,
                       const FitResult& fit, const DenseArray& mat_dense) {
  gSystem->mkdir(kOutputDir.c_str(), true);
  TFile file_out(kOutputRoot.c_str(), "RECREATE");
  if (file_out.IsZombie()) {
    throw std::runtime_error("无法创建输出 ROOT 文件: " + kOutputRoot);
  }
  for (int i_tier = 0; i_tier < kNTiers; ++i_tier) {
    TGraph g_data(kNSample);
    const TString name_data = TString::Format("data_adc1400_tier%d", i_tier);
    const TString title_data = TString::Format(
        "ADC<1400 40deg run350 tier%d layer-mean Y;time [ns];normalized Y", i_tier);
    g_data.SetName(name_data.Data());
    g_data.SetTitle(title_data.Data());
    for (int i_sample = 0; i_sample < kNSample; ++i_sample) {
      g_data.SetPoint(i_sample, static_cast<double>(i_sample) * kSampleStep, ext.mat_y_[i_tier][i_sample]);
    }
    if (g_data.Write() <= 0) {
      throw std::runtime_error(std::string("写入 TGraph 失败: ") + name_data.Data());
    }

    TGraph g_fit(kNDense);
    const TString name_fit = TString::Format("fit_n1_tier%d", i_tier);
    const TString title_fit = TString::Format(
        "n=1 Garfield unipolar fit tier%d;time [ns];fit Y", i_tier);
    g_fit.SetName(name_fit.Data());
    g_fit.SetTitle(title_fit.Data());
    for (int i_index = 0; i_index < kNDense; ++i_index) {
      g_fit.SetPoint(i_index, static_cast<double>(i_index) * kTimeStep, mat_dense[i_tier][i_index]);
    }
    if (g_fit.Write() <= 0) {
      throw std::runtime_error(std::string("写入 TGraph 失败: ") + name_fit.Data());
    }
  }

  TNamed model("shaper_model",
               "n=1 Garfield unipolar shaper: h_1(t;tau)=exp(1)*(t/tau)*exp(-t/tau) for t>0, else 0");
  if (model.Write() <= 0) {
    throw std::runtime_error("写入 shaper_model 失败");
  }
  write_parameter(file_out, "shaper_n", 1);
  write_parameter(file_out, "tau_ns", fit.tau_);
  write_parameter(file_out, "tau_err_plus_ns", fit.tau_plus_);
  write_parameter(file_out, "tau_err_minus_ns", fit.tau_minus_);
  write_parameter(file_out, "tau_profile_low_ns", fit.tau_low_);
  write_parameter(file_out, "tau_profile_high_ns", fit.tau_high_);
  write_parameter(file_out, "ssr", fit.ssr_);
  write_parameter(file_out, "dof", fit.dof_);
  write_parameter(file_out, "rmse_overall", fit.overall_rmse_);
  int n_sim_selected_total = 0;
  for (int i_tier = 0; i_tier < kNTiers; ++i_tier) {
    write_parameter(file_out, TString::Format("amplitude_tier%d", i_tier).Data(),
                    fit.vec_amplitudes_[i_tier]);
    write_parameter(file_out, TString::Format("rmse_tier%d", i_tier).Data(), fit.vec_rmse_tier_[i_tier]);
    write_parameter(file_out, TString::Format("extraction_selected_tier%d", i_tier).Data(),
                    ext.vec_counts_[i_tier]);
    write_parameter(file_out, TString::Format("extraction_rejected_tier%d", i_tier).Data(),
                    ext.vec_rejected_[i_tier]);
    write_parameter(file_out, TString::Format("extraction_rejection_fraction_tier%d", i_tier).Data(),
                    ext.vec_rejection_fraction_[i_tier]);
    write_parameter(file_out, TString::Format("simulation_selected_tier%d", i_tier).Data(),
                    sim.vec_stats_[i_tier].selected_);
    n_sim_selected_total += sim.vec_stats_[i_tier].selected_;
  }
  write_parameter(file_out, "extraction_selected_total", ext.total_selected_);
  write_parameter(file_out, "extraction_rejected_total", ext.total_rejected_);
  write_parameter(file_out, "extraction_accepted_before_cut_total", ext.total_before_cut_);
  write_parameter(file_out, "extraction_rejection_fraction_total",
                  ext.total_rejection_fraction_);
  write_parameter(file_out, "simulation_selected_total", n_sim_selected_total);
  file_out.Close();
  FileStat_t output_info;
  if (gSystem->GetPathInfo(kOutputRoot.c_str(), output_info) != 0 || output_info.fSize == 0) {
    throw std::runtime_error("输出 ROOT 文件为空或未生成: " + kOutputRoot);
  }
}

}  // namespace

void fit_shaper_adc1400_n1_AIinit() {
  std::cout << "[1/5] 读取 geometry/tracks/delay/templateZ ..." << std::endl;
  const auto dut_map = load_dut_y_map();
  const auto tracks_map = load_selected_tracks();
  const auto vec_delay = load_delay_map_y();
  const auto vec_z = load_z_vector();

  std::cout << "[2/5] 提取 40deg run350 ADC<1400 层平均波形 ..." << std::endl;
  const ExtractedWaveforms ext = extract_waveforms(dut_map, tracks_map, vec_delay, vec_z);

  std::cout << "[3/5] 读取 25 个模拟 raw 文件并构造 mean_raw ..." << std::endl;
  const SimData sim = load_simulation_mean_raw();

  std::cout << "[4/5] n=1 Garfield unipolar shaper 拟合 ..." << std::endl;
  const FitResult fit = fit_n1(sim, ext.mat_y_);
  const DenseArray mat_dense = build_dense_fit_curves(sim, fit);

  std::cout << "[5/5] 写出精简 ROOT 结果 ..." << std::endl;
  write_root_output(ext, sim, fit, mat_dense);

  std::cout << std::fixed << std::setprecision(10);
  std::cout << "extraction selected tiers = [";
  for (int i_tier = 0; i_tier < kNTiers; ++i_tier) {
    std::cout << (i_tier ? ", " : "") << ext.vec_counts_[i_tier];
  }
  std::cout << "], rejected tiers = [";
  for (int i_tier = 0; i_tier < kNTiers; ++i_tier) {
    std::cout << (i_tier ? ", " : "") << ext.vec_rejected_[i_tier];
  }
  std::cout << "], total selected = " << ext.total_selected_
            << ", rejected = " << ext.total_rejected_ << "/" << ext.total_before_cut_
            << " (" << ext.total_rejection_fraction_ * 100.0 << "%)" << std::endl;
  std::cout << "simulation selected tiers = [";
  for (int i_tier = 0; i_tier < kNTiers; ++i_tier) {
    std::cout << (i_tier ? ", " : "") << sim.vec_stats_[i_tier].selected_;
  }
  std::cout << "]" << std::endl;
  std::cout << "n=1 fit: tau = " << fit.tau_ << " ns (+" << fit.tau_plus_ << " / -"
            << fit.tau_minus_ << "), SSR = " << fit.ssr_ << ", dof = " << fit.dof_
            << ", overall RMSE = " << fit.overall_rmse_ << std::endl;
  std::cout << "rmse_tier = [";
  for (int i_tier = 0; i_tier < kNTiers; ++i_tier) {
    std::cout << (i_tier ? ", " : "") << fit.vec_rmse_tier_[i_tier];
  }
  std::cout << "], amplitude_tier = [";
  for (int i_tier = 0; i_tier < kNTiers; ++i_tier) {
    std::cout << (i_tier ? ", " : "") << fit.vec_amplitudes_[i_tier];
  }
  std::cout << "]" << std::endl;
  std::cout << "wrote " << kOutputRoot << std::endl;
}
