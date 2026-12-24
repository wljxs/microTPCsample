/*
 * 实验 5 层平均响应矩阵适配宏（支持 500 V 与 250 V 及任意 n=1 unipolar shaper tau）
 *
 * 用途：
 *   支持两种 0.5 ns 原始电流输入，调用 analysis/common/StripCurrentShape_AIinit.C 做一阶单极整形，
 *   下采样为 5 ns 网格（140 点，0..695 ns）的 matrix_tree（t, sigx_conv, sigy_conv, templateZ, mean_gain），
 *   写入 data/template/ 供 analysis/exp（DeconvInit::LoadResponseMatrices）直接读取：
 *   1) 分区域逐条电流表（.root 文件，如 data/template/raw_current_40um_AIinit.root，由
 *      garfield_strip_raw_current_AIinit.C 生成）：按层聚合全部 (subz, ix, iy) 格的 current_sum，
 *      除以 0.5 * sum_count（扣除正交轴两重共享条计数），得到 |Δu| < 0.4 mm 内共享条总电流均值；
 *   2) 原始单电子模拟分片目录（如 data/sim/raw_adc_full_AIinit，含 tier{0..nTiers-1}/part{00..nParts-1}/tier{i}.root）：
 *      经 TierRawMean_AIinit.C 对每事例 5 条信号求和并按 ne > 0 等权平均。
 *
 * 约定：
 *   - 两种输入均保持原极性（X 正、Y 负）、单位 fC/ns（每初级电子）；
 *   - 默认不覆盖已有输出文件（使用 CREATE）；需要重建时请指定新输出路径。
 *
 * 运行（从仓库根目录，纯 Cling 直接执行）：
 *   root -l -b -q 'analysis/exp/macro/build_exp_matrix_AIinit.C()'
 *   root -l -b -q 'analysis/exp/macro/build_exp_matrix_AIinit.C("data/template/raw_current_40um_AIinit.root","data/template/matrix_drift500_n1_tau43p46_AIinit.root",43.45965093619027)'
 *   root -l -b -q 'analysis/exp/macro/build_exp_matrix_AIinit.C("data/sim/raw_adc_full_AIinit","data/template/matrix_drift500_uniform_total_AIinit.root",50.0,5,5)'
 */

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TString.h>
#include <TTree.h>

#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../common/StripCurrentShape_AIinit.C"
#include "../../common/TierRawMean_AIinit.C"

namespace {

constexpr int kOutStride = 10;  // 0.5 ns * 10 = 5.0 ns, 140 points (0..695 ns)
constexpr int kNOut = TierRawMean::kRawPoints / kOutStride;

std::vector<double> shape_and_downsample(const std::array<double, TierRawMean::kRawPoints>& vec_raw, double tau) {
  const auto vec_shaped = ShapeStripCurrent(vec_raw.data(), vec_raw.size(), TierRawMean::kRawDt, tau);
  std::vector<double> vec_out(kNOut, 0.0);
  for (int i_sample = 0; i_sample < kNOut; ++i_sample) {
    vec_out[i_sample] = vec_shaped[i_sample * kOutStride];
  }
  return vec_out;
}

void verify_against_ref50(const std::vector<TierRawMean::Result>& vec_tiers, const std::string& ref_matrix_50) {
  if (ref_matrix_50.empty()) return;
  TFile file_ref(ref_matrix_50.c_str(), "READ");
  if (file_ref.IsZombie()) {
    std::cerr << "[build_exp_matrix_AIinit] warning: cannot open ref 50 ns matrix: "
              << ref_matrix_50 << '\n';
    return;
  }
  auto* t_ref = file_ref.Get<TTree>("matrix_tree");
  if (!t_ref || t_ref->GetEntries() != static_cast<Long64_t>(vec_tiers.size())) return;

  std::vector<double>* vec_ref_x = nullptr;
  std::vector<double>* vec_ref_y = nullptr;
  t_ref->SetBranchAddress("sigx_conv", &vec_ref_x);
  t_ref->SetBranchAddress("sigy_conv", &vec_ref_y);

  double max_abs_diff_x = 0.0, max_abs_diff_y = 0.0;
  double max_peak_rel_x = 0.0, max_peak_rel_y = 0.0;
  for (size_t i_tier = 0; i_tier < vec_tiers.size(); ++i_tier) {
    t_ref->GetEntry(static_cast<Long64_t>(i_tier));
    const auto vec_cx = shape_and_downsample(vec_tiers[i_tier].vec_mean_x_, 50.0);
    const auto vec_cy = shape_and_downsample(vec_tiers[i_tier].vec_mean_y_, 50.0);
    double peak_x = 0.0, peak_y = 0.0;
    for (int i_sample = 0; i_sample < kNOut; ++i_sample) {
      peak_x = std::max(peak_x, std::fabs((*vec_ref_x)[i_sample]));
      peak_y = std::max(peak_y, std::fabs((*vec_ref_y)[i_sample]));
    }
    for (int i_sample = 0; i_sample < kNOut; ++i_sample) {
      const double diff_x = std::fabs(vec_cx[i_sample] - (*vec_ref_x)[i_sample]);
      const double diff_y = std::fabs(vec_cy[i_sample] - (*vec_ref_y)[i_sample]);
      max_abs_diff_x = std::max(max_abs_diff_x, diff_x);
      max_abs_diff_y = std::max(max_abs_diff_y, diff_y);
      if (peak_x > 0.0) max_peak_rel_x = std::max(max_peak_rel_x, diff_x / peak_x);
      if (peak_y > 0.0) max_peak_rel_y = std::max(max_peak_rel_y, diff_y / peak_y);
    }
  }
  std::cout << "[build_exp_matrix_AIinit] self-check tau=50 ns vs " << ref_matrix_50
            << ": maxAbsDiff X/Y = " << max_abs_diff_x << " / " << max_abs_diff_y
            << ", maxRelToPeak X/Y = " << max_peak_rel_x * 100.0 << "% / "
            << max_peak_rel_y * 100.0 << "%\n";
}

std::vector<TierRawMean::Result> load_from_regional_template(const std::string& template_path,
                                                             int expected_tiers) {
  TFile file_in(template_path.c_str(), "READ");
  if (file_in.IsZombie()) {
    throw std::runtime_error("build_exp_matrix_AIinit: cannot open " + template_path);
  }
  auto* width_um_param = file_in.Get<TParameter<int>>("width_um");
  auto* t_templates = file_in.Get<TTree>("templates");
  if (!width_um_param || !t_templates || t_templates->GetEntries() != expected_tiers ||
      width_um_param->GetVal() <= 0 || 800 % width_um_param->GetVal() != 0) {
    throw std::runtime_error("build_exp_matrix_AIinit: invalid regional template " + template_path);
  }
  const int bins = 800 / width_um_param->GetVal();
  constexpr int kAxes = 2;
  constexpr int kSubZ = 5;
  const size_t n_cells_per_layer = static_cast<size_t>(kAxes) * kSubZ * bins * bins;

  int layer = -1;
  double z_row[6]{};
  std::vector<double> vec_count_row(n_cells_per_layer);
  std::vector<double> vec_ne_row(n_cells_per_layer);
  std::vector<double> vec_curr_row(n_cells_per_layer * TierRawMean::kRawPoints);
  t_templates->SetBranchAddress("layer", &layer);
  t_templates->SetBranchAddress("z", z_row);
  t_templates->SetBranchAddress("count", vec_count_row.data());
  t_templates->SetBranchAddress("sum_ne", vec_ne_row.data());
  t_templates->SetBranchAddress("current_sum", vec_curr_row.data());

  std::vector<TierRawMean::Result> vec_tiers(static_cast<size_t>(expected_tiers));
  for (int i_tier = 0; i_tier < expected_tiers; ++i_tier) {
    if (t_templates->GetEntry(i_tier) <= 0 || layer != i_tier) {
      throw std::runtime_error("build_exp_matrix_AIinit: layer mismatch in " + template_path);
    }
    double sum_count[kAxes]{};
    double sum_ne[kAxes]{};
    double mat_sum_curr[kAxes][TierRawMean::kRawPoints] = {};
    for (int i_axis = 0; i_axis < kAxes; ++i_axis) {
      for (int i_subz = 0; i_subz < kSubZ; ++i_subz) {
        for (int ix = 0; ix < bins; ++ix) {
          for (int iy = 0; iy < bins; ++iy) {
            const size_t idx = ((static_cast<size_t>(i_axis) * kSubZ + i_subz) * bins + ix) * bins + iy;
            sum_count[i_axis] += vec_count_row[idx];
            sum_ne[i_axis] += vec_ne_row[idx];
            const double* curr_row = vec_curr_row.data() + idx * TierRawMean::kRawPoints;
            for (int i_t = 0; i_t < TierRawMean::kRawPoints; ++i_t) {
              mat_sum_curr[i_axis][i_t] += curr_row[i_t];
            }
          }
        }
      }
    }
    if (!(sum_count[0] > 0.0) || !(sum_ne[0] > 0.0) || !(sum_count[1] > 0.0)) {
      throw std::runtime_error(
          TString::Format("build_exp_matrix_AIinit: empty cell counts in tier %d", i_tier).Data());
    }

    auto& res = vec_tiers[static_cast<size_t>(i_tier)];
    res.template_z_ = 0.5 * (z_row[0] + z_row[5]);
    // 交点表每个有效电子在两轴各有 2 条落在 |Δu|<0.4 mm，正交轴使每条信号重复计入 2 次：
    // 有效电子数为 sum_count / 4，每电子共享条总电流为 mat_sum_curr / (0.5 * sum_count)。
    res.selected_entries_ = std::llround(sum_count[0] / 4.0);
    res.total_entries_ = res.selected_entries_;
    res.total_ne_ = std::llround(sum_ne[0] / 4.0);
    res.mean_gain_ = sum_ne[0] / sum_count[0];
    const double inv_x = 2.0 / sum_count[0];
    const double inv_y = 2.0 / sum_count[1];
    for (int i_t = 0; i_t < TierRawMean::kRawPoints; ++i_t) {
      res.vec_mean_x_[i_t] = mat_sum_curr[0][i_t] * inv_x;
      res.vec_mean_y_[i_t] = mat_sum_curr[1][i_t] * inv_y;
    }
  }
  return vec_tiers;
}

}  // namespace

void build_exp_matrix_AIinit(
    const char* input_path = "data/template/raw_current_40um_AIinit.root",
    const char* output_file = "data/template/matrix_drift500_uniform_total_AIinit.root",
    double tau = 50.0,
    int n_tiers = 5,
    int n_parts = 5,
    const char* ref_matrix_50 = "") {
  if (!input_path || !*input_path || !output_file || !*output_file || !std::isfinite(tau) || tau <= 0.0 ||
      n_tiers <= 0 || n_parts <= 0) {
    throw std::invalid_argument("build_exp_matrix_AIinit: invalid arguments");
  }
  FileStat_t input_info;
  if (gSystem->GetPathInfo(input_path, input_info) != 0 ||
      (!R_ISREG(input_info.fMode) && !R_ISDIR(input_info.fMode))) {
    throw std::runtime_error(std::string("build_exp_matrix_AIinit: input not found: ") + input_path);
  }
  const bool is_regional_template = R_ISREG(input_info.fMode);

  if (!gSystem->AccessPathName(output_file)) {
    throw std::runtime_error(std::string("build_exp_matrix_AIinit: output already exists: ") + output_file);
  }
  const TString out_dir = gSystem->DirName(output_file);
  if (out_dir.Length() > 0 && out_dir != ".") {
    gSystem->mkdir(out_dir.Data(), true);
  }

  std::vector<TierRawMean::Result> vec_tiers;
  if (is_regional_template) {
    vec_tiers = load_from_regional_template(input_path, n_tiers);
  } else {
    vec_tiers.reserve(static_cast<size_t>(n_tiers));
    for (int i_tier = 0; i_tier < n_tiers; ++i_tier) {
      vec_tiers.push_back(TierRawMean::LoadTierRawMean(input_path, i_tier, n_parts, true, true));
    }
  }
  if (ref_matrix_50 && *ref_matrix_50) {
    verify_against_ref50(vec_tiers, ref_matrix_50);
  }

  std::vector<double> vec_t(kNOut, 0.0);
  for (int i_sample = 0; i_sample < kNOut; ++i_sample) vec_t[i_sample] = i_sample * (TierRawMean::kRawDt * kOutStride);

  TFile file_out(output_file, "CREATE");
  if (file_out.IsZombie()) {
    throw std::runtime_error(std::string("build_exp_matrix_AIinit: cannot create ") + output_file);
  }
  file_out.cd();

  // 树名与分支名沿用既有 I/O 约定：matrix_tree, t, sigx_conv, sigy_conv, templateZ 等。
  TTree t_matrix("matrix_tree", "Experiment 5-layer mean response matrix from 0.5 ns raw simulation");
  std::vector<double> vec_sigx_conv, vec_sigy_conv;
  double template_z = 0.0;
  Long64_t selected_entries = 0;
  Long64_t total_ne = 0;
  double mean_gain = 0.0;
  t_matrix.Branch("t", &vec_t);
  t_matrix.Branch("sigx_conv", &vec_sigx_conv);
  t_matrix.Branch("sigy_conv", &vec_sigy_conv);
  t_matrix.Branch("templateZ", &template_z);
  t_matrix.Branch("selected_entries", &selected_entries);
  t_matrix.Branch("total_ne", &total_ne);
  t_matrix.Branch("mean_gain", &mean_gain);

  for (int i_tier = 0; i_tier < n_tiers; ++i_tier) {
    const auto& mean = vec_tiers[i_tier];
    vec_sigx_conv = shape_and_downsample(mean.vec_mean_x_, tau);
    vec_sigy_conv = shape_and_downsample(mean.vec_mean_y_, tau);
    template_z = mean.template_z_;
    selected_entries = mean.selected_entries_;
    total_ne = mean.total_ne_;
    mean_gain = static_cast<double>(total_ne) / static_cast<double>(selected_entries);
    t_matrix.Fill();
    std::cout << "[build_exp_matrix_AIinit] tier " << i_tier << ": z=" << template_z
              << " mm, entries=" << selected_entries << ", mean_ne=" << mean_gain << '\n';
  }

  file_out.cd();
  t_matrix.Write();
  TNamed("source_input", input_path).Write();
  TNamed("source_mode", is_regional_template ? "regional_raw_current_sum" : "raw_shards_full_strip_sum").Write();
  TNamed("shaper_function", "analysis/common/StripCurrentShape_AIinit.C::ShapeStripCurrent").Write();
  TParameter<double>("shaper_tau_ns", tau).Write();
  TParameter<int>("n_tiers", n_tiers).Write();
  if (!is_regional_template) TParameter<int>("n_parts", n_parts).Write();
  file_out.Close();
  std::cout << "[build_exp_matrix_AIinit] wrote " << output_file << std::endl;
}
