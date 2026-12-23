// 从 0.5 ns 单电子模拟分片（tierL/partPP/tierL.root）读取并统计单层全条原始电流均值。
// 实验响应矩阵构建（analysis/exp/macro/build_exp_matrix_AIinit.C）与
// shaper 拟合（analysis/exp/macro/fit_shaper_adc1400_n1_AIinit.C）共用。
//
// 筛选约定：
//   - ne > 0；
//   - t 与所选轴 sigx0..4 / sigy0..4 长度均为 1400、全有限、时间轴一致；
//   - 每事例全条求和（不除 ne），按有效事例等权平均，保持原始极性（X 正、Y 负）。
#ifndef TIER_RAW_MEAN_AIINIT_C
#define TIER_RAW_MEAN_AIINIT_C

#include <TFile.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "TemplateLayerEdges_AIinit.C"

namespace TierRawMean {

constexpr int kRawPoints = 1400;
constexpr double kRawDt = 0.5;
constexpr int kStripsPerAxis = 5;

struct Result {
  double template_z_ = 0.0;
  Long64_t total_entries_ = 0;
  Long64_t selected_entries_ = 0;
  Long64_t total_ne_ = 0;
  double mean_gain_ = 0.0;
  std::array<double, kRawPoints> vec_mean_x_{};
  std::array<double, kRawPoints> vec_mean_y_{};
};

inline Result LoadTierRawMean(const std::string& sim_dir,
                              int i_tier,
                              int n_parts,
                              bool use_x = true,
                              bool use_y = true) {
  if (!use_x && !use_y) {
    throw std::invalid_argument("TierRawMean::LoadTierRawMean: at least one axis must be enabled");
  }
  Result res;
  bool has_z = false;
  bool has_t_ref = false;
  std::array<double, kRawPoints> vec_t_ref{};
  std::array<double, kRawPoints> vec_sum_x{};
  std::array<double, kRawPoints> vec_sum_y{};

  for (int i_part = 0; i_part < n_parts; ++i_part) {
    const TString sub_path = TString::Format("tier%d/part%02d/tier%d.root", i_tier, i_part, i_tier);
    const TString path = TString::Format("%s/%s", sim_dir.c_str(), sub_path.Data());

    TFile file_in(path.Data(), "READ");
    if (file_in.IsZombie()) {
      throw std::runtime_error(std::string("TierRawMean: cannot open ") + path.Data());
    }

    TParameter<double>* param_z = file_in.Get<TParameter<double>>("templateZ");
    if (param_z && std::isfinite(param_z->GetVal())) {
      const double template_z = param_z->GetVal();
      if (!has_z) {
        res.template_z_ = template_z;
        has_z = true;
      } else if (std::fabs(res.template_z_ - template_z) > 1e-9) {
        throw std::runtime_error(std::string("TierRawMean: inconsistent templateZ in ") +
                                 path.Data());
      }
    } else {
      TTree* t_meta = file_in.Get<TTree>("simulation_metadata");
      if (t_meta) {
        std::vector<double>* vec_tier_center = nullptr;
        if (t_meta->SetBranchAddress("tierCenter", &vec_tier_center) >= 0 &&
            t_meta->GetEntry(0) > 0 && vec_tier_center &&
            static_cast<int>(vec_tier_center->size()) > i_tier) {
          const double template_z = (*vec_tier_center)[i_tier];
          if (!has_z) {
            res.template_z_ = template_z;
            has_z = true;
          } else if (std::fabs(res.template_z_ - template_z) > 1e-9) {
            throw std::runtime_error(std::string("TierRawMean: inconsistent tierCenter in ") +
                                     path.Data());
          }
        }
        t_meta->ResetBranchAddresses();
      }
    }

    TTree* t_in = file_in.Get<TTree>("tree");
    if (!t_in) {
      throw std::runtime_error(std::string("TierRawMean: missing tree in ") + path.Data());
    }
    if (!t_in->GetBranch("ne") || !t_in->GetBranch("t")) {
      throw std::runtime_error(std::string("TierRawMean: missing ne/t branch in ") + path.Data());
    }

    Int_t ne = 0;
    std::vector<double>* vec_t = nullptr;
    std::array<std::vector<float>*, kStripsPerAxis> vec_sx{};
    std::array<std::vector<float>*, kStripsPerAxis> vec_sy{};

    t_in->SetBranchStatus("*", 0);
    t_in->SetBranchStatus("ne", 1);
    t_in->SetBranchStatus("t", 1);
    t_in->SetBranchAddress("ne", &ne);
    t_in->SetBranchAddress("t", &vec_t);
    for (int i_strip = 0; i_strip < kStripsPerAxis; ++i_strip) {
      if (use_x) {
        const TString branch_x = TString::Format("sigx%d", i_strip);
        if (!t_in->GetBranch(branch_x.Data())) {
          throw std::runtime_error(std::string("TierRawMean: missing ") + branch_x.Data() + " in " +
                                   path.Data());
        }
        t_in->SetBranchStatus(branch_x.Data(), 1);
        t_in->SetBranchAddress(branch_x.Data(), &vec_sx[i_strip]);
      }
      if (use_y) {
        const TString branch_y = TString::Format("sigy%d", i_strip);
        if (!t_in->GetBranch(branch_y.Data())) {
          throw std::runtime_error(std::string("TierRawMean: missing ") + branch_y.Data() + " in " +
                                   path.Data());
        }
        t_in->SetBranchStatus(branch_y.Data(), 1);
        t_in->SetBranchAddress(branch_y.Data(), &vec_sy[i_strip]);
      }
    }

    const Long64_t n_entries = t_in->GetEntries();
    for (Long64_t i_evt = 0; i_evt < n_entries; ++i_evt) {
      if (t_in->GetEntry(i_evt) <= 0) continue;
      ++res.total_entries_;
      if (ne <= 0 || !vec_t || static_cast<int>(vec_t->size()) != kRawPoints) continue;

      bool is_ok = true;
      for (int i_strip = 0; i_strip < kStripsPerAxis; ++i_strip) {
        if ((use_x && (!vec_sx[i_strip] || static_cast<int>(vec_sx[i_strip]->size()) != kRawPoints)) ||
            (use_y && (!vec_sy[i_strip] || static_cast<int>(vec_sy[i_strip]->size()) != kRawPoints))) {
          is_ok = false;
          break;
        }
      }
      if (!is_ok) continue;

      for (int i_t = 0; i_t < kRawPoints; ++i_t) {
        if (!std::isfinite((*vec_t)[i_t])) {
          is_ok = false;
          break;
        }
      }
      if (!is_ok) continue;

      if (!has_t_ref) {
        for (int i_t = 0; i_t < kRawPoints; ++i_t) vec_t_ref[i_t] = (*vec_t)[i_t];
        has_t_ref = true;
      } else {
        for (int i_t = 0; i_t < kRawPoints; ++i_t) {
          if ((*vec_t)[i_t] != vec_t_ref[i_t]) {
            is_ok = false;
            break;
          }
        }
      }
      if (!is_ok) continue;

      std::array<double, kRawPoints> vec_evt_x{};
      std::array<double, kRawPoints> vec_evt_y{};
      for (int i_strip = 0; i_strip < kStripsPerAxis && is_ok; ++i_strip) {
        if (use_x) {
          const auto& wave_x = *vec_sx[i_strip];
          for (int i_t = 0; i_t < kRawPoints; ++i_t) {
            const double val_x = static_cast<double>(wave_x[i_t]);
            if (!std::isfinite(val_x)) {
              is_ok = false;
              break;
            }
            vec_evt_x[i_t] += val_x;
          }
        }
        if (use_y && is_ok) {
          const auto& wave_y = *vec_sy[i_strip];
          for (int i_t = 0; i_t < kRawPoints; ++i_t) {
            const double val_y = static_cast<double>(wave_y[i_t]);
            if (!std::isfinite(val_y)) {
              is_ok = false;
              break;
            }
            vec_evt_y[i_t] += val_y;
          }
        }
      }
      if (!is_ok) continue;

      if (use_x) {
        for (int i_t = 0; i_t < kRawPoints; ++i_t) vec_sum_x[i_t] += vec_evt_x[i_t];
      }
      if (use_y) {
        for (int i_t = 0; i_t < kRawPoints; ++i_t) vec_sum_y[i_t] += vec_evt_y[i_t];
      }
      ++res.selected_entries_;
      res.total_ne_ += static_cast<Long64_t>(ne);
    }
  }

  if (res.selected_entries_ <= 0) {
    throw std::runtime_error(
        TString::Format("TierRawMean: zero valid entries for tier %d", i_tier).Data());
  }
  if (!has_z) {
    const double* edges = TemplateLayerEdges_AIinit(i_tier);
    res.template_z_ = 0.5 * (edges[0] + edges[5]);
  }
  const double inv_n = 1.0 / static_cast<double>(res.selected_entries_);
  if (use_x) {
    for (int i_t = 0; i_t < kRawPoints; ++i_t) res.vec_mean_x_[i_t] = vec_sum_x[i_t] * inv_n;
  }
  if (use_y) {
    for (int i_t = 0; i_t < kRawPoints; ++i_t) res.vec_mean_y_[i_t] = vec_sum_y[i_t] * inv_n;
  }
  res.mean_gain_ = static_cast<double>(res.total_ne_) / static_cast<double>(res.selected_entries_);
  return res;
}

}  // namespace TierRawMean

#endif
