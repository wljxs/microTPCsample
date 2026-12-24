#include "waveform/waveform_AIinit.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

bool AnalyzeWaveformFeatures(const std::vector<double>& waveform, double noise_th, double t0_ns, StripHitDeconv* sh,
                             double sample_interval, double* peak_time_ns, int max_fwhm_samples, int max_rise_samples) {
  const size_t n_samples = waveform.size();
  if (n_samples == 0) return false;

  // 1. 找峰值与达峰下标
  double peak_amp = -1.0;
  int peak_idx = -1;
  for (size_t i_t = 0; i_t < n_samples; ++i_t) {
    if (waveform[i_t] > peak_amp) {
      peak_amp = waveform[i_t];
      peak_idx = static_cast<int>(i_t);
    }
  }

  // 2. 阈值与边界检查（放宽上限以兼容 250 V 慢漂移，仍排除末尾噪声爬坡）
  if (peak_amp < noise_th) return false;
  const int max_peak_idx = std::max(14, static_cast<int>(n_samples) - 5);
  if (peak_idx <= 0 || peak_idx >= static_cast<int>(n_samples) - 1 || peak_idx > max_peak_idx) return false;

  if (peak_time_ns) *peak_time_ns = peak_idx * sample_interval;

  // 3. 半高宽（FWHM，基线视为已扣除为 0）
  const double half_height = peak_amp * 0.5;
  int left_idx = static_cast<int>(n_samples);
  int right_idx = -1;
  for (int i_t = peak_idx; i_t >= 0; --i_t) {
    if (waveform[i_t] < half_height) {
      left_idx = i_t;
      break;
    }
  }
  for (size_t i_t = peak_idx; i_t < n_samples; ++i_t) {
    if (waveform[i_t] < half_height) {
      right_idx = static_cast<int>(i_t);
      break;
    }
  }
  if (left_idx >= right_idx || left_idx < 0 || right_idx < 0 ||
      (max_fwhm_samples > 0 && (right_idx - left_idx) > max_fwhm_samples)) {
    return false;
  }

  // 4. 10%-90% 上升时间
  double rise_idx_10 = static_cast<double>(n_samples);
  double rise_idx_90 = 0.0;
  for (int i_t = peak_idx; i_t >= 0; --i_t) {
    if (waveform[i_t] < peak_amp * 0.1) {
      rise_idx_10 = i_t;
      break;
    }
  }
  for (int i_t = peak_idx; i_t >= 0; --i_t) {
    if (waveform[i_t] < peak_amp * 0.9) {
      rise_idx_90 = i_t;
      break;
    }
  }
  if (rise_idx_10 > rise_idx_90 || (max_rise_samples > 0 && (rise_idx_90 - rise_idx_10) > max_rise_samples)) {
    return false;
  }

  // 5. 50% 前沿过阈时间（线性插值）
  int crossing_idx = -1;
  for (int i_t = 1; i_t <= peak_idx; ++i_t) {
    if (waveform[i_t - 1] < half_height && waveform[i_t] >= half_height) {
      crossing_idx = i_t;
      break;
    }
  }
  if (crossing_idx == -1) return false;
  const double frac =
      (half_height - waveform[crossing_idx - 1]) / (waveform[crossing_idx] - waveform[crossing_idx - 1]) +
      (crossing_idx - 1);

  // 6. 积分并填回 StripHitDeconv
  double integral = 0.0;
  for (size_t i_t = 0; i_t < n_samples; ++i_t) integral += waveform[i_t];

  sh->amp = peak_amp;
  sh->peakTime = peak_idx;
  sh->Integral = static_cast<int>(integral);
  sh->FwHM = (right_idx - left_idx) * sample_interval;
  sh->riseTime = (rise_idx_90 - rise_idx_10) * sample_interval;
  sh->overthresholdTime = frac * sample_interval;
  sh->t0 = t0_ns;
  return true;
}

bool IsClusterDeconvCandidate(const ClusterDeconv& cluster, const DeconvCuts& cuts) {
  return cluster.type >= 0 && cluster.type < 2 && cluster.size > 1 &&
         cluster.energy > cuts.clusterMinEnergy[cluster.type] && cluster.maxAmp > cuts.clusterMinMaxAmp &&
         (cuts.clusterMaxMaxAmp <= 0 || cluster.maxAmp < cuts.clusterMaxMaxAmp) &&
         cluster.tier_hascharge >= cuts.clusterMinTierCharge && cluster.n_tier > 0 &&
         cluster.z_vec.size() == static_cast<size_t>(cluster.n_tier) &&
         cluster.pos.size() == static_cast<size_t>(cluster.n_tier) &&
         cluster.chargetier.size() == static_cast<size_t>(cluster.n_tier);
}

void ClusterStripHits(const std::vector<StripHitDeconv>& strip_hits, const BadStripMask* bad_mask,
                      const DeconvCuts& cuts, int event_id, int type, int& valid_cluster_count,
                      std::vector<ClusterDeconv>& out_clusters) {
  if (strip_hits.empty()) return;
  if (cuts.n_tier <= 0 || cuts.z_vec.size() != static_cast<size_t>(cuts.n_tier)) return;

  auto init_cluster = [&](size_t idx) {
    ClusterDeconv c;
    c.event = event_id;
    c.type = type;
    c.n_tier = cuts.n_tier;
    c.z_vec = cuts.z_vec;
    c.isBad = strip_hits[idx].isBad;
    c.isValid = false;
    c.chargetier.resize(cuts.n_tier);
    c.pos.resize(cuts.n_tier);
    for (int l = 0; l < cuts.n_tier; ++l) {
      c.pos[l] = strip_hits[idx].ID * strip_hits[idx].chargetier[l];
      c.chargetier[l] = strip_hits[idx].chargetier[l];
    }
    c.energy = strip_hits[idx].amp;
    c.maxAmp = strip_hits[idx].amp;
    c.chargeposition = strip_hits[idx].ID * strip_hits[idx].amp;
    c.stripHitIndices.push_back(static_cast<int>(idx));
    c.stripIDs.push_back(strip_hits[idx].ID);
    c.size = 1;
    return c;
  };

  auto finalize_cluster = [&](ClusterDeconv& c) {
    c.tier_hascharge = 0;
    for (int l = 0; l < cuts.n_tier; ++l) {
      if (c.chargetier[l] == 0.) {
        c.pos[l] = std::numeric_limits<double>::infinity();
        continue;
      }
      c.pos[l] /= c.chargetier[l];
      ++c.tier_hascharge;
    }
    if (c.tier_hascharge == 0) return;
    c.chargeposition = (c.energy == 0.) ? 0. : (c.chargeposition / c.energy);
    if (IsClusterDeconvCandidate(c, cuts) && !c.isBad) {
      c.isValid = true;
      ++valid_cluster_count;
    }
    out_clusters.push_back(std::move(c));
  };

  ClusterDeconv cluster = init_cluster(0);
  for (size_t i_s = 1; i_s < strip_hits.size(); ++i_s) {
    bool should_merge = (strip_hits[i_s].ID <= strip_hits[i_s - 1].ID + 2);
    bool bridged_by_bad = false;
    if (should_merge) {
      for (int sid = strip_hits[i_s - 1].ID + 1; sid < strip_hits[i_s].ID; ++sid) {
        if (bad_mask && bad_mask->IsBad(type, sid)) {
          bridged_by_bad = true;
          break;
        }
      }
    } else {
      should_merge = true;
      for (int sid = strip_hits[i_s - 1].ID + 1; sid < strip_hits[i_s].ID; ++sid) {
        if (!(bad_mask && bad_mask->IsBad(type, sid))) {
          should_merge = false;
          break;
        }
      }
      if (should_merge) bridged_by_bad = true;
    }

    if (should_merge) {
      if (strip_hits[i_s].isBad || bridged_by_bad) cluster.isBad = true;
      cluster.stripHitIndices.push_back(static_cast<int>(i_s));
      cluster.stripIDs.push_back(strip_hits[i_s].ID);
      for (int l = 0; l < cuts.n_tier; ++l) {
        cluster.pos[l] += strip_hits[i_s].ID * strip_hits[i_s].chargetier[l];
        cluster.chargetier[l] += strip_hits[i_s].chargetier[l];
      }
      cluster.energy += strip_hits[i_s].amp;
      cluster.chargeposition += strip_hits[i_s].ID * strip_hits[i_s].amp;
      if (strip_hits[i_s].amp > cluster.maxAmp) cluster.maxAmp = strip_hits[i_s].amp;
      ++cluster.size;
    } else {
      finalize_cluster(cluster);
      cluster = init_cluster(i_s);
    }
  }
  finalize_cluster(cluster);
}
