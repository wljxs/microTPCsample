#pragma once

#include "mask/bad_strip_mask_AIinit.h"
#include "io/exp_config_AIinit.h"
#include "model/data_model_AIinit.h"

#include <vector>

// 提取 APV25 单条波形特征（峰值、FWHM、10%-90% 上升时间、50% 前沿过阈时刻与积分）。
bool AnalyzeWaveformFeatures(const std::vector<double>& waveform,
                             double noise_th,
                             double t0_ns,
                             StripHitDeconv* sh,
                             double sample_interval = 25.0,
                             double* peak_time_ns = nullptr,
                             int max_fwhm_samples = 13,
                             int max_rise_samples = 7);

inline bool AnalyzeWaveformFeatures(const std::vector<short>& waveform,
                                    double noise_th,
                                    double t0_ns,
                                    StripHitDeconv* sh,
                                    double sample_interval = 25.0,
                                    double* peak_time_ns = nullptr,
                                    int max_fwhm_samples = 13,
                                    int max_rise_samples = 7) {
  const std::vector<double> wf_double(waveform.begin(), waveform.end());
  return AnalyzeWaveformFeatures(wf_double, noise_th, t0_ns, sh, sample_interval, peak_time_ns, max_fwhm_samples,
                                 max_rise_samples);
}

// 判断反卷积 cluster 是否通过质量筛选（不检查 isBad，留给对齐/选簇阶段判断）。
bool IsClusterDeconvCandidate(const ClusterDeconv& cluster, const DeconvCuts& cuts);

// 将按 stripID 升序排列的反卷积条命中聚合成 ClusterDeconv（含坏道跨接判断）。
void ClusterStripHits(const std::vector<StripHitDeconv>& strip_hits,
                      const BadStripMask* bad_mask,
                      const DeconvCuts& cuts,
                      int event_id,
                      int type,
                      int& valid_cluster_count,
                      std::vector<ClusterDeconv>& out_clusters);
