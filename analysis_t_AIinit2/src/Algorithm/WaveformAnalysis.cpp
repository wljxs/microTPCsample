#include "WaveformAnalysis.h"
#include "BadStripMask.h"
#include "AnalysisUtils.h"
#include "DataModel.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>

// ========== APV25 单条波形特征提取 ==========
bool AnalyzeWaveformFeatures(
    const std::vector<double>& waveform,
    double noiseTh,
    double t0_ns,
    StripHitDeconv* sh,
    double sampleInterval,
    double* peakTime_ns,
    int maxFwhmSamples,
    int maxRiseSamples)
{
  const size_t nSamples = waveform.size();
  if (nSamples == 0) return false;

  // 1. 复制波形
  std::vector<double> smooth(nSamples, 0.0);
  for (size_t j = 0; j < nSamples; ++j) {
    smooth[j] = waveform[j];
  }

  // 2. 找峰值
  double peakAmpD = -1.0;
  int peakIdx = -1;
  for (size_t j = 0; j < nSamples; ++j) {
    if (smooth[j] > peakAmpD) {
      peakAmpD = smooth[j];
      peakIdx = static_cast<int>(j);
    }
  }
  // 3. 阈值与边界检查（放宽 peakIdx 上限以兼容 250 V 慢漂移晚到达层，仍排除末尾噪声爬坡）
  if (peakAmpD < noiseTh) return false;
  const int maxPeakIdx = std::max(14, static_cast<int>(nSamples) - 5);
  if (peakIdx <= 0 || peakIdx >= static_cast<int>(nSamples) - 1 || peakIdx > maxPeakIdx) return false;

  // 4. 达峰时间（可选输出）
  if (peakTime_ns) *peakTime_ns = peakIdx * sampleInterval;

  // 5. 半高宽 (FWHM)
  const double baseline = 0.0;
  const double halfHeight = (peakAmpD - baseline) * 0.5;
  int leftIdx = static_cast<int>(nSamples), rightIdx = -1;
  for (int j = peakIdx; j >= 0; --j) {
    if ((smooth[j] - baseline) < halfHeight) { leftIdx = j; break; }
  }
  for (size_t j = peakIdx; j < nSamples; ++j) {
    if ((smooth[j] - baseline) < halfHeight) { rightIdx = static_cast<int>(j); break; }
  }
  if (leftIdx >= rightIdx || leftIdx < 0 || rightIdx < 0 ||
      (maxFwhmSamples > 0 && (rightIdx - leftIdx) > maxFwhmSamples)) return false;

  // 6. 上升时间 (10% → 90%)
  double risetimeindex1 = static_cast<double>(nSamples), risetimeindex2 = 0;
  for (int j = peakIdx; j >= 0; --j) {
    if ((smooth[j] - baseline) < (peakAmpD - baseline) * 0.1) {
      risetimeindex1 = j; break;
    }
  }
  for (int j = peakIdx; j >= 0; --j) {
    if ((smooth[j] - baseline) < (peakAmpD - baseline) * 0.9) {
      risetimeindex2 = j; break;
    }
  }
  if (risetimeindex1 > risetimeindex2 ||
      (maxRiseSamples > 0 && (risetimeindex2 - risetimeindex1) > maxRiseSamples)) return false;

  // 7. 过阈时间 (50% 前沿穿越 + 线性插值)
  const double targetY = baseline + (peakAmpD - baseline) * 0.5;
  int crossingIdx = -1;
  for (int j = 1; j <= peakIdx; ++j) {
    if (smooth[j - 1] < targetY && smooth[j] >= targetY) {
      crossingIdx = j; break;
    }
  }
  if (crossingIdx == -1) return false;

  const double frac = (targetY - smooth[crossingIdx - 1])
          / (smooth[crossingIdx] - smooth[crossingIdx - 1])
          + (crossingIdx - 1);

  // 8. 积分电荷
  double integralCharge = 0.0;
  for (size_t j = 0; j < nSamples; ++j) {
    integralCharge += smooth[j] - baseline;
  }
  // 9. 填充结果（时间单位：ns，采样间隔 25ns）
  sh->amp               = peakAmpD;
  sh->peakTime          = peakIdx;
  sh->Integral          = integralCharge;
  sh->FwHM              = (rightIdx - leftIdx) * sampleInterval;
  sh->riseTime          = (risetimeindex2 - risetimeindex1) * sampleInterval;
  sh->overthresholdTime = frac * sampleInterval;
  sh->t0                = t0_ns;

  return true;
}

bool IsClusterDeconvCandidate(const ClusterDeconv& cluster,
                              const DeconvCuts& cuts) {
  // 1. type 必须能索引 X/Y 两套 cut；2. 至少两条，单条不用于 micro-TPC。
  // 3. 总电荷、最大幅值和有电荷层数通过物理质量 cut。
  // 4. n_tier、z、位置和电荷数组必须彼此一致，防止读取旧文件时越界。
  // isBad 不在这里判断：分析端还要检查最近候选是否恰好经过坏道。
  return cluster.type >= 0 && cluster.type < 2 && cluster.size > 1 &&
         cluster.energy > cuts.clusterMinEnergy[cluster.type] &&
         cluster.maxAmp > cuts.clusterMinMaxAmp &&
         cluster.tier_hascharge >= cuts.clusterMinTierCharge &&
         cluster.n_tier > 0 &&
         cluster.z_vec.size() == static_cast<size_t>(cluster.n_tier) &&
         cluster.pos.size() == static_cast<size_t>(cluster.n_tier) &&
         cluster.chargetier.size() == static_cast<size_t>(cluster.n_tier);
}

// ========== 反卷积条聚类（将相邻 StripHitDeconv 合并为 ClusterDeconv）==========
void ClusterStripHits(
    const std::vector<StripHitDeconv>& stripHits,
    const BadStripMask* badStripMask,
    const DeconvCuts& cuts,
    int eventID,
    int type,
    int& hasCluster,
    std::vector<ClusterDeconv>& outClusters)
{
  if (stripHits.empty()) return;

  if (cuts.n_tier <= 0) {
    std::cout << "Warning: Invalid tier count in event "
              << eventID << std::endl;
    return;
  }
  std::vector<double> tierZ = cuts.z_vec;
  if (tierZ.size() != static_cast<size_t>(cuts.n_tier)) {
    std::cout << "Warning: Invalid tier z positions in event "
              << eventID << std::endl;
    return;
  }

  // ---- 辅助 lambda：计算每层位置和 cluster 质量 ----
  auto FinalizeCluster = [&](ClusterDeconv& cluster) -> bool {
    cluster.tier_hascharge = 0;

    for (int k = 0; k < cuts.n_tier; k++) {
      if (cluster.chargetier[k] == 0) {
        cluster.pos[k] = std::numeric_limits<double>::infinity();
        continue;
      }
      cluster.pos[k] /= cluster.chargetier[k];
      if (!std::isfinite(cluster.pos[k])) {
        std::cout << "liu:" << cluster.pos[k] << "," << cluster.chargetier[k] << std::endl;
      }
      cluster.tier_hascharge++;
    }

    if (cluster.tier_hascharge == 0) {
      std::cout << "Warning: Cluster has no charge tiers in event " << eventID << std::endl;
      return false;
    }
    if (cluster.energy == 0) {
      std::cout << "Warning: Cluster energy is zero in event " << eventID << std::endl;
      cluster.chargeposition = 0.0;
    } else {
      cluster.chargeposition /= cluster.energy;
    }

    if (IsClusterDeconvCandidate(cluster, cuts) && !cluster.isBad) {
      cluster.isValid = true;
      hasCluster++;
    }
    outClusters.push_back(cluster);
    return true;
  };

  // ---- 初始化第一个 cluster ----
  ClusterDeconv cluster;
  cluster.event = eventID;
  cluster.isValid = false;
  cluster.n_tier = cuts.n_tier;
  cluster.z_vec = tierZ;
  cluster.isBad = stripHits[0].isBad;
  cluster.chargeposition = 0.0;
  cluster.chargetier.resize(cuts.n_tier);
  cluster.pos.resize(cuts.n_tier);
  cluster.type = type;
  for (int k = 0; k < cuts.n_tier; ++k) {
    cluster.pos[k] = stripHits[0].ID * stripHits[0].chargetier[k];
    cluster.chargetier[k] = stripHits[0].chargetier[k];
  }
  cluster.energy = stripHits[0].amp;
  cluster.maxAmp = stripHits[0].amp;
  cluster.chargeposition = stripHits[0].ID * stripHits[0].amp;
  cluster.stripHitIndices.push_back(0);
  cluster.stripIDs.push_back(stripHits[0].ID);
  cluster.size = 1;

  // ---- 遍历剩余条 ----
  for (size_t m = 1; m < stripHits.size(); m++) {
    bool shouldMerge = (stripHits[m].ID <= stripHits[m - 1].ID + 2);
    bool bridgedByBad = false;
    if (shouldMerge) {
      // 间距为 2 时，同步检查中间跨过的那 1 条是否为坏道
      for (int stripid = stripHits[m - 1].ID + 1; stripid < stripHits[m].ID; stripid++) {
        if (badStripMask && badStripMask->IsBad(cluster.type, stripid)) {
          bridgedByBad = true;
          break;
        }
      }
    } else {
      // 间隙不连续，检查是否因为中间全是坏道导致
      shouldMerge = true;
      for (int stripid = stripHits[m - 1].ID + 1; stripid < stripHits[m].ID; stripid++) {
        if (!(badStripMask && badStripMask->IsBad(cluster.type, stripid))) {
          shouldMerge = false;  // 间隙中有好道，不能合并
          break;
        }
      }
      if (shouldMerge) {
        bridgedByBad = true;  // 间隙全是坏道，跨过合并，标记为坏cluster
      }
    }

    if (shouldMerge) {
      // 仅在确实合并到当前 cluster 时才传递坏道标志，避免污染上一个无关的好 cluster
      if (stripHits[m].isBad || bridgedByBad) {
        cluster.isBad = true;
      }
      // 合并到当前 cluster
      cluster.stripHitIndices.push_back(static_cast<int>(m));
      cluster.stripIDs.push_back(stripHits[m].ID);
      for (int k = 0; k < cuts.n_tier; ++k) {
        cluster.pos[k] += stripHits[m].ID * stripHits[m].chargetier[k];
        cluster.chargetier[k] += stripHits[m].chargetier[k];
      }
      cluster.energy += stripHits[m].amp;
      cluster.chargeposition += stripHits[m].ID * stripHits[m].amp;
      if (stripHits[m].amp > cluster.maxAmp)
        cluster.maxAmp = stripHits[m].amp;
      cluster.size++;
    } else {
      // 当前 cluster 结束，处理并保存
      FinalizeCluster(cluster);

      // 开始新的 cluster
      cluster.stripHitIndices.clear();
      cluster.stripIDs.clear();
      cluster.isValid = false;
      cluster.event = eventID;
      cluster.n_tier = cuts.n_tier;
      cluster.z_vec = tierZ;
      cluster.isBad = stripHits[m].isBad;
      cluster.chargeposition = 0.0;
      cluster.type = type;
      for (int k = 0; k < cuts.n_tier; ++k) {
        cluster.pos[k] = stripHits[m].ID * stripHits[m].chargetier[k];
        cluster.chargetier[k] = stripHits[m].chargetier[k];
      }
      cluster.chargeposition = stripHits[m].ID * stripHits[m].amp;
      cluster.energy = stripHits[m].amp;
      cluster.maxAmp = stripHits[m].amp;
      cluster.stripHitIndices.push_back(static_cast<int>(m));
      cluster.stripIDs.push_back(stripHits[m].ID);
      cluster.size = 1;
    }
  }

  // ---- 最后一个 cluster ----
  FinalizeCluster(cluster);
}

std::vector<double> FitWaveform(Eigen::MatrixXd& A,StripHitDeconv& sh){
  Eigen::VectorXd b(A.cols());
  for(int i = 0;i<A.cols();i++){
    b(i) = sh.chargetier[i];
  }
  Eigen::VectorXd x = A * b;
  std::vector<double> result(x.data(), x.data() + x.size());
  return result;
}
