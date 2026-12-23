#pragma once

#include "DeconvCuts.h"
#include "../Event/DataModel.h"
#include "RootMatrixUtils.h"
#include <vector>

// 前向声明
class BadStripMask;

// ========== 全局物理参数（定义在 DeconvAnalysisScript.cpp）==========
extern int n_tier;
extern int voltage;
extern double thickness;
extern double z_ref_position;
extern double pitchwidth[2];

// ========== APV25 单条波形特征提取 ==========
// 提取: 半高宽(FWHM)、峰值(amp)、上升时间(riseTime)、过阈时间(overthresholdTime)、达峰时间(peakTime)
// 返回: true 如果波形有效（过阈且特征成功提取）, false 否则
bool AnalyzeWaveformFeatures(
    const std::vector<double>& waveform,
    double noiseTh,
    double t0_ns,
    StripHitDeconv* sh,
    double sampleInterval = 25.,
    double* peakTime_ns = nullptr);

// vector<short> 重载：内部转为 double 后调用主函数
inline bool AnalyzeWaveformFeatures(
    const std::vector<short>& waveform,
    double noiseTh,
    double t0_ns,
    StripHitDeconv* sh,
    double sampleInterval = 25.,
    double* peakTime_ns = nullptr)
{
    std::vector<double> wf(waveform.begin(), waveform.end());
    return AnalyzeWaveformFeatures(
        wf, noiseTh, t0_ns, sh, sampleInterval, peakTime_ns);
}

// ========== 反卷积条聚类（将相邻 StripHitDeconv 合并为 ClusterDeconv）==========
// 输入 stripHits 必须已按 ID 升序排列
// hasCluster 累加有效 cluster 数量，outClusters 追加聚类结果
void ClusterStripHits(
    const std::vector<StripHitDeconv>& stripHits,
    const BadStripMask* badStripMask,
    const DeconvCuts& cuts,
    int eventID,
    int type,
    int& hasCluster,
    std::vector<ClusterDeconv>& outClusters);

// 与 ClusterStripHits 生成端共用的候选 cluster 判据。这里不检查 isBad，
// 使分析端仍能识别“离参考径迹最近的是坏道 cluster”并拒绝该事件。
bool IsClusterDeconvCandidate(const ClusterDeconv& cluster,
                              const DeconvCuts& cuts);

std::vector<double> FitWaveform(TMatrixD& A,StripHitDeconv& sh);
