#pragma once

#include <TVector3.h>
#include <limits>
#include <vector>

// 原始读出条波形
struct RawData {
  int stripID = 0;         // 读出条编号（1..256）
  int type = 0;            // 方向：0=X, 1=Y
  std::vector<short> adc;  // 波形采样点 [ADC]
};

// Tracker 单条命中
struct StripHit {
  int ID = 0;
  int type = 0;
  int rawIndices = 0;
  double amp = 0.;
  double charge = 0.;
  int peakTime = 0;
  double time = 0.;
  double riseTime = 0.;
  double width = 0.;
  int baseline = 0;
  double timeError = 0.;
  bool isSaturated = false;
  bool isValid = false;
  bool isBadChannel = false;
};

// Tracker 单方向簇
struct Cluster {
  int type = 0;
  std::vector<int> stripHitIndices;
  int size = 0;
  int range = 0;
  double charge = 0.;
  double maxAmp = 0.;
  double time = 0.;
  double centroid = 0.;
  double pos = 0.;
  bool isBad = false;
};

using GlobalHit = TVector3;

struct LocalHit {
  TVector3 localPos;
  std::vector<int> clusterIndices;
  bool isValid = true;
};

// 全局参考直线径迹：x(z) = bx + kx*z, y(z) = by + ky*z [mm]
struct Track {
  double kx = 0.;
  double ky = 0.;
  double bx = 0.;
  double by = 0.;
  double chi2 = 0.;
};

// 反卷积逐条结果
struct StripHitDeconv {
  int ID = 0;
  int type = 0;
  int rawIndices = 0;
  bool isBad = false;
  std::vector<double> chargetier;
  double FwHM = 0.;
  double riseTime = 0.;
  int peakTime = 0;
  int Integral = 0;
  double amp = 0.;
  double overthresholdTime = 0.;
  double rnorm = 0.;
  double rnorm_no = 0.;
  double chi2 = 0.;
  double t0 = 0.;
  double scale = 0.;
  double r2 = 0.;
};

// micro-TPC 单方向直线径迹拟合结果
struct ClusterTrack {
  int nLayers = 0;
  int ndf = 0;
  double k = 0.;
  double b = 0.;  // mm
  double chi2 = 0.;
  double chi2_re = std::numeric_limits<double>::infinity();
  double microTPCposition = 0.;  // 参考 z 处位置 [mm]
  bool isValid = false;
};

// 反卷积簇及逐层电荷/重心/拟合径迹
struct ClusterDeconv {
  int event = 0;
  int type = 0;  // 0=X, 1=Y
  int size = 0;
  int n_tier = 0;
  int tier_hascharge = 0;
  double energy = 0.;
  double maxAmp = 0.;
  double chargeposition = 0.;
  std::vector<int> stripHitIndices;
  std::vector<int> stripIDs;
  std::vector<double> z_vec;       // 每层中心 z [mm]
  std::vector<double> chargetier;  // 每层电荷
  std::vector<double> pos;         // 每层重心 [strip]
  ClusterTrack track;
  bool isValid = false;
  bool isBad = false;
};

// 每层位置与残差（用于对齐、协方差估计与径迹拟合）
struct ClusterResidual {
  int event = 0;
  int type = 0;
  int n_tier = 0;
  double trueK = 0.;
  double trueB = 0.;               // mm
  std::vector<double> z_vec;       // mm
  std::vector<double> position;    // mm
  std::vector<double> residual;    // 重建 - 真值 [mm]
};
