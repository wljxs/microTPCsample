#pragma once

#include "Algorithm/Deconvolution/DeconvCuts.h"
#include "Event/DataModel.h"

#include <Eigen/Dense>
#include <memory>
#include <vector>

class Detector;

namespace DeconvAlignment {

struct SelectedCluster {
  int event = 0;
  int dutID = 0;
  double selectionResidual = 0.;
  Track referenceTrack;
  ClusterDeconv cluster;
  ClusterResidual residual;
};

enum class AlignmentPass { CoarseOnly, FineOnly };

using TierMask = std::vector<std::vector<unsigned char>>;

struct AlignmentOptions {
  double refineNSigma = 5.;
  int maxIterations = 10;
  double positionTolerance = 0.001;   // mm
  double zTolerance = 0.005;          // mm
  double rotationTolerance = 1.e-5;   // rad
  double covarianceTolerance = 1.e-3;
  double chi2Tolerance = 1.e-4;
  double minimizerTolerance = 0.001;  // Minuit2 EDM tolerance
  double zRange = 20.;                // mm around initial geometry
  bool fitZ = true;
};

// 将外部 Tracker 径迹投影到 DUT 局域坐标系，得到 type=0(X)/1(Y) 的斜率与截距。
void ReferenceLine(const Detector& detector, const Track& track, int type,
                   double& k, double& b);

// 按当前 DUT 几何更新选中 cluster 的各层局域位置与残差 [mm]。
void UpdateClusterResidual(SelectedCluster& selected,
                           const Detector& detector,
                           const DeconvCuts& cuts);

// 用全样本逐层高斯核心拟合生成固定 n-sigma 层点 mask。
TierMask BuildAlignmentTierMask(
    const std::vector<SelectedCluster>& clusters,
    const std::shared_ptr<Detector>& detector,
    int nTier,
    double refineNSigma);

// 提取指定方向上通过 mask 的完整层残差样本，并计算样本均值与无偏样本协方差。
bool ComputeCompleteTierStats(
    const std::vector<SelectedCluster>& clusters,
    int dutID,
    const TierMask& mask,
    int nTier,
    int type,
    std::vector<Eigen::VectorXd>& samplesOut,
    Eigen::VectorXd& meanOut,
    Eigen::MatrixXd& covarianceOut);

// 执行 DUT 三参数粗对齐（CoarseOnly）或完整协方差迭代精对齐（FineOnly）。
bool RunDetectorAlignment(std::vector<SelectedCluster>& clusters,
                          const std::shared_ptr<Detector>& detector,
                          const DeconvCuts& cuts,
                          AlignmentPass pass,
                          const AlignmentOptions& options);

}  // namespace DeconvAlignment
