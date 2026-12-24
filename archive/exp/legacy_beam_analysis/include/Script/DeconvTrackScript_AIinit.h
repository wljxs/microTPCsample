#pragma once

#include <Eigen/Dense>
#include <string>
#include <vector>

#include "Algorithm/Deconvolution/DeconvAlignment_AIinit.h"
#include "Script/Base/IScript.h"

class TFile;

// 对齐后逐层协方差标定、micro-TPC 径迹拟合与残差统计入口：
// 读取 DeconvAligned_t0.root（对齐后的 cluster 与几何）和 DeConvInfo.root，输出 DeconvAnalysis_t0.root。
class DeconvTrackScript_AIinit : public IScript {
 public:
  DeconvTrackScript_AIinit() = default;
  ~DeconvTrackScript_AIinit() override = default;

  std::string GetName() const override { return "DeconvTrackScript_AIinit"; }
  std::string GetDescription() const override {
    return "Tier covariance estimation, micro-TPC track fit, and residual summary";
  }

  void LoadConfig(const json& config) override { m_scriptConfig = config; }
  bool Validate() const override;
  void Print() const override;
  bool Execute() override;

 private:
  struct TierCovarianceResult {
    bool valid = false;
    Eigen::VectorXd bias[2];
    Eigen::MatrixXd covariance[2];
    Eigen::MatrixXd meanRemovedCovariance[2];
    Eigen::MatrixXd lineRemovedCovariance[2];
    Eigen::MatrixXi pairCount[2];
    int count[2]{};
  };

  static TierCovarianceResult EstimateTierCovariance(
      const std::vector<DeconvAlignment::SelectedCluster>& selectedClusters,
      const DeconvAlignment::TierMask& refinedTierMask, int nTier, const std::vector<double>& tierZ);
  static bool WriteAnalysisResults(const std::string& analysisFile, TFile& alignedInput, TFile& deconvInput,
                                   std::vector<DeconvAlignment::SelectedCluster>& selectedClusters,
                                   const DeconvAlignment::TierMask& refinedTierMask, const TierCovarianceResult& cov,
                                   const DeconvCuts& cuts, int nTier, bool useCovFit);

  json m_scriptConfig = json::object();
};
