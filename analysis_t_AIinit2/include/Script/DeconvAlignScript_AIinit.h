#pragma once

#include "Algorithm/Deconvolution/DeconvAlignment_AIinit.h"
#include "Algorithm/Deconvolution/DeconvCuts.h"
#include "Script/Base/IScript.h"

#include <string>

// DUT 对齐、逐层位置协方差标定与径迹拟合入口：
// 读取 DeConvInfo.root，依次执行粗对齐、选簇、协方差迭代精对齐、最终偏差与协方差估计、
// ClusterTrack 拟合和残差统计，输出纯数值与直方图文件 DeconvAnalysis_t0.root。
class DeconvAlignScript_AIinit : public IScript {
 public:
  DeconvAlignScript_AIinit() = default;
  ~DeconvAlignScript_AIinit() override = default;

  std::string GetName() const override { return "DeconvAlignScript_AIinit"; }
  std::string GetDescription() const override {
    return "DUT alignment, tier covariance estimation, and micro-TPC track fit";
  }

  void LoadConfig(const json& config) override;
  bool Validate() const override;
  void Print() const override;
  bool Execute() override;

 private:
  void ApplyMergedConfig() const;

  json m_scriptConfig = json::object();
  mutable bool m_configResolved = false;

  mutable std::string m_deconvFile = "DeConvInfo.root";
  mutable std::string m_analysisFile = "DeconvAnalysis_t0.root";
  mutable double m_clusterSelectionWindow = 5.;  // mm
  mutable bool m_requireBothDirections = true;
  mutable DeconvAlignment::AlignmentOptions m_alignment;
  mutable DeconvCuts m_cuts;
};
