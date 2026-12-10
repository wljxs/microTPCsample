#pragma once

#include "Algorithm/Deconvolution/DeconvCuts.h"
#include "Script/Base/IScript.h"

#include <string>

// 诊断绘图入口：只读 DeconvAnalysis_t0.root 与 DeConvInfo.root，
// 将汇总画布和逐事例诊断画布写入独立文件 DeconvPlots_t0.root。
class DeconvPlotScript_AIinit : public IScript {
 public:
  DeconvPlotScript_AIinit() = default;
  ~DeconvPlotScript_AIinit() override = default;

  std::string GetName() const override { return "DeconvPlotScript_AIinit"; }
  std::string GetDescription() const override {
    return "Draw summary and event diagnostic canvases from saved analysis outputs";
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
  mutable std::string m_plotFile = "DeconvPlots_t0.root";
  mutable int m_drawMaxEvents = 1000;
  mutable DeconvCuts m_cuts;
};
