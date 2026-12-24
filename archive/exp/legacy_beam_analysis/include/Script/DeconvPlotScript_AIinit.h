#pragma once

#include <string>

#include "Script/Base/IScript.h"

#include <string>

// 诊断绘图入口：只读 DeconvAnalysis_t0.root 与 DeConvInfo.root，输出汇总与逐事例画布到 DeconvPlots_t0.root。
class DeconvPlotScript_AIinit : public IScript {
 public:
  DeconvPlotScript_AIinit() = default;
  ~DeconvPlotScript_AIinit() override = default;

  std::string GetName() const override { return "DeconvPlotScript_AIinit"; }
  std::string GetDescription() const override {
    return "Draw summary and event diagnostic canvases from saved analysis outputs";
  }

  void LoadConfig(const json& config) override { m_scriptConfig = config; }
  bool Validate() const override;
  void Print() const override;
  bool Execute() override;

 private:
  static bool DrawDeconvAnalysisResults(const std::string& analysisFile, const std::string& deconvFile,
                                        const std::string& plotFile, const double (&stripPitch)[2], int drawMaxEvents,
                                        bool gaussianFitNoErrorBars = false);

  json m_scriptConfig = json::object();
};
