#pragma once

#include "Algorithm/Deconvolution/DeconvCuts.h"
#include "Script/Base/IScript.h"

#include <string>

// 基础定时标定入口：读取 Tracker 径迹、实验响应矩阵与原始波形，计算塑闪 t1
// 按 scope 文件中位数偏移及 X/Y 公共与逐条延迟，输出 DeconvDelay_t0.root。
class DeconvDelayScript_AIinit : public IScript {
 public:
  DeconvDelayScript_AIinit() = default;
  ~DeconvDelayScript_AIinit() override = default;

  std::string GetName() const override { return "DeconvDelayScript_AIinit"; }
  std::string GetDescription() const override {
    return "Calibrate direction and per-strip delays and scope t1 medians";
  }

  void LoadConfig(const json& config) override;
  bool Validate() const override;
  void Print() const override;
  bool Execute() override;

 private:
  void ApplyMergedConfig() const;

  json m_scriptConfig = json::object();
  mutable bool m_configResolved = false;

  mutable std::string m_trackFile;
  mutable std::string m_matrixFile =
      "../../simulation/result/experiment_apv25/matrix.root";
  mutable std::string m_delayMapFile = "DeconvDelay_t0.root";
  mutable bool m_useScintillatorT1 = false;
  mutable bool m_usePerStripDelay = false;
  mutable bool m_useRelativeChannelDelay = false;
  mutable double m_waveformScale = 4200.;
  mutable double m_electronicsSampleInterval = 25.;
  mutable double m_delayScanMin = 0.;     // ns
  mutable double m_delayScanMax = 125.;   // ns
  mutable double m_delayScanStep = 1.;    // ns
  mutable int m_delayCalibrationMinHits = 20;
  mutable int m_maxEvents = 0;
  mutable DeconvCuts m_cuts;
};
