#pragma once

#include "Algorithm/Deconvolution/DeconvCuts.h"
#include "Script/Base/IScript.h"

#include <string>

// 逐条 NNLS 反卷积与成簇入口：读取 TrackInfo.root、响应矩阵、DeconvDelay_t0.root
// 和原始波形，对每条过阈波形做延迟校正与 Lawson-Hanson NNLS，输出 DeConvInfo.root。
class DeconvNNLSScript_AIinit : public IScript {
 public:
  DeconvNNLSScript_AIinit() = default;
  ~DeconvNNLSScript_AIinit() override = default;

  std::string GetName() const override { return "DeconvNNLSScript_AIinit"; }
  std::string GetDescription() const override {
    return "Per-strip NNLS deconvolution and cluster candidate building";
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
  mutable std::string m_deconvFile = "DeConvInfo.root";
  mutable bool m_useScintillatorT1 = false;
  mutable double m_waveformScale = 4200.;
  mutable double m_electronicsSampleInterval = 25.;
  mutable int m_clusterMaxSize = 10;
  mutable int m_maxEvents = 0;
  mutable int m_progressInterval = 1000;
  mutable DeconvCuts m_cuts;
};
