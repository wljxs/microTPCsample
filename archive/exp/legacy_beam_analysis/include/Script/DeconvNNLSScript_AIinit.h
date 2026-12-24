#pragma once

#include "Script/Base/IScript.h"

// 逐条 NNLS 反卷积与成簇入口：读取 TrackInfo.root、响应矩阵、DeconvDelay_t0.root 与原始波形，输出 DeConvInfo.root。
class DeconvNNLSScript_AIinit : public IScript {
 public:
  DeconvNNLSScript_AIinit() = default;
  ~DeconvNNLSScript_AIinit() override = default;

  std::string GetName() const override { return "DeconvNNLSScript_AIinit"; }
  std::string GetDescription() const override {
    return "Per-strip NNLS deconvolution and cluster candidate building";
  }

  void LoadConfig(const json& config) override { m_scriptConfig = config; }
  bool Validate() const override;
  void Print() const override;
  bool Execute() override;

 private:
  json m_scriptConfig = json::object();
};
