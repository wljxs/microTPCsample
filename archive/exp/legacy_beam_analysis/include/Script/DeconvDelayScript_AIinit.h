#pragma once

#include "Script/Base/IScript.h"

// 定时标定入口：读取 Tracker 径迹、响应矩阵与原始波形，标定 X/Y 方向公共延迟并写出 DeconvDelay_t0.root。
class DeconvDelayScript_AIinit : public IScript {
 public:
  DeconvDelayScript_AIinit() = default;
  ~DeconvDelayScript_AIinit() override = default;

  std::string GetName() const override { return "DeconvDelayScript_AIinit"; }
  std::string GetDescription() const override {
    return "Calibrate X/Y direction common delays";
  }

  void LoadConfig(const json& config) override { m_scriptConfig = config; }
  bool Validate() const override;
  void Print() const override;
  bool Execute() override;

 private:
  json m_scriptConfig = json::object();
};
