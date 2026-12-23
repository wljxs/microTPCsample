#pragma once

#include "Script/Base/IScript.h"

// 路径平均子深度局部模板盲迭代 NNLS 反卷积与成簇入口：
// 读取 TrackInfo.root、全局初值响应矩阵、0.5 ns 交点子深度模板、DeconvDelay_t0.root 与原始波形，
// 直接输出与 DeconvNNLSScript_AIinit 同格式的 DeConvInfo.root，供下游对齐、径迹与绘图使用。
class PathSegmentNNLS_AIinit : public IScript {
 public:
  PathSegmentNNLS_AIinit() = default;
  ~PathSegmentNNLS_AIinit() override = default;

  std::string GetName() const override { return "PathSegmentNNLS_AIinit"; }
  std::string GetDescription() const override {
    return "Path-averaged sub-depth local-template iterative NNLS deconvolution and cluster building";
  }

  void LoadConfig(const json& config) override { m_scriptConfig = config; }
  bool Validate() const override;
  void Print() const override;
  bool Execute() override;

 private:
  json m_scriptConfig = json::object();
};
