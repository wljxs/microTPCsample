#pragma once

#include <string>
#include <vector>

// 交点子深度局部模板表：2 方向 × 5 层 × 5 子深度 × nXY × nXY，按 n=1 单极 shaper 实时卷积采样。
// 兼容 build_AIinit.C 新表（raw_current_*um_AIinit.root，5 entry/layer）与旧 10x10 表。
struct CrossingSubZTemplate {
  static constexpr int kDirections = 2;
  static constexpr int kNLayers = 5;
  static constexpr int kNSubZ = 5;

  double tierLower[kNLayers]{};
  double tierUpper[kNLayers]{};
  int nXYBins = 0;
  double binWidthMm = 0.;
  std::vector<double> binCenters;
  int fitPoints[kDirections]{};
  std::vector<double> flatWaves[kDirections];  // [layer][subz][ix][iy][p]

  bool LoadAndConvolve(const std::string& path,
                       double shaper_tau_ns,
                       const int (&points)[kDirections],
                       double sample_interval_ns);

  // 在局域相对位置 (du, dv, z) [mm] 处做三线性插值，返回对应方向的采样点波形。
  void Eval(int axis, int layer, double du, double dv, double z, std::vector<double>& out) const;

 private:
  size_t CellOffset(int axis, int layer, int subz, int ix, int iy) const;
  static void ConvolveAndSample(const double* raw_current, int n_pts, int stride, double shaper_tau_ns, double sign,
                                double* out);
};
