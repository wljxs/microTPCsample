#include "Script/PathSegmentNNLS_AIinit.h"

#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TVectorD.h>

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <string>
#include <vector>

#include "Algorithm/AnalysisUtils.h"
#include "Algorithm/Deconvolution/DeconvInit_AIinit.h"
#include "Algorithm/WaveformAnalysis.h"
#include "Detector/Detector.h"
#include "Detector/DetectorFactory.h"
#include "Event/DataModel.h"
#include "Script/Base/RawDataParser.h"
#include "Script/Base/ScriptFactory.h"

namespace {

constexpr int kDirections = DeconvInit::kDirections;
constexpr int kNLayers = 5;
constexpr int kNSubZ = 5;
constexpr int kNSimRaw = 1400;
constexpr double kSimDtNs = 0.5;
constexpr double kBinMinMm = -0.40;
constexpr double kDuHalfMm = 0.40;
constexpr double kTiny = 1e-12;

struct PathSegParams {
  std::string crossingTemplateFile;
  double shaperTauNs = 43.36;
  std::string centroidWeightMode = "signal";
  double saturationAmp = 0.;
  int saturatedFitPoint[kDirections] = {0, 0};
  int pathSamples = 20;
  int maxRounds = 10;
  double damping = 0.5;
  double stepThresholdMm = 0.0005;
  int clusterMaxSize = 10;
  int progressInterval = 1000;
};

struct TrackLine {
  double mid = 0.;
  double slope = 0.;
  bool valid = false;
};

struct LayerReco {
  std::array<double, kNLayers> posMm{};
  std::array<double, kNLayers> charge{};
};

struct StripWave {
  int stripID = 0;
  double positionMm = 0.;
  int fitPoints = 0;
  std::vector<double> wave;
};

struct StripDeconvUpdate {
  int stripID = 0;
  std::array<double, kNLayers> charge{};
  double rnormNo = 0.;
  double rnorm = 0.;
};

PathSegParams LoadPathSegParams(const json& merged) {
  PathSegParams p;
  p.crossingTemplateFile = merged.value("crossingTemplateFile", std::string());
  p.shaperTauNs = merged.value("shaperTauNs", p.shaperTauNs);
  p.centroidWeightMode = merged.value("centroidWeightMode", p.centroidWeightMode);
  p.saturationAmp = merged.value("saturationAmp", p.saturationAmp);
  if (merged.contains("saturatedFitPoint") && merged["saturatedFitPoint"].is_array() &&
      merged["saturatedFitPoint"].size() == 2) {
    p.saturatedFitPoint[0] = merged["saturatedFitPoint"][0].get<int>();
    p.saturatedFitPoint[1] = merged["saturatedFitPoint"][1].get<int>();
  }
  p.pathSamples = merged.value("pathSamples", p.pathSamples);
  p.maxRounds = merged.value("maxRounds", p.maxRounds);
  p.damping = merged.value("damping", p.damping);
  p.stepThresholdMm = merged.value("stepThresholdMm", p.stepThresholdMm);
  p.clusterMaxSize = merged.value("clusterMaxSize", p.clusterMaxSize);
  p.progressInterval = merged.value("progressInterval", p.progressInterval);
  return p;
}

// 交点子深度局部模板表：2 方向 × 5 层 × 5 子深度 × nXY × nXY，按 n=1 unipolar shaper 实时卷积采样。
// 兼容 build_AIinit.C 新表（raw_current_*um_AIinit.root，保留原极性，5 entry/layer，任意 20/40/80 um 网格）
// 与旧表（strip_raw_xy10_crossings_80um_AIinit.root，正极性，5000 entry，10x10 网格）。
struct CrossingSubZTemplate {
  double tierLower[kNLayers]{};
  double tierUpper[kNLayers]{};
  int nXYBins = 0;
  double binWidthMm = 0.;
  std::vector<double> binCenters;
  int fitPoints[kDirections]{};
  std::vector<double> flatWaves[kDirections];  // [layer][subz][ix][iy][p]

  size_t CellOffset(int axis, int layer, int subz, int ix, int iy) const {
    const size_t n = static_cast<size_t>(nXYBins);
    const size_t cell = (((static_cast<size_t>(layer) * kNSubZ + subz) * n + ix) * n + iy);
    return cell * static_cast<size_t>(fitPoints[axis]);
  }

  // O(N) 递推实现一阶单极 shaper：h_1(t; tau) = e * (t/tau) * exp(-t/tau) (t > 0)，与 shape_AIinit.h 一致。
  static void ConvolveAndSample(const double* rawCurrent, int nPts, int stride, double shaperTauNs, double sign,
                                double* out) {
    const int maxIdx = (nPts - 1) * stride;
    const double r = std::exp(-kSimDtNs / shaperTauNs);
    const double scale = sign * kSimDtNs * std::exp(1.0) * (kSimDtNs / shaperTauNs);
    double a = 0., b = 0.;
    int nextP = 0;
    for (int k = 0; k <= maxIdx; ++k) {
      if (k > 0) {
        a = r * (a + rawCurrent[k - 1]);
        b = r * b + a;
      }
      if (k == nextP * stride) {
        out[nextP] = scale * b;
        ++nextP;
      }
    }
  }

  bool LoadAndConvolve(const std::string& path, double shaperTauNs, const int (&points)[kDirections],
                       double sampleIntervalNs) {
    if (!(shaperTauNs > 0.) || !(sampleIntervalNs > 0.)) return false;
    const int stride = static_cast<int>(std::llround(sampleIntervalNs / kSimDtNs));
    if (stride <= 0 || std::fabs(stride * kSimDtNs - sampleIntervalNs) > 1e-9) {
      std::cerr << "PathSegmentNNLS_AIinit: sampleIntervalNs must be an integer multiple of 0.5 ns.\n";
      return false;
    }
    const int maxPoints = std::max(points[0], points[1]);
    if (maxPoints <= 0 || (maxPoints - 1) * stride >= kNSimRaw) {
      std::cerr << "PathSegmentNNLS_AIinit: fit_point exceeds 0.5 ns template window.\n";
      return false;
    }
    fitPoints[0] = points[0];
    fitPoints[1] = points[1];

    if (path.find("TODO_") != std::string::npos) {
      std::cerr << "PathSegmentNNLS_AIinit: crossingTemplateFile is a placeholder (" << path
                << "); generate the matching drift-field template first (do NOT substitute a 500 V matrix).\n";
      return false;
    }
    TFile file(path.c_str(), "READ");
    if (file.IsZombie()) {
      std::cerr << "PathSegmentNNLS_AIinit: cannot open template file " << path << '\n';
      return false;
    }
    auto* tree = file.Get<TTree>("templates");
    if (!tree) {
      std::cerr << "PathSegmentNNLS_AIinit: missing templates tree in " << path << '\n';
      return false;
    }

    // 新表格式（build_AIinit.C）：每层 1 条 entry，含 z[6] 与 current[2][5][n][n][1400]（保留原极性）。
    if (tree->GetBranch("current")) {
      auto* widthParam = file.Get<TParameter<int>>("width_um");
      auto* xyEdges = file.Get<TVectorD>("xy_edges_mm");
      if (!widthParam || !xyEdges || widthParam->GetVal() <= 0 || 800 % widthParam->GetVal() != 0) {
        std::cerr << "PathSegmentNNLS_AIinit: invalid width_um or xy_edges_mm in " << path << '\n';
        return false;
      }
      nXYBins = 800 / widthParam->GetVal();
      if (xyEdges->GetNrows() != nXYBins + 1 || tree->GetEntries() != kNLayers) {
        std::cerr << "PathSegmentNNLS_AIinit: inconsistent grid or layer count in " << path << '\n';
        return false;
      }
      binWidthMm = widthParam->GetVal() / 1000.0;
      binCenters.resize(nXYBins);
      for (int i = 0; i < nXYBins; ++i) {
        binCenters[i] = 0.5 * ((*xyEdges)[i] + (*xyEdges)[i + 1]);
      }
      for (int ax = 0; ax < kDirections; ++ax) {
        const size_t total = static_cast<size_t>(kNLayers) * kNSubZ * nXYBins * nXYBins * fitPoints[ax];
        flatWaves[ax].assign(total, 0.);
      }

      int layer = 0;
      double zEdges[kNSubZ + 1]{};
      const size_t layerCells = static_cast<size_t>(kDirections) * kNSubZ * nXYBins * nXYBins;
      std::vector<double> currentBuf(layerCells * kNSimRaw);
      tree->SetBranchStatus("*", 0);
      for (const char* name : {"layer", "z", "current"}) tree->SetBranchStatus(name, 1);
      if (tree->SetBranchAddress("layer", &layer) < 0 || tree->SetBranchAddress("z", zEdges) < 0 ||
          tree->SetBranchAddress("current", currentBuf.data()) < 0) {
        std::cerr << "PathSegmentNNLS_AIinit: missing required branches in " << path << '\n';
        return false;
      }

      bool layerSeen[kNLayers]{};
      for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry) {
        if (tree->GetEntry(entry) <= 0 || layer < 0 || layer >= kNLayers) return false;
        layerSeen[layer] = true;
        tierLower[layer] = zEdges[0];
        tierUpper[layer] = zEdges[kNSubZ];
        for (int ax = 0; ax < kDirections; ++ax) {
          // build_AIinit.C 保留原极性（X 为正，Y 为负）；反卷积时 Y 取反以匹配正向实验 ADC。
          const double sign = (ax == 1) ? -1.0 : 1.0;
          for (int sz = 0; sz < kNSubZ; ++sz) {
            for (int ix = 0; ix < nXYBins; ++ix) {
              for (int iy = 0; iy < nXYBins; ++iy) {
                const size_t srcCell =
                    (((static_cast<size_t>(ax) * kNSubZ + sz) * nXYBins + ix) * nXYBins + iy);
                const double* src = currentBuf.data() + srcCell * kNSimRaw;
                double* dst = flatWaves[ax].data() + CellOffset(ax, layer, sz, ix, iy);
                ConvolveAndSample(src, fitPoints[ax], stride, shaperTauNs, sign, dst);
              }
            }
          }
        }
      }
      for (int l = 0; l < kNLayers; ++l) {
        if (!layerSeen[l]) return false;
      }
      return true;
    }

    // 兼容旧表格式（strip_raw_xy10_crossings_80um_AIinit.root，10x10 网格，正极性）。
    nXYBins = 10;
    binWidthMm = 0.08;
    binCenters.resize(nXYBins);
    for (int i = 0; i < nXYBins; ++i) {
      binCenters[i] = kBinMinMm + (i + 0.5) * binWidthMm;
    }
    if (tree->GetEntries() != kDirections * kNLayers * kNSubZ * nXYBins * nXYBins) {
      std::cerr << "PathSegmentNNLS_AIinit: invalid templates tree in " << path << '\n';
      return false;
    }
    for (int ax = 0; ax < kDirections; ++ax) {
      const size_t total = static_cast<size_t>(kNLayers) * kNSubZ * nXYBins * nXYBins * fitPoints[ax];
      flatWaves[ax].assign(total, 0.);
    }

    int axis = 0, layer = 0, subz = 0, ix = 0, iy = 0, support = 0;
    double zLow = 0., zHigh = 0.;
    double aligned[kNSimRaw]{};
    tree->SetBranchStatus("*", 0);
    for (const char* name : {"axis", "layer", "subz", "ix", "iy", "support", "z_low_mm", "z_high_mm", "aligned"}) {
      tree->SetBranchStatus(name, 1);
    }
    if (tree->SetBranchAddress("axis", &axis) < 0 || tree->SetBranchAddress("layer", &layer) < 0 ||
        tree->SetBranchAddress("subz", &subz) < 0 || tree->SetBranchAddress("ix", &ix) < 0 ||
        tree->SetBranchAddress("iy", &iy) < 0 || tree->SetBranchAddress("support", &support) < 0 ||
        tree->SetBranchAddress("z_low_mm", &zLow) < 0 || tree->SetBranchAddress("z_high_mm", &zHigh) < 0 ||
        tree->SetBranchAddress("aligned", aligned) < 0) {
      std::cerr << "PathSegmentNNLS_AIinit: missing required branches in " << path << '\n';
      return false;
    }

    bool boundInit[kNLayers]{};
    for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry) {
      if (tree->GetEntry(entry) <= 0) return false;
      if (axis < 0 || axis >= kDirections || layer < 0 || layer >= kNLayers || subz < 0 || subz >= kNSubZ ||
          ix < 0 || ix >= nXYBins || iy < 0 || iy >= nXYBins || support != 1) {
        std::cerr << "PathSegmentNNLS_AIinit: invalid template cell at entry " << entry << '\n';
        return false;
      }
      if (!boundInit[layer]) {
        tierLower[layer] = zLow;
        tierUpper[layer] = zHigh;
        boundInit[layer] = true;
      }
      double* dst = flatWaves[axis].data() + CellOffset(axis, layer, subz, ix, iy);
      ConvolveAndSample(aligned, fitPoints[axis], stride, shaperTauNs, 1.0, dst);
    }
    return true;
  }

  void Eval(int axis, int layer, double du, double dv, double z, std::vector<double>& out) const {
    const double dx = (axis == 0) ? du : dv;
    const double dy = (axis == 0) ? dv : du;
    auto locate = [&](double v, int& i0, int& i1, double& t) {
      if (v <= binCenters[0]) {
        i0 = i1 = 0;
        t = 0.;
        return;
      }
      if (v >= binCenters[nXYBins - 1]) {
        i0 = i1 = nXYBins - 1;
        t = 0.;
        return;
      }
      const double pos = (v - binCenters[0]) / binWidthMm;
      i0 = static_cast<int>(std::floor(pos));
      i0 = std::max(0, std::min(nXYBins - 2, i0));
      i1 = i0 + 1;
      t = pos - i0;
    };

    int ix0 = 0, ix1 = 0, iy0 = 0, iy1 = 0;
    double tx = 0., ty = 0.;
    locate(dx, ix0, ix1, tx);
    locate(dy, iy0, iy1, ty);

    const double zLow = tierLower[layer];
    const double zHigh = tierUpper[layer];
    const double dz = (zHigh - zLow) / kNSubZ;
    const double szPos = (z - (zLow + 0.5 * dz)) / dz;
    int sz0 = 0, sz1 = 0;
    double tz = 0.;
    if (szPos <= 0.) {
      sz0 = sz1 = 0;
      tz = 0.;
    } else if (szPos >= kNSubZ - 1) {
      sz0 = sz1 = kNSubZ - 1;
      tz = 0.;
    } else {
      sz0 = static_cast<int>(std::floor(szPos));
      sz1 = sz0 + 1;
      tz = szPos - sz0;
    }

    const int nPts = fitPoints[axis];
    out.assign(nPts, 0.);
    const double wx[2] = {1. - tx, tx};
    const double wy[2] = {1. - ty, ty};
    const double wz[2] = {1. - tz, tz};
    const int ixArr[2] = {ix0, ix1};
    const int iyArr[2] = {iy0, iy1};
    const int szArr[2] = {sz0, sz1};
    for (int iz = 0; iz < 2; ++iz) {
      for (int jx = 0; jx < 2; ++jx) {
        for (int jy = 0; jy < 2; ++jy) {
          const double w = wz[iz] * wx[jx] * wy[jy];
          if (w == 0.) continue;
          const double* cell = flatWaves[axis].data() + CellOffset(axis, layer, szArr[iz], ixArr[jx], iyArr[jy]);
          for (int k = 0; k < nPts; ++k) {
            out[k] += w * cell[k];
          }
        }
      }
    }
  }
};

// 电荷加权最小二乘直线拟合（纯 WLS，不依赖外部协方差或 Tracker）。
TrackLine FitWeightedLine(const std::vector<double>& dz, const std::array<double, kNLayers>& posMm,
                          const std::array<double, kNLayers>& charge) {
  TrackLine line;
  double sw = 0., sz = 0., sp = 0., szz = 0., szp = 0.;
  int nUsed = 0;
  for (int l = 0; l < kNLayers; ++l) {
    if (!std::isfinite(posMm[l]) || !(charge[l] > kTiny)) continue;
    const double w = charge[l];
    sw += w;
    sz += w * dz[l];
    sp += w * posMm[l];
    szz += w * dz[l] * dz[l];
    szp += w * dz[l] * posMm[l];
    ++nUsed;
  }
  if (nUsed < 2 || !(sw > kTiny)) return line;
  const double det = sw * szz - sz * sz;
  if (!(std::fabs(det) > kTiny)) return line;
  line.mid = (szz * sp - sz * szp) / det;
  line.slope = (sw * szp - sz * sp) / det;
  line.valid = std::isfinite(line.mid) && std::isfinite(line.slope);
  return line;
}

TrackLine InitialLineFromCluster(const ClusterDeconv& cluster, const std::vector<double>& dz, double pitch) {
  std::array<double, kNLayers> posMm{};
  std::array<double, kNLayers> charge{};
  posMm.fill(std::numeric_limits<double>::quiet_NaN());
  charge.fill(0.);
  if (static_cast<int>(cluster.pos.size()) != kNLayers || static_cast<int>(cluster.chargetier.size()) != kNLayers) {
    return TrackLine{};
  }
  for (int l = 0; l < kNLayers; ++l) {
    if (cluster.chargetier[l] > kTiny && std::isfinite(cluster.pos[l])) {
      posMm[l] = cluster.pos[l] * pitch;
      charge[l] = cluster.chargetier[l];
    }
  }
  return FitWeightedLine(dz, posMm, charge);
}

LayerReco SolvePathSegmentNNLS(const CrossingSubZTemplate& table, int axis, const TrackLine& uLine,
                               const TrackLine& vLine, const std::vector<StripWave>& rawStrips, double zRef,
                               double pitchOrth, int pathSamples, bool signalWeight,
                               std::vector<StripDeconvUpdate>* stripUpdates) {
  LayerReco reco{};
  reco.posMm.fill(std::numeric_limits<double>::quiet_NaN());
  reco.charge.fill(0.);
  if (stripUpdates) stripUpdates->clear();

  double layerDenom[kNLayers]{};
  double layerNumer[kNLayers]{};
  std::vector<double> unit;
  unit.reserve(table.fitPoints[axis]);

  for (const auto& strip : rawStrips) {
    const int nPts =
        std::min<int>({strip.fitPoints > 0 ? strip.fitPoints : table.fitPoints[axis],
                       static_cast<int>(strip.wave.size()), table.fitPoints[axis]});
    if (nPts <= 0) continue;
    const double stripPosMm = strip.positionMm;

    std::array<std::vector<double>, kNLayers> col;
    double weightSum[kNLayers]{};
    for (int l = 0; l < kNLayers; ++l) {
      col[l].assign(nPts, 0.);
      const double zLow = table.tierLower[l];
      const double zSpan = table.tierUpper[l] - zLow;
      for (int m = 0; m < pathSamples; ++m) {
        const double z = zLow + (m + 0.5) * zSpan / pathSamples;
        const double u = uLine.mid + uLine.slope * (z - zRef);
        const double v = vLine.mid + vLine.slope * (z - zRef);
        const double du = u - stripPosMm;
        if (!(std::fabs(du) < kDuHalfMm)) continue;
        const double dv = v - std::round(v / pitchOrth) * pitchOrth;
        const double fA = 1. - std::fabs(du) / kDuHalfMm;
        weightSum[l] += fA;
        table.Eval(axis, l, du, dv, z, unit);
        for (int k = 0; k < nPts; ++k) {
          col[l][k] += fA * unit[k];
        }
      }
      if (weightSum[l] > 0.) {
        for (int k = 0; k < nPts; ++k) {
          col[l][k] /= weightSum[l];
        }
      }
    }

    int activeLayers[kNLayers]{};
    int activeCount = 0;
    for (int l = 0; l < kNLayers; ++l) {
      if (weightSum[l] > 0.) activeLayers[activeCount++] = l;
    }
    if (activeCount == 0) continue;

    Eigen::MatrixXd matA(nPts, activeCount);
    double colNorm[kNLayers]{};
    for (int idx = 0; idx < activeCount; ++idx) {
      const int l = activeLayers[idx];
      double normSum = 0.;
      for (int k = 0; k < nPts; ++k) {
        matA(k, idx) = col[l][k];
        normSum += col[l][k];
      }
      colNorm[l] = normSum;
    }

    std::vector<double> waveSub(strip.wave.begin(), strip.wave.begin() + nPts);
    const double waveNorm = std::sqrt(std::inner_product(waveSub.begin(), waveSub.end(), waveSub.begin(), 0.));
    const auto [chargeSol, residual] = AnalysisUtils::SolveNNLSLawHanson(waveSub, matA);
    if (static_cast<int>(chargeSol.size()) != activeCount || !std::isfinite(residual)) continue;

    StripDeconvUpdate upd;
    upd.stripID = strip.stripID;
    upd.rnormNo = residual;
    upd.rnorm = (waveNorm > 0.) ? (residual / waveNorm) : 0.;
    for (int idx = 0; idx < activeCount; ++idx) {
      const int l = activeLayers[idx];
      const double q = chargeSol[idx];
      if (!std::isfinite(q)) continue;
      const double qPos = std::max(0., q);
      const double w = signalWeight ? (qPos * colNorm[l]) : qPos;
      upd.charge[l] = w;
      reco.charge[l] += w;
      layerDenom[l] += w;
      layerNumer[l] += w * stripPosMm;
    }
    if (stripUpdates) {
      stripUpdates->push_back(upd);
    }
  }

  for (int l = 0; l < kNLayers; ++l) {
    if (layerDenom[l] > kTiny) {
      reco.posMm[l] = layerNumer[l] / layerDenom[l];
    }
  }
  return reco;
}

// 两方向 Gauss-Seidel 阻尼盲迭代：全局 NNLS 提供初值，零读取 Tracker 真值。
bool IterateClusterPair(const CrossingSubZTemplate& table, const std::vector<double>& dz, double zRef,
                        const double (&pitch)[kDirections], const PathSegParams& params, bool signalWeight,
                        const ClusterDeconv* pairClusters[kDirections],
                        const std::vector<StripWave> (&rawStrips)[kDirections], TrackLine (&finalLine)[kDirections]) {
  for (int d = 0; d < kDirections; ++d) {
    finalLine[d] = InitialLineFromCluster(*pairClusters[d], dz, pitch[d]);
  }
  if (!finalLine[0].valid || !finalLine[1].valid) return false;

  bool converged = false;
  for (int round = 0; round < params.maxRounds; ++round) {
    bool bothValid = true;
    double maxStepMid = 0.;
    double maxStepSlope = 0.;
    for (int d = 0; d < kDirections; ++d) {
      const LayerReco candReco =
          SolvePathSegmentNNLS(table, d, finalLine[d], finalLine[1 - d], rawStrips[d], zRef, pitch[1 - d],
                               params.pathSamples, signalWeight, nullptr);
      const TrackLine cand = FitWeightedLine(dz, candReco.posMm, candReco.charge);
      if (!cand.valid) {
        bothValid = false;
        continue;
      }
      const double dMid = params.damping * (cand.mid - finalLine[d].mid);
      const double dSlope = params.damping * (cand.slope - finalLine[d].slope);
      finalLine[d].mid += dMid;
      finalLine[d].slope += dSlope;
      maxStepMid = std::max(maxStepMid, std::fabs(dMid));
      maxStepSlope = std::max(maxStepSlope, std::fabs(dSlope));
    }
    if (bothValid && maxStepMid < params.stepThresholdMm && maxStepSlope * zRef < params.stepThresholdMm) {
      converged = true;
      break;
    }
  }
  return converged;
}

void ApplyClusterPathUpdate(ClusterDeconv& cluster, std::vector<StripHitDeconv>& allStrips, const LayerReco& reco,
                            const std::vector<StripDeconvUpdate>& updates, double pitchAxis, const DeconvCuts& cuts,
                            int clusterMaxSize) {
  for (const int stripIdx : cluster.stripHitIndices) {
    if (stripIdx < 0 || stripIdx >= static_cast<int>(allStrips.size())) continue;
    auto& strip = allStrips[stripIdx];
    for (const auto& upd : updates) {
      if (upd.stripID == strip.ID) {
        strip.chargetier.assign(upd.charge.begin(), upd.charge.end());
        strip.rnorm_no = upd.rnormNo;
        strip.rnorm = upd.rnorm;
        break;
      }
    }
  }

  cluster.chargetier.assign(kNLayers, 0.);
  cluster.pos.assign(kNLayers, std::numeric_limits<double>::infinity());
  cluster.tier_hascharge = 0;
  for (int l = 0; l < kNLayers; ++l) {
    cluster.chargetier[l] = reco.charge[l];
    if (reco.charge[l] > kTiny && std::isfinite(reco.posMm[l])) {
      cluster.pos[l] = reco.posMm[l] / pitchAxis;
      ++cluster.tier_hascharge;
    }
  }
  cluster.isValid = IsClusterDeconvCandidate(cluster, cuts) && !cluster.isBad &&
                    (clusterMaxSize <= 0 || cluster.size <= clusterMaxSize);
}

}  // namespace

bool PathSegmentNNLS_AIinit::Validate() const {
  const auto cfg = DeconvInit::LoadCommonConfig(GetConfig(), m_scriptConfig);
  const auto p = LoadPathSegParams(cfg.merged);
  const bool satInvalid = p.saturationAmp > 0. &&
                          (p.saturatedFitPoint[0] <= 0 || p.saturatedFitPoint[1] <= 0 ||
                           p.saturatedFitPoint[0] > cfg.cuts.fit_point[0] ||
                           p.saturatedFitPoint[1] > cfg.cuts.fit_point[1]);
  if (!(cfg.waveformScale > 0.) || !(cfg.electronicsSampleInterval > 0.) || p.clusterMaxSize < 0 ||
      cfg.cuts.fit_point[0] <= 0 || cfg.cuts.fit_point[1] <= 0 || p.crossingTemplateFile.empty() ||
      !(p.shaperTauNs > 0.) || p.pathSamples <= 0 || p.maxRounds <= 0 || !(p.damping > 0. && p.damping <= 1.) ||
      !(p.stepThresholdMm > 0.) || (p.centroidWeightMode != "signal" && p.centroidWeightMode != "linear") ||
      satInvalid) {
    std::cerr << "PathSegmentNNLS_AIinit: invalid configuration.\n";
    return false;
  }
  return true;
}

void PathSegmentNNLS_AIinit::Print() const {
  const auto cfg = DeconvInit::LoadCommonConfig(GetConfig(), m_scriptConfig);
  const auto p = LoadPathSegParams(cfg.merged);
  std::cout << "  PathSegmentNNLS_AIinit Configuration:\n"
            << "  Track file: " << DeconvInit::ResolveTrackPath(GetOutputDir(), cfg.trackFile) << '\n'
            << "  Initial global matrix: " << cfg.matrixFile << '\n'
            << "  Crossing template: " << p.crossingTemplateFile << '\n'
            << "  Shaper tau (n=1): " << p.shaperTauNs << " ns\n"
            << "  Centroid weight mode: " << p.centroidWeightMode << '\n'
            << "  Saturation switch: "
            << (p.saturationAmp > 0. ? Form("amp >= %.1f -> fit_point=[%d, %d]", p.saturationAmp,
                                            p.saturatedFitPoint[0], p.saturatedFitPoint[1])
                                     : "disabled")
            << '\n'
            << "  Delay map input: " << DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.delayMapFile) << '\n'
            << "  Deconv output: " << DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.deconvFile) << '\n'
            << "  Scintillator t1: " << (cfg.useScintillatorT1 ? "yes" : "no") << '\n'
            << "  Waveform scale: " << cfg.waveformScale << '\n'
            << "  Electronics sample interval: " << cfg.electronicsSampleInterval << " ns\n"
            << "  Path samples/layer: " << p.pathSamples << ", maxRounds=" << p.maxRounds << ", damping=" << p.damping
            << ", stepThreshold=" << p.stepThresholdMm << " mm\n"
            << "  Maximum cluster size: " << p.clusterMaxSize << '\n'
            << "  Max events: " << cfg.maxEvents << '\n';
  cfg.cuts.Print();
}

bool PathSegmentNNLS_AIinit::Execute() {
  if (!Validate()) return false;
  auto parser = GetParser();
  if (!parser) return false;

  auto cfg = DeconvInit::LoadCommonConfig(GetConfig(), m_scriptConfig);
  const auto p = LoadPathSegParams(cfg.merged);
  const bool signalWeight = (p.centroidWeightMode == "signal");

  const std::string trackPath = DeconvInit::ResolveTrackPath(GetOutputDir(), cfg.trackFile);
  TFile trackFile(trackPath.c_str(), "READ");
  auto* trackTree = trackFile.Get<TTree>("Tracks");
  if (!trackTree) {
    std::cerr << "PathSegmentNNLS_AIinit: run Track Analysis first.\n";
    return false;
  }

  Eigen::MatrixXd response[kDirections];
  if (!DeconvInit::LoadResponseMatrices(cfg.matrixFile, cfg.electronicsSampleInterval, cfg.waveformScale, cfg.cuts,
                                        response)) {
    return false;
  }
  if (cfg.cuts.n_tier != kNLayers || static_cast<int>(cfg.cuts.z_vec.size()) != kNLayers) {
    std::cerr << "PathSegmentNNLS_AIinit: requires 5 tiers matching the crossing template.\n";
    return false;
  }

  CrossingSubZTemplate table;
  if (!table.LoadAndConvolve(p.crossingTemplateFile, p.shaperTauNs, cfg.cuts.fit_point,
                             cfg.electronicsSampleInterval)) {
    return false;
  }
  std::cout << "[PathSegmentNNLS] Loaded " << (kDirections * kNLayers * kNSubZ * table.nXYBins * table.nXYBins)
            << " subz cells (" << table.nXYBins << "x" << table.nXYBins << ", "
            << static_cast<int>(std::llround(table.binWidthMm * 1000.0)) << " um), n=1 tau=" << p.shaperTauNs
            << " ns, mode=" << p.centroidWeightMode << ", fit_point=[" << cfg.cuts.fit_point[0] << ", "
            << cfg.cuts.fit_point[1] << "]\n";

  std::vector<double> dz = cfg.cuts.z_vec;
  for (double& z : dz) z -= cfg.cuts.z_ref_position;

  const auto& deconvs = DetectorFactory::GetInstance().GetDetectorsByRole(Detector::Role::DeConv);
  std::map<int, std::map<int, std::vector<float>>> pedestal;
  if (!DeconvInit::LoadDeconvPedestals(*parser, deconvs, pedestal)) {
    return false;
  }

  const std::string delayPath = DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.delayMapFile);
  std::array<std::array<double, DeconvInit::kStrips>, kDirections> delayMap{};
  if (!DeconvInit::LoadDelayMap(delayPath, delayMap)) return false;

  std::vector<double> eventTimeShift;
  if (cfg.useScintillatorT1 && !DeconvInit::LoadEventTimeShifts(*parser, eventTimeShift)) {
    return false;
  }

  int eventID = 0;
  Track* inputTrack = nullptr;
  trackTree->SetBranchAddress("eventID", &eventID);
  trackTree->SetBranchAddress("track", &inputTrack);
  const Long64_t entries =
      cfg.maxEvents > 0 ? std::min<Long64_t>(cfg.maxEvents, trackTree->GetEntries()) : trackTree->GetEntries();

  const std::string deconvFile = DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.deconvFile);
  TFile fDeconv(deconvFile.c_str(), "RECREATE");
  if (fDeconv.IsZombie()) return false;

  int dutID = 0;
  int clusternum[2]{};
  Track track{};
  std::vector<StripHitDeconv> stripHitDeconvs;
  std::vector<ClusterDeconv> clusterDeconvs;
  TTree deconvTree("DeconvTree_Normal", "路径平均子深度 NNLS 逐条电荷与 cluster 候选");
  deconvTree.Branch("eventID", &eventID);
  deconvTree.Branch("dutID", &dutID);
  deconvTree.Branch("StripHitDeconvs", &stripHitDeconvs);
  deconvTree.Branch("ClusterDeconvs", &clusterDeconvs);
  deconvTree.Branch("track", &track);
  deconvTree.Branch("clusternum_X", &clusternum[0]);
  deconvTree.Branch("clusternum_Y", &clusternum[1]);

  long long waveformAccepted[2]{}, waveformRejected[2]{};
  long long meanWaveformCount[2]{}, saturatedStrips[2]{};
  std::vector<double> waveformSum[2] = {std::vector<double>(cfg.cuts.fit_point[0], 0.),
                                        std::vector<double>(cfg.cuts.fit_point[1], 0.)};
  long long clusterValid[2]{}, clusterAll[2]{};
  Long64_t pathTotalPairs = 0;
  Long64_t pathConvergedPairs = 0;

  for (Long64_t entry = 0; entry < entries; ++entry) {
    if (p.progressInterval > 0 && entry % p.progressInterval == 0) {
      std::cout << "\r[PathSegmentNNLS] " << entry << "/" << entries << std::flush;
    }
    trackTree->GetEntry(entry);
    if (!inputTrack) continue;
    double eventShift = 0.;
    if (cfg.useScintillatorT1) {
      if (eventID < 0 || eventID >= static_cast<int>(eventTimeShift.size()) ||
          !std::isfinite(eventTimeShift[eventID])) {
        continue;
      }
      eventShift = eventTimeShift[eventID];
    }
    const auto rawMap = parser->LoadEvent(eventID);
    for (const auto& detector : deconvs) {
      const auto rawIt = rawMap.find(detector->GetID());
      if (rawIt == rawMap.end()) continue;
      dutID = detector->GetID();
      track = *inputTrack;
      stripHitDeconvs.clear();
      clusterDeconvs.clear();
      clusternum[0] = 0;
      clusternum[1] = 0;

      // 1. 收集原始延迟波形（饱和条按 saturatedFitPoint 切窗）并做全局响应矩阵初值 NNLS
      std::vector<StripHitDeconv> strips[kDirections];
      std::vector<StripWave> rawStrips[kDirections];
      for (const auto& raw : rawIt->second) {
        if (raw.type < 0 || raw.type > 1 || raw.stripID < 1 || raw.stripID > DeconvInit::kStrips) {
          continue;
        }
        const double rawPeak =
            raw.adc.empty() ? 0. : static_cast<double>(*std::max_element(raw.adc.begin(), raw.adc.end()));
        const bool isSaturatedSwitch = (p.saturationAmp > 0. && rawPeak >= p.saturationAmp);
        const int fitPoints = isSaturatedSwitch ? p.saturatedFitPoint[raw.type] : cfg.cuts.fit_point[raw.type];
        if (raw.adc.size() < static_cast<size_t>(fitPoints)) continue;
        const double delay = delayMap[raw.type][raw.stripID - 1] + eventShift;
        const double delaySamples = delay / cfg.electronicsSampleInterval;
        if (!std::isfinite(delaySamples) || delaySamples < 0. || delaySamples + fitPoints > raw.adc.size()) {
          ++waveformRejected[raw.type];
          continue;
        }
        const auto delayed = AnalysisUtils::DelaySignal(raw.adc, delaySamples);
        std::vector<double> waveform(delayed.begin(), delayed.begin() + fitPoints);

        // 若启用硬剔除上限（clusterMaxMaxAmp > 0），则剔除超上限条；否则保留并按 fitPoints 切窗。
        const bool dropHardSaturated = (cfg.cuts.clusterMaxMaxAmp > 0 && rawPeak >= cfg.cuts.clusterMaxMaxAmp);
        if (!dropHardSaturated) {
          if (isSaturatedSwitch) ++saturatedStrips[raw.type];
          rawStrips[raw.type].push_back(
              StripWave{raw.stripID, raw.stripID * cfg.cuts.pitchwidth[raw.type], fitPoints, waveform});
        }

        const auto& ped = pedestal[dutID][raw.type];
        const double noise = raw.stripID <= static_cast<int>(ped.size()) ? 5. * ped[raw.stripID - 1] : 0.;
        StripHitDeconv strip{};
        strip.ID = raw.stripID;
        strip.type = raw.type;
        strip.isBad = detector->GetBadStripMask() && detector->GetBadStripMask()->IsBad(raw.type, raw.stripID);
        if (!AnalyzeWaveformFeatures(raw.adc, noise, delay, &strip, cfg.electronicsSampleInterval, nullptr,
                                     cfg.cuts.maxFwhmSamples, cfg.cuts.maxRiseSamples)) {
          ++waveformRejected[raw.type];
          continue;
        }
        const Eigen::MatrixXd respSub = response[raw.type].topRows(fitPoints);
        auto [charge, residual] = AnalysisUtils::SolveNNLSLawHanson(waveform, respSub);
        const double waveformNorm =
            std::sqrt(std::inner_product(waveform.begin(), waveform.end(), waveform.begin(), 0.));
        if (charge.size() != static_cast<size_t>(cfg.cuts.n_tier) || !(waveformNorm > 0.) || !std::isfinite(residual)) {
          ++waveformRejected[raw.type];
          continue;
        }
        strip.chargetier = std::move(charge);
        strip.rnorm_no = residual;
        strip.rnorm = residual / waveformNorm;
        strip.rawIndices = &raw - rawIt->second.data();
        if (strip.rnorm > cfg.cuts.rnormlim[raw.type]) {
          ++waveformRejected[raw.type];
          continue;
        }
        if (fitPoints == cfg.cuts.fit_point[raw.type]) {
          for (int sample = 0; sample < fitPoints; ++sample) {
            waveformSum[raw.type][sample] += waveform[sample];
          }
          ++meanWaveformCount[raw.type];
        }
        strips[raw.type].push_back(std::move(strip));
        ++waveformAccepted[raw.type];
      }

      // 2. 按 strip ID 排序并成簇，记录各方向总能量最大的有效簇用于跨方向配对
      std::vector<ClusterDeconv> clusters[kDirections];
      int bestValid[kDirections] = {-1, -1};
      for (int type = 0; type < kDirections; ++type) {
        std::sort(strips[type].begin(), strips[type].end(), [](const auto& a, const auto& b) { return a.ID < b.ID; });
        int validClusterCount = 0;
        ClusterStripHits(strips[type], detector->GetBadStripMask(), cfg.cuts, eventID, type, validClusterCount,
                         clusters[type]);
        if (p.clusterMaxSize > 0) {
          for (auto& cluster : clusters[type]) {
            if (cluster.size > p.clusterMaxSize && cluster.isValid) {
              cluster.isValid = false;
            }
          }
        }
        double maxEnergy = -1.;
        for (int ci = 0; ci < static_cast<int>(clusters[type].size()); ++ci) {
          if (clusters[type][ci].isValid && clusters[type][ci].energy > maxEnergy) {
            maxEnergy = clusters[type][ci].energy;
            bestValid[type] = ci;
          }
        }
      }

      // 3. PathSegment 盲迭代替换逐条电荷与簇逐层位置（未收敛时保留末轮结果）
      if (bestValid[0] >= 0 && bestValid[1] >= 0) {
        const ClusterDeconv initialBest[kDirections] = {clusters[0][bestValid[0]], clusters[1][bestValid[1]]};
        // 3a. 主配对（两方向能量最大有效簇）联合迭代并双向更新
        {
          const ClusterDeconv* pairPtr[kDirections] = {&initialBest[0], &initialBest[1]};
          TrackLine finalLine[kDirections];
          ++pathTotalPairs;
          if (IterateClusterPair(table, dz, cfg.cuts.z_ref_position, cfg.cuts.pitchwidth, p, signalWeight, pairPtr,
                                 rawStrips, finalLine)) {
            ++pathConvergedPairs;
          }
          if (finalLine[0].valid && finalLine[1].valid) {
            for (int d = 0; d < kDirections; ++d) {
              std::vector<StripDeconvUpdate> updates;
              const LayerReco reco =
                  SolvePathSegmentNNLS(table, d, finalLine[d], finalLine[1 - d], rawStrips[d], cfg.cuts.z_ref_position,
                                       cfg.cuts.pitchwidth[1 - d], p.pathSamples, signalWeight, &updates);
              ApplyClusterPathUpdate(clusters[d][bestValid[d]], strips[d], reco, updates, cfg.cuts.pitchwidth[d],
                                     cfg.cuts, p.clusterMaxSize);
            }
          }
        }
        // 3b. 多簇事例中的其余有效簇：与正交方向能量最大有效簇配对迭代并更新自身
        for (int d = 0; d < kDirections; ++d) {
          for (int ci = 0; ci < static_cast<int>(clusters[d].size()); ++ci) {
            if (ci == bestValid[d] || !clusters[d][ci].isValid) continue;
            const ClusterDeconv* pairPtr[kDirections]{};
            pairPtr[d] = &clusters[d][ci];
            pairPtr[1 - d] = &initialBest[1 - d];
            TrackLine finalLine[kDirections];
            ++pathTotalPairs;
            if (IterateClusterPair(table, dz, cfg.cuts.z_ref_position, cfg.cuts.pitchwidth, p, signalWeight, pairPtr,
                                   rawStrips, finalLine)) {
              ++pathConvergedPairs;
            }
            if (finalLine[0].valid && finalLine[1].valid) {
              std::vector<StripDeconvUpdate> updates;
              const LayerReco reco =
                  SolvePathSegmentNNLS(table, d, finalLine[d], finalLine[1 - d], rawStrips[d], cfg.cuts.z_ref_position,
                                       cfg.cuts.pitchwidth[1 - d], p.pathSamples, signalWeight, &updates);
              ApplyClusterPathUpdate(clusters[d][ci], strips[d], reco, updates, cfg.cuts.pitchwidth[d], cfg.cuts,
                                     p.clusterMaxSize);
            }
          }
        }
      }

      // 4. 按 DeconvNNLSScript_AIinit 同格式写入 DeconvTree_Normal
      for (int type = 0; type < kDirections; ++type) {
        for (const auto& cluster : clusters[type]) {
          ++clusterAll[type];
          clusterDeconvs.push_back(cluster);
          ++clusternum[type];
          for (const int stripIndex : cluster.stripHitIndices) {
            if (stripIndex >= 0 && stripIndex < static_cast<int>(strips[type].size())) {
              stripHitDeconvs.push_back(strips[type][stripIndex]);
            }
          }
          if (cluster.isValid) ++clusterValid[type];
        }
      }
      deconvTree.Fill();
    }
  }
  std::cout << "\r[PathSegmentNNLS] " << entries << "/" << entries << '\n';
  deconvTree.Write();
  deconvTree.SetDirectory(nullptr);

  for (int type = 0; type < kDirections; ++type) {
    TH1D hPedestal(type ? "h_pedestal_type1" : "h_pedestal_type0", "Pedestal RMS;strip ID;ADC", DeconvInit::kStrips, .5,
                   DeconvInit::kStrips + 0.5);
    const auto pedestalIt = pedestal.find(dutID);
    if (pedestalIt != pedestal.end()) {
      for (int strip = 0; strip < DeconvInit::kStrips && strip < static_cast<int>(pedestalIt->second[type].size());
           ++strip) {
        hPedestal.SetBinContent(strip + 1, pedestalIt->second[type][strip]);
      }
    }
    hPedestal.Write();

    const char direction = type == 0 ? 'X' : 'Y';
    TGraph meanWaveform(cfg.cuts.fit_point[type]);
    meanWaveform.SetName(Form("meanWaveform%c", direction));
    meanWaveform.SetTitle(Form("%c accepted delay-corrected mean waveform;time [ns];mean ADC", direction));
    for (int sample = 0; sample < cfg.cuts.fit_point[type]; ++sample) {
      meanWaveform.SetPoint(sample, sample * cfg.electronicsSampleInterval,
                            meanWaveformCount[type] > 0 ? waveformSum[type][sample] / meanWaveformCount[type] : 0.);
    }
    meanWaveform.Write();
    TParameter<Long64_t>(Form("meanWaveformCount%c", direction), meanWaveformCount[type]).Write();
  }
  TNamed("deconvMethod", "PathSegmentNNLS").Write();
  TNamed("centroidWeightMode", p.centroidWeightMode.c_str()).Write();
  TParameter<double>("shaperTauNs", p.shaperTauNs).Write();
  TParameter<double>("saturationAmp", p.saturationAmp).Write();
  TParameter<int>("saturatedFitPointX", p.saturatedFitPoint[0]).Write();
  TParameter<int>("saturatedFitPointY", p.saturatedFitPoint[1]).Write();
  TParameter<Long64_t>("pathTotalPairs", pathTotalPairs).Write();
  TParameter<Long64_t>("pathConvergedPairs", pathConvergedPairs).Write();
  TNamed("rnormDefinition", "||Aq-b||_2/||b||_2").Write();
  TNamed("timeUnit", "ns").Write();
  TNamed("waveformUnit", "ADC").Write();
  fDeconv.Close();

  std::cout << "PathSegmentNNLS_AIinit candidates: " << deconvFile << '\n';
  std::cout << "PathSegmentNNLS_AIinit converged pairs: " << pathConvergedPairs << "/" << pathTotalPairs
            << (pathTotalPairs > 0 ? Form(" (%.2f%%)", 100.0 * pathConvergedPairs / pathTotalPairs) : "") << '\n';
  for (int type = 0; type < kDirections; ++type) {
    std::cout << (type ? "Y" : "X") << ": waveform accepted/rejected=" << waveformAccepted[type] << "/"
              << waveformRejected[type] << ", saturated_switched=" << saturatedStrips[type]
              << ", valid/all clusters=" << clusterValid[type] << "/" << clusterAll[type] << '\n';
  }
  return true;
}

REGISTER_SCRIPT("PathSegmentNNLS_AIinit", PathSegmentNNLS_AIinit);
