#include "solver/crossing_template_AIinit.h"

#include <TFile.h>
#include <TParameter.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <iostream>

namespace {
constexpr int kNSimRaw = 1400;
constexpr double kSimDtNs = 0.5;
constexpr double kBinMinMm = -0.40;
}  // namespace

size_t CrossingSubZTemplate::CellOffset(int axis, int layer, int subz, int ix, int iy) const {
  const size_t n = static_cast<size_t>(nXYBins);
  const size_t cell = (((static_cast<size_t>(layer) * kNSubZ + subz) * n + ix) * n + iy);
  return cell * static_cast<size_t>(fitPoints[axis]);
}

void CrossingSubZTemplate::ConvolveAndSample(const double* raw_current, int n_pts, int stride, double shaper_tau_ns,
                                             double sign, double* out) {
  // O(N) 递推实现一阶单极 shaper：h_1(t; tau) = e * (t/tau) * exp(-t/tau)
  const int max_idx = (n_pts - 1) * stride;
  const double r = std::exp(-kSimDtNs / shaper_tau_ns);
  const double scale = sign * kSimDtNs * std::exp(1.0) * (kSimDtNs / shaper_tau_ns);
  double a = 0., b = 0.;
  int next_p = 0;
  for (int k = 0; k <= max_idx; ++k) {
    if (k > 0) {
      a = r * (a + raw_current[k - 1]);
      b = r * b + a;
    }
    if (k == next_p * stride) {
      out[next_p] = scale * b;
      ++next_p;
    }
  }
}

bool CrossingSubZTemplate::LoadAndConvolve(const std::string& path, double shaper_tau_ns,
                                           const int (&points)[kDirections], double sample_interval_ns) {
  if (!(shaper_tau_ns > 0.) || !(sample_interval_ns > 0.)) return false;
  const int stride = static_cast<int>(std::llround(sample_interval_ns / kSimDtNs));
  if (stride <= 0 || std::fabs(stride * kSimDtNs - sample_interval_ns) > 1e-9) {
    std::cerr << "[CrossingTemplate] sampleIntervalNs must be an integer multiple of 0.5 ns.\n";
    return false;
  }
  const int max_pts = std::max(points[0], points[1]);
  if (max_pts <= 0 || (max_pts - 1) * stride >= kNSimRaw) {
    std::cerr << "[CrossingTemplate] fit_point exceeds 0.5 ns template window.\n";
    return false;
  }
  fitPoints[0] = points[0];
  fitPoints[1] = points[1];

  if (path.find("TODO_") != std::string::npos) {
    std::cerr << "[CrossingTemplate] Placeholder path: " << path << '\n';
    return false;
  }
  TFile file(path.c_str(), "READ");
  if (file.IsZombie()) {
    std::cerr << "[CrossingTemplate] Cannot open " << path << '\n';
    return false;
  }
  auto* tree = file.Get<TTree>("templates");
  if (!tree) {
    std::cerr << "[CrossingTemplate] Missing templates tree in " << path << '\n';
    return false;
  }

  // 新表格式（build_AIinit.C）：每层 1 条 entry，含 z[6] 与 current[2][5][n][n][1400]
  if (tree->GetBranch("current")) {
    auto* width_param = file.Get<TParameter<int>>("width_um");
    auto* xy_edges = file.Get<TVectorD>("xy_edges_mm");
    if (!width_param || !xy_edges || width_param->GetVal() <= 0 || 800 % width_param->GetVal() != 0) return false;
    nXYBins = 800 / width_param->GetVal();
    if (xy_edges->GetNrows() != nXYBins + 1 || tree->GetEntries() != kNLayers) return false;
    binWidthMm = width_param->GetVal() / 1000.0;
    binCenters.resize(nXYBins);
    for (int i = 0; i < nXYBins; ++i) binCenters[i] = 0.5 * ((*xy_edges)[i] + (*xy_edges)[i + 1]);
    for (int ax = 0; ax < kDirections; ++ax) {
      flatWaves[ax].assign(static_cast<size_t>(kNLayers) * kNSubZ * nXYBins * nXYBins * fitPoints[ax], 0.);
    }

    int layer = 0;
    double z_edges[kNSubZ + 1]{};
    const size_t layer_cells = static_cast<size_t>(kDirections) * kNSubZ * nXYBins * nXYBins;
    std::vector<double> current_buf(layer_cells * kNSimRaw);
    tree->SetBranchStatus("*", 0);
    for (const char* name : {"layer", "z", "current"}) tree->SetBranchStatus(name, 1);
    if (tree->SetBranchAddress("layer", &layer) < 0 || tree->SetBranchAddress("z", z_edges) < 0 ||
        tree->SetBranchAddress("current", current_buf.data()) < 0) {
      return false;
    }

    bool seen[kNLayers]{};
    for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry) {
      if (tree->GetEntry(entry) <= 0 || layer < 0 || layer >= kNLayers) return false;
      seen[layer] = true;
      tierLower[layer] = z_edges[0];
      tierUpper[layer] = z_edges[kNSubZ];
      for (int ax = 0; ax < kDirections; ++ax) {
        const double sign = (ax == 1) ? -1.0 : 1.0;
        for (int sz = 0; sz < kNSubZ; ++sz) {
          for (int ix = 0; ix < nXYBins; ++ix) {
            for (int iy = 0; iy < nXYBins; ++iy) {
              const size_t src_cell = (((static_cast<size_t>(ax) * kNSubZ + sz) * nXYBins + ix) * nXYBins + iy);
              ConvolveAndSample(current_buf.data() + src_cell * kNSimRaw, fitPoints[ax], stride, shaper_tau_ns, sign,
                                flatWaves[ax].data() + CellOffset(ax, layer, sz, ix, iy));
            }
          }
        }
      }
    }
    for (int l = 0; l < kNLayers; ++l) {
      if (!seen[l]) return false;
    }
    return true;
  }

  // 兼容旧表格式（10x10 网格，正极性）
  nXYBins = 10;
  binWidthMm = 0.08;
  binCenters.resize(nXYBins);
  for (int i = 0; i < nXYBins; ++i) binCenters[i] = kBinMinMm + (i + 0.5) * binWidthMm;
  if (tree->GetEntries() != kDirections * kNLayers * kNSubZ * nXYBins * nXYBins) return false;
  for (int ax = 0; ax < kDirections; ++ax) {
    flatWaves[ax].assign(static_cast<size_t>(kNLayers) * kNSubZ * nXYBins * nXYBins * fitPoints[ax], 0.);
  }

  int axis = 0, layer = 0, subz = 0, ix = 0, iy = 0, support = 0;
  double z_low = 0., z_high = 0.;
  double aligned[kNSimRaw]{};
  tree->SetBranchStatus("*", 0);
  for (const char* name : {"axis", "layer", "subz", "ix", "iy", "support", "z_low_mm", "z_high_mm", "aligned"}) {
    tree->SetBranchStatus(name, 1);
  }
  if (tree->SetBranchAddress("axis", &axis) < 0 || tree->SetBranchAddress("layer", &layer) < 0 ||
      tree->SetBranchAddress("subz", &subz) < 0 || tree->SetBranchAddress("ix", &ix) < 0 ||
      tree->SetBranchAddress("iy", &iy) < 0 || tree->SetBranchAddress("support", &support) < 0 ||
      tree->SetBranchAddress("z_low_mm", &z_low) < 0 || tree->SetBranchAddress("z_high_mm", &z_high) < 0 ||
      tree->SetBranchAddress("aligned", aligned) < 0) {
    return false;
  }

  bool bound_init[kNLayers]{};
  for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry) {
    if (tree->GetEntry(entry) <= 0) return false;
    if (axis < 0 || axis >= kDirections || layer < 0 || layer >= kNLayers || subz < 0 || subz >= kNSubZ || ix < 0 ||
        ix >= nXYBins || iy < 0 || iy >= nXYBins || support != 1) {
      return false;
    }
    if (!bound_init[layer]) {
      tierLower[layer] = z_low;
      tierUpper[layer] = z_high;
      bound_init[layer] = true;
    }
    ConvolveAndSample(aligned, fitPoints[axis], stride, shaper_tau_ns, 1.0,
                      flatWaves[axis].data() + CellOffset(axis, layer, subz, ix, iy));
  }
  return true;
}

void CrossingSubZTemplate::Eval(int axis, int layer, double du, double dv, double z, std::vector<double>& out) const {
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
    i0 = std::max(0, std::min(nXYBins - 2, static_cast<int>(std::floor(pos))));
    i1 = i0 + 1;
    t = pos - i0;
  };

  int ix0 = 0, ix1 = 0, iy0 = 0, iy1 = 0;
  double tx = 0., ty = 0.;
  locate(dx, ix0, ix1, tx);
  locate(dy, iy0, iy1, ty);

  const double z_low = tierLower[layer];
  const double dz = (tierUpper[layer] - z_low) / kNSubZ;
  const double sz_pos = (z - (z_low + 0.5 * dz)) / dz;
  int sz0 = 0, sz1 = 0;
  double tz = 0.;
  if (sz_pos <= 0.) {
    sz0 = sz1 = 0;
  } else if (sz_pos >= kNSubZ - 1) {
    sz0 = sz1 = kNSubZ - 1;
  } else {
    sz0 = static_cast<int>(std::floor(sz_pos));
    sz1 = sz0 + 1;
    tz = sz_pos - sz0;
  }

  const int n_pts = fitPoints[axis];
  out.resize(n_pts);
  std::fill(out.begin(), out.end(), 0.);
  const double wx[2] = {1. - tx, tx};
  const double wy[2] = {1. - ty, ty};
  const double wz[2] = {1. - tz, tz};
  const int ix_arr[2] = {ix0, ix1};
  const int iy_arr[2] = {iy0, iy1};
  const int sz_arr[2] = {sz0, sz1};
  for (int iz = 0; iz < 2; ++iz) {
    for (int jx = 0; jx < 2; ++jx) {
      for (int jy = 0; jy < 2; ++jy) {
        const double w = wz[iz] * wx[jx] * wy[jy];
        if (w == 0.) continue;
        const double* cell = flatWaves[axis].data() + CellOffset(axis, layer, sz_arr[iz], ix_arr[jx], iy_arr[jy]);
        for (int k = 0; k < n_pts; ++k) out[k] += w * cell[k];
      }
    }
  }
}
