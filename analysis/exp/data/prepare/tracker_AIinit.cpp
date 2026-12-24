// 独立 Tracker 重建与三层对齐入口：
// 原始波形 -> 逐条峰值/CFD -> 成簇与电荷重心 -> 2D 局域击中 -> 粗/精对齐 -> 径迹拟合 -> TrackInfo.root
// 完全去除老框架的 DetectorFrame / AlgorithmFactory / DetectorFactory / IScript 壳子。

#include "solver/analysis_utils_AIinit.h"
#include "model/data_model_AIinit.h"
#include "solver/deconv_common_AIinit.h"
#include "io/exp_config_AIinit.h"
#include "geometry/plane_geometry_AIinit.h"
#include "io/raw_data_parser_AIinit.h"

#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <TDirectory.h>
#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <string>
#include <tuple>
#include <vector>

namespace {

// 单个 Tracker 平面在一帧事例中的重建结果（替代原 DetectorFrame）。
struct PlaneEvent {
  std::vector<StripHit> strips;
  std::vector<Cluster> clusters;
  std::vector<LocalHit> local_hits;
};

struct TrackerEvent {
  int event_id = 0;
  std::map<int, PlaneEvent> planes;  // det_id -> PlaneEvent
};

// ===== 1. 原始波形 -> StripHit（与原 WaveformProcessor::processWaveformDefault 等价） =====
StripHit ExtractTrackerStrip(const RawData& raw, double noise_th, const PlaneGeometry& g) {
  StripHit sh{};
  sh.isValid = true;
  sh.ID = raw.stripID;
  sh.type = raw.type;
  const size_t n_samples = raw.adc.size();
  if (n_samples == 0) {
    sh.isValid = false;
    return sh;
  }

  double peak_amp_d = -1.0;
  int peak_idx = -1;
  double min_adc = raw.adc[0];
  double max_adc = raw.adc[0];
  double induced_charge = 0.0;
  for (size_t i_t = 0; i_t < n_samples; ++i_t) {
    const double v = static_cast<double>(raw.adc[i_t]);
    if (v > peak_amp_d) {
      peak_amp_d = v;
      peak_idx = static_cast<int>(i_t);
    }
    if (v < min_adc) min_adc = v;
    if (v > max_adc) max_adc = v;
    if (v > 0.0) induced_charge += v;
  }

  const int peak_amp = static_cast<int>(std::round(peak_amp_d));
  if (peak_amp < noise_th || peak_idx <= 0 || peak_idx >= static_cast<int>(n_samples) - 1) {
    sh.isValid = false;
  }

  const double target_y = g.wf_cfd_fraction * peak_amp_d;
  if (target_y < min_adc || target_y > max_adc) sh.isValid = false;

  int crossing_idx = -1;
  for (int i_t = 1; i_t <= peak_idx; ++i_t) {
    if (raw.adc[i_t] >= target_y && raw.adc[i_t - 1] < target_y) {
      crossing_idx = i_t;
      break;
    }
  }
  if (crossing_idx == -1) sh.isValid = false;

  double fit_time = 0.0;
  if (sh.isValid) {
    const double y1 = raw.adc[crossing_idx - 1];
    const double y2 = raw.adc[crossing_idx];
    fit_time = (crossing_idx - 1) + (target_y - y1) / (y2 - y1);
  }

  sh.amp = peak_amp;
  sh.charge = induced_charge;
  sh.peakTime = static_cast<int>(peak_idx * g.wf_time_pitch);
  sh.time = fit_time * g.wf_time_pitch;
  if (g.wf_has_min_time && !(sh.time > g.wf_min_time)) sh.isValid = false;
  sh.baseline = 0;
  sh.isSaturated = (peak_amp > g.wf_saturation_level);
  return sh;
}

// ===== 2. StripHit -> Cluster + 电荷加权位置（与原 ClusterBuilder + ClusterReconstructor 等价） =====
std::vector<Cluster> BuildAndReconstructClusters(const std::vector<StripHit>& strips, const PlaneGeometry& g) {
  std::vector<Cluster> clusters;
  if (strips.empty()) return clusters;

  auto finalize_cluster = [&](Cluster& c) {
    if (c.stripHitIndices.empty()) return;
    c.size = static_cast<int>(c.stripHitIndices.size());
    c.range = strips[c.stripHitIndices.back()].ID - strips[c.stripHitIndices.front()].ID + 1;
    if (c.size < g.cl_min_size || c.size > g.cl_max_size) return;

    c.charge = 0.;
    c.maxAmp = 0.;
    c.time = std::numeric_limits<double>::max();
    double sum_pos_q = 0., sum_q = 0.;
    double sum_pos_amp = 0., sum_amp = 0.;
    for (int idx : c.stripHitIndices) {
      const auto& s = strips[idx];
      c.charge += s.charge;
      sum_q += s.charge;
      sum_pos_q += s.ID * s.charge;
      if (s.amp > c.maxAmp) c.maxAmp = s.amp;
      if (s.time < c.time) c.time = s.time;
      if (!s.isBadChannel) {
        sum_pos_amp += s.ID * s.amp;
        sum_amp += s.amp;
      }
    }
    if (g.cl_has_min_max_amp && !(c.maxAmp > g.cl_min_max_amp)) return;
    c.centroid = (sum_q > 0.) ? (sum_pos_q / sum_q) : 0.;
    c.pos = (sum_amp > 0.) ? (sum_pos_amp / sum_amp) : strips[c.stripHitIndices[c.size / 2]].ID;
    clusters.push_back(std::move(c));
  };

  std::vector<int> group;
  int cur_type = strips[0].type;
  bool is_bad = false;
  int bad_count = 0;

  for (size_t i = 0; i < strips.size(); ++i) {
    const auto& cur = strips[i];
    if (!cur.isValid) continue;
    bool end_cluster = false;
    if (!group.empty()) {
      const auto& prev = strips[group.back()];
      if (cur.type != cur_type) end_cluster = true;
      if (group.size() > 1 && bad_count > 0) is_bad = true;
      for (int sid = prev.ID + 1; sid < cur.ID; ++sid) {
        if (g.bad_mask && g.bad_mask->IsBad(cur.type, sid)) ++bad_count;
      }
      if (cur.ID > prev.ID + 1 + g.cl_max_gap + bad_count) end_cluster = true;
    }
    if (end_cluster) {
      Cluster c;
      c.type = cur_type;
      c.stripHitIndices = group;
      c.isBad = is_bad;
      finalize_cluster(c);
      group.clear();
      cur_type = cur.type;
      is_bad = false;
      bad_count = 0;
    }
    group.push_back(static_cast<int>(i));
  }
  if (!group.empty()) {
    Cluster c;
    c.type = cur_type;
    c.stripHitIndices = group;
    c.isBad = is_bad;
    finalize_cluster(c);
  }
  return clusters;
}

// ===== 3. X/Y Cluster -> 2D LocalHit（与原 Planar::CalcLocalHitsFromClusters 等价） =====
std::vector<LocalHit> BuildLocalHits(const std::vector<Cluster>& clusters, const PlaneGeometry& g) {
  std::vector<LocalHit> out;
  if (clusters.empty()) return out;

  std::vector<size_t> order(clusters.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return clusters[a].maxAmp > clusters[b].maxAmp; });

  std::map<int, std::vector<size_t>> by_type;
  for (size_t idx : order) by_type[clusters[idx].type].push_back(idx);

  if (g.readout_types.size() == 1) {
    const int t = g.readout_types[0];
    for (size_t idx : by_type[t]) {
      LocalHit lh;
      if (clusters[idx].isBad) lh.isValid = false;
      const double pos = clusters[idx].pos * g.readout_pitch.at(t);
      lh.localPos.SetXYZ(t == 0 ? pos : 0., t == 1 ? pos : 0., 0.);
      lh.clusterIndices.push_back(static_cast<int>(idx));
      out.push_back(std::move(lh));
    }
  } else if (g.readout_types.size() == 2) {
    const int t0 = g.readout_types[0];
    const int t1 = g.readout_types[1];
    for (size_t i0 : by_type[t0]) {
      for (size_t i1 : by_type[t1]) {
        LocalHit lh;
        if (clusters[i0].isBad || clusters[i1].isBad) lh.isValid = false;
        const double x = (t0 == 0 ? clusters[i0].pos * g.readout_pitch.at(t0)
                                  : clusters[i1].pos * g.readout_pitch.at(t1));
        const double y = (t0 == 0 ? clusters[i1].pos * g.readout_pitch.at(t1)
                                  : clusters[i0].pos * g.readout_pitch.at(t0));
        lh.localPos.SetXYZ(x, y, 0.);
        lh.clusterIndices = {static_cast<int>(i0), static_cast<int>(i1)};
        out.push_back(std::move(lh));
      }
    }
  }
  return out;
}

bool ReconstructTrackerPlane(const std::vector<RawData>& raw_list,
                             const std::map<int, std::vector<float>>* ped_by_type, const PlaneGeometry& g,
                             PlaneEvent& out) {
  if (raw_list.empty()) return false;
  out.strips.clear();
  out.strips.reserve(raw_list.size());
  for (size_t i = 0; i < raw_list.size(); ++i) {
    double noise_th = g.wf_noise_threshold;
    if (ped_by_type) {
      const auto it = ped_by_type->find(raw_list[i].type);
      if (it != ped_by_type->end()) {
        const int idx = raw_list[i].stripID - 1;
        if (idx >= 0 && idx < static_cast<int>(it->second.size()) && it->second[idx] > 0.f) {
          noise_th = static_cast<double>(it->second[idx]) * 3.0;
        }
      }
    }
    StripHit sh = ExtractTrackerStrip(raw_list[i], noise_th, g);
    sh.rawIndices = static_cast<int>(i);
    if (sh.isValid) out.strips.push_back(sh);
  }
  std::sort(out.strips.begin(), out.strips.end(), [](const StripHit& a, const StripHit& b) {
    return a.type != b.type ? a.type < b.type : a.ID < b.ID;
  });
  if (out.strips.empty()) return false;
  out.clusters = BuildAndReconstructClusters(out.strips, g);
  if (out.clusters.empty()) return false;
  out.local_hits = BuildLocalHits(out.clusters, g);
  return !out.local_hits.empty();
}

// ===== 4. 三层 Tracker 对齐与残差宽度估计 =====
std::map<int, std::pair<double, double>> ComputeTrackError(const std::vector<TrackerEvent>& events,
                                                           const std::vector<PlaneGeometry>& trackers, TFile& file) {
  std::map<int, std::vector<double>> res_x, res_y;
  for (const auto& e : events) {
    std::vector<GlobalHit> hits;
    hits.reserve(trackers.size());
    for (const auto& det : trackers) {
      hits.push_back(det.LocalToGlobal(e.planes.at(det.id).local_hits.at(0).localPos));
    }
    const Track t = AnalysisUtils::FitTrack(hits);
    for (size_t i = 0; i < trackers.size(); ++i) {
      const GlobalHit pred = trackers[i].CalcHitFromTrack(t);
      res_x[trackers[i].id].push_back(hits[i].X() - pred.X());
      res_y[trackers[i].id].push_back(hits[i].Y() - pred.Y());
    }
  }

  int idx = 0;
  std::string dir_name = "TrackError";
  while (file.GetDirectory(dir_name.c_str()) != nullptr) dir_name = "TrackError_" + std::to_string(++idx);
  file.mkdir(dir_name.c_str());
  file.cd(dir_name.c_str());

  std::map<int, std::pair<double, double>> sigmas;
  for (const auto& det : trackers) {
    const auto [xmin, xmax] = AnalysisUtils::GetRange(res_x[det.id]);
    TH1D hx(Form("hFinalResX_%d", det.id), Form("Tracker %d Final Residual X;#DeltaX [mm];Events", det.id), 200, xmin,
            xmax);
    for (double r : res_x[det.id]) hx.Fill(r);
    hx.Fit("gaus", "Q");
    hx.Write();
    sigmas[det.id].first = hx.GetFunction("gaus")->GetParameter(2);

    const auto [ymin, ymax] = AnalysisUtils::GetRange(res_y[det.id]);
    TH1D hy(Form("hFinalResY_%d", det.id), Form("Tracker %d Final Residual Y;#DeltaY [mm];Events", det.id), 200, ymin,
            ymax);
    for (double r : res_y[det.id]) hy.Fill(r);
    hy.Fit("gaus", "Q");
    hy.Write();
    sigmas[det.id].second = hy.GetFunction("gaus")->GetParameter(2);
  }
  return sigmas;
}

void AlignTrackers3Par(const std::vector<TrackerEvent>& events, std::vector<PlaneGeometry>& trackers) {
  constexpr int kParPerDet = 3;  // dx, dy, dRotZ
  const unsigned int n_par = static_cast<unsigned int>((trackers.size() - 1) * kParPerDet);
  auto* minim = ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad");
  minim->SetTolerance(0.00005);
  minim->SetPrintLevel(0);

  auto chi2 = [&](const double* par) {
    for (size_t i = 1; i < trackers.size(); ++i) {
      const TVector3 cur_p = trackers[i].AlignPos();
      const TVector3 cur_r = trackers[i].AlignRot();
      trackers[i].SetAlignment(par[(i - 1) * kParPerDet], par[(i - 1) * kParPerDet + 1], cur_p.Z(), cur_r.X(),
                               cur_r.Y(), par[(i - 1) * kParPerDet + 2]);
    }
    double sum = 0.;
    int n_evt = 0;
    for (const auto& e : events) {
      std::vector<GlobalHit> hits;
      hits.reserve(trackers.size());
      for (const auto& det : trackers) {
        hits.push_back(det.LocalToGlobal(e.planes.at(det.id).local_hits.at(0).localPos));
      }
      sum += AnalysisUtils::FitTrack(hits).chi2;
      ++n_evt;
    }
    return n_evt > 0 ? sum : 1e9;
  };

  ROOT::Math::Functor f(chi2, n_par);
  minim->SetFunction(f);
  for (size_t i = 1; i < trackers.size(); ++i) {
    const int tid = trackers[i].id;
    const bool fix_end = (trackers.size() >= 3 && i == trackers.size() - 1);
    if (fix_end) {
      minim->SetFixedVariable((i - 1) * kParPerDet, Form("dx_%d", tid), trackers[i].AlignPos().X());
      minim->SetFixedVariable((i - 1) * kParPerDet + 1, Form("dy_%d", tid), trackers[i].AlignPos().Y());
      minim->SetFixedVariable((i - 1) * kParPerDet + 2, Form("dRotZ_%d", tid), trackers[i].AlignRot().Z());
    } else {
      minim->SetVariable((i - 1) * kParPerDet, Form("dx_%d", tid), trackers[i].AlignPos().X(), 0.001);
      minim->SetVariable((i - 1) * kParPerDet + 1, Form("dy_%d", tid), trackers[i].AlignPos().Y(), 0.001);
      minim->SetVariable((i - 1) * kParPerDet + 2, Form("dRotZ_%d", tid), trackers[i].AlignRot().Z(), 0.001);
    }
  }

  minim->Minimize();
  const double* par = minim->X();
  if (par) {
    bool finite = true;
    for (unsigned int k = 0; k < n_par; ++k) finite = finite && std::isfinite(par[k]);
    if (finite) {
      for (size_t i = 1; i < trackers.size(); ++i) {
        const TVector3 cur_p = trackers[i].AlignPos();
        const TVector3 cur_r = trackers[i].AlignRot();
        trackers[i].SetAlignment(par[(i - 1) * 3], par[(i - 1) * 3 + 1], cur_p.Z(), cur_r.X(), cur_r.Y(),
                                 par[(i - 1) * 3 + 2]);
      }
    }
  }
  delete minim;
}

std::map<int, std::pair<double, double>> RunTrackerAlignment(const std::vector<TrackerEvent>& events,
                                                             std::vector<PlaneGeometry>& trackers, TFile& file) {
  std::vector<TrackerEvent> single;
  single.reserve(events.size());
  for (const auto& evt : events) {
    bool ok = true;
    for (const auto& det : trackers) {
      const auto& pe = evt.planes.at(det.id);
      for (int type : det.readout_types) {
        int n_above = 0;
        bool has_bad = false;
        for (const auto& cl : pe.clusters) {
          if (cl.type == type && cl.maxAmp > 75.) {
            ++n_above;
            if (cl.isBad) {
              has_bad = true;
              break;
            }
          }
        }
        if (n_above != 1 || has_bad) {
          ok = false;
          break;
        }
      }
      if (!ok) break;
    }
    if (ok) single.push_back(evt);
  }
  std::cout << "[TrackerAlign] Found " << single.size() << " single-hit events.\n";

  // 粗对齐（高斯均值平移）
  std::map<int, std::vector<double>> res_x, res_y;
  for (const auto& evt : single) {
    const GlobalHit ref = trackers[0].LocalToGlobal(evt.planes.at(trackers[0].id).local_hits.at(0).localPos);
    for (size_t i = 1; i < trackers.size(); ++i) {
      const GlobalHit hit = trackers[i].LocalToGlobal(evt.planes.at(trackers[i].id).local_hits.at(0).localPos);
      res_x[trackers[i].id].push_back(hit.X() - ref.X());
      res_y[trackers[i].id].push_back(hit.Y() - ref.Y());
    }
  }
  TDirectory* dir_coarse = file.mkdir("CoarseAlignment");
  for (size_t i = 1; i < trackers.size(); ++i) {
    const int tid = trackers[i].id;
    const auto [xmin, xmax] = AnalysisUtils::GetRange(res_x[tid]);
    TH1D hx(Form("hResX_%d", tid), Form("Tracker %d Residual X;#DeltaX [mm];Events", tid), 200, xmin, xmax);
    for (double r : res_x[tid]) hx.Fill(r);
    hx.Fit("gaus", "Q");
    dir_coarse->WriteTObject(&hx);
    const double dx = hx.GetFunction("gaus")->GetParameter(1);

    const auto [ymin, ymax] = AnalysisUtils::GetRange(res_y[tid]);
    TH1D hy(Form("hResY_%d", tid), Form("Tracker %d Residual Y;#DeltaY [mm];Events", tid), 200, ymin, ymax);
    for (double r : res_y[tid]) hy.Fill(r);
    hy.Fit("gaus", "Q");
    dir_coarse->WriteTObject(&hy);
    const double dy = hy.GetFunction("gaus")->GetParameter(1);

    trackers[i].SetAlignment(-dx, -dy, 0., 0., 0., 0.);
  }

  AlignTrackers3Par(single, trackers);
  const auto sigma1 = ComputeTrackError(single, trackers, file);

  // 3 sigma 筛选后二次精对齐
  std::vector<TrackerEvent> filtered;
  filtered.reserve(single.size());
  for (const auto& evt : single) {
    std::vector<GlobalHit> hits;
    hits.reserve(trackers.size());
    for (const auto& det : trackers) hits.push_back(det.LocalToGlobal(evt.planes.at(det.id).local_hits.at(0).localPos));
    const Track t = AnalysisUtils::FitTrack(hits);
    bool good = true;
    for (size_t i = 0; i < trackers.size(); ++i) {
      const GlobalHit pred = trackers[i].CalcHitFromTrack(t);
      if (std::fabs(hits[i].X() - pred.X()) > 3. * sigma1.at(trackers[i].id).first ||
          std::fabs(hits[i].Y() - pred.Y()) > 3. * sigma1.at(trackers[i].id).second) {
        good = false;
        break;
      }
    }
    if (good) filtered.push_back(evt);
  }
  AlignTrackers3Par(filtered, trackers);
  const auto final_sigma = ComputeTrackError(filtered, trackers, file);
  for (const auto& det : trackers) {
    const TVector3 p = det.Pos(), r = det.Rot();
    std::cout << "  " << det.name << " (ID=" << det.id << "): pos=[" << std::fixed << std::setprecision(5) << p.X()
              << ", " << p.Y() << ", " << p.Z() << "], rot=[" << r.X() << ", " << r.Y() << ", " << r.Z() << "]\n";
  }
  return final_sigma;
}

std::tuple<Track, std::map<int, int>, bool> FindBestTrack(
    const TrackerEvent& evt, const std::vector<PlaneGeometry>& trackers,
    const std::map<int, std::pair<double, double>>& sigma_map) {
  std::vector<std::pair<size_t, size_t>> counts;
  for (size_t i = 0; i < trackers.size(); ++i) {
    counts.emplace_back(evt.planes.at(trackers[i].id).local_hits.size(), i);
  }
  std::sort(counts.begin(), counts.end());
  const size_t idx1 = counts[0].second;
  const size_t idx2 = counts[1].second;
  const auto& det1 = trackers[idx1];
  const auto& det2 = trackers[idx2];
  const auto& hits1 = evt.planes.at(det1.id).local_hits;
  const auto& hits2 = evt.planes.at(det2.id).local_hits;

  std::vector<Track> cand_tracks;
  std::vector<std::map<int, int>> cand_indices;
  for (size_t i1 = 0; i1 < hits1.size(); ++i1) {
    for (size_t i2 = 0; i2 < hits2.size(); ++i2) {
      if (!hits1[i1].isValid || !hits2[i2].isValid) continue;
      const Track seed_track = AnalysisUtils::FitTrack({det1.LocalToGlobal(hits1[i1].localPos),
                                                        det2.LocalToGlobal(hits2[i2].localPos)});
      std::map<int, int> chosen{{det1.id, static_cast<int>(i1)}, {det2.id, static_cast<int>(i2)}};
      bool all_valid = true;

      for (size_t i = 0; i < trackers.size(); ++i) {
        if (i == idx1 || i == idx2) continue;
        const auto& det_t = trackers[i];
        const GlobalHit pred = det_t.CalcHitFromTrack(seed_track);

        const double alpha = (det_t.Pos().Z() - det1.Pos().Z()) / (det2.Pos().Z() - det1.Pos().Z());
        const auto [s1x, s1y] = sigma_map.at(det1.id);
        const auto [s2x, s2y] = sigma_map.at(det2.id);
        const auto [stx, sty] = sigma_map.at(det_t.id);
        const double sx = std::sqrt((1. - alpha) * (1. - alpha) * s1x * s1x + alpha * alpha * s2x * s2x + stx * stx);
        const double sy = std::sqrt((1. - alpha) * (1. - alpha) * s1y * s1y + alpha * alpha * s2y * s2y + sty * sty);

        const auto& hits_t = evt.planes.at(det_t.id).local_hits;
        double min_dist = std::numeric_limits<double>::infinity();
        int best_j = -1;
        for (size_t j = 0; j < hits_t.size(); ++j) {
          if (!hits_t[j].isValid) continue;
          const GlobalHit gh = det_t.LocalToGlobal(hits_t[j].localPos);
          const double d = std::hypot((gh.X() - pred.X()) / sx, (gh.Y() - pred.Y()) / sy);
          if (d < min_dist) {
            min_dist = d;
            best_j = static_cast<int>(j);
          }
        }
        if (min_dist > 10.0 || best_j < 0) {
          all_valid = false;
          break;
        }
        chosen[det_t.id] = best_j;
      }

      if (all_valid) {
        std::vector<GlobalHit> all_hits;
        all_hits.reserve(trackers.size());
        for (const auto& det : trackers) {
          all_hits.push_back(det.LocalToGlobal(evt.planes.at(det.id).local_hits[chosen[det.id]].localPos));
        }
        cand_tracks.push_back(AnalysisUtils::FitTrack(all_hits));
        cand_indices.push_back(std::move(chosen));
      }
    }
  }

  if (cand_tracks.empty()) return {Track{}, {}, false};
  for (auto& t : cand_tracks) t.chi2 /= static_cast<double>(trackers.size() - 2);
  const auto best_it = std::min_element(cand_tracks.begin(), cand_tracks.end(),
                                        [](const Track& a, const Track& b) { return a.chi2 < b.chi2; });
  const size_t best_idx = static_cast<size_t>(best_it - cand_tracks.begin());
  return {cand_tracks[best_idx], cand_indices[best_idx], true};
}

}  // namespace

int main(int argc, char* argv[]) {
  if (argc != 3) {
    std::cerr << "Usage: " << argv[0] << " <config_json> <output_dir>\n";
    return 1;
  }

  exp_reco::RunContext ctx;
  if (!exp_reco::LoadRunContext(argv[1], argv[2], "TrackAnalysis", ctx)) return 1;
  auto parser = DeconvCommon::OpenRawParser(ctx);
  if (!parser) return 1;

  std::vector<PlaneGeometry> trackers = ctx.CopyPlanesByRole(PlaneGeometry::Role::Tracker);
  std::sort(trackers.begin(), trackers.end(),
            [](const PlaneGeometry& a, const PlaneGeometry& b) { return a.id < b.id; });
  if (trackers.size() < 3) {
    std::cerr << "[exp_tracker] Need at least 3 trackers.\n";
    return 1;
  }

  const bool save_val = ctx.step_json.value("saveValidationData", true);
  const int progress_interval = ctx.step_json.value("progressInterval", 10000);

  std::map<int, std::map<int, std::vector<float>>> ped_by_det;
  for (const auto& det : trackers) {
    for (int type : det.readout_types) ped_by_det[det.id][type] = parser->GetPedstd(det.id, type);
  }

  // ===== 1. 事例循环：重建全部 Tracker 平面 =====
  const Long64_t total = parser->GetTotalEvents();
  std::vector<TrackerEvent> events;
  events.reserve(static_cast<size_t>(total));
  for (Long64_t i_evt = 0; i_evt < total; ++i_evt) {
    if (progress_interval > 0 && (i_evt % progress_interval == 0 || i_evt == total - 1)) {
      std::cout << "\r[exp_tracker] Processed " << (i_evt + 1) << "/" << total << std::flush;
    }
    const auto raw_map = parser->LoadEvent(static_cast<int>(i_evt));
    if (raw_map.empty()) continue;

    TrackerEvent evt;
    evt.event_id = static_cast<int>(i_evt);
    bool valid = true;
    for (const auto& det : trackers) {
      const auto raw_it = raw_map.find(det.id);
      if (raw_it == raw_map.end()) {
        valid = false;
        break;
      }
      PlaneEvent pe;
      if (!ReconstructTrackerPlane(raw_it->second, &ped_by_det[det.id], det, pe)) {
        valid = false;
        break;
      }
      evt.planes[det.id] = std::move(pe);
    }
    if (valid) events.push_back(std::move(evt));
  }
  std::cout << "\n[exp_tracker] Valid events: " << events.size() << '\n';
  if (events.empty()) return 1;

  // ===== 2. 三层 Tracker 对齐与写出 TrackInfo.root =====
  const std::string out_path = exp_reco::ResolveOutputPath(ctx.output_dir, "TrackInfo.root");
  TFile out_file(out_path.c_str(), "RECREATE");
  if (out_file.IsZombie()) return 1;

  const auto sigma_map = RunTrackerAlignment(events, trackers, out_file);
  out_file.cd();

  int event_id = 0;
  Track track{};
  double t0 = 0.;
  TTree t_tracks("Tracks", "Track info");
  t_tracks.Branch("eventID", &event_id);
  t_tracks.Branch("track", &track);
  t_tracks.Branch("t0", &t0);

  std::unique_ptr<TTree> t_val;
  int det_id = 0;
  double res_x = 0., res_y = 0., hit_x = 0., hit_y = 0.;
  std::vector<int> cluster_indices;
  std::vector<StripHit> strip_hits;
  std::vector<Cluster> clusters;
  if (save_val) {
    t_val = std::make_unique<TTree>("TrackerValidation", "Tracker QA");
    t_val->Branch("eventID", &event_id);
    t_val->Branch("detID", &det_id);
    t_val->Branch("resX", &res_x);
    t_val->Branch("resY", &res_y);
    t_val->Branch("hitX", &hit_x);
    t_val->Branch("hitY", &hit_y);
    t_val->Branch("clusterIndices", &cluster_indices);
    t_val->Branch("stripHits", &strip_hits);
    t_val->Branch("clusters", &clusters);
  }

  int saved = 0;
  for (const auto& evt : events) {
    auto [best_track, hit_indices, ok] = FindBestTrack(evt, trackers, sigma_map);
    if (!ok) continue;
    event_id = evt.event_id;
    std::vector<double> t0_vec;
    for (const auto& det : trackers) {
      const auto& pe = evt.planes.at(det.id);
      for (const auto& cl : pe.clusters) t0_vec.push_back(cl.time);
      if (t_val) {
        det_id = det.id;
        strip_hits = pe.strips;
        clusters = pe.clusters;
        const LocalHit& lh = pe.local_hits[hit_indices.at(det.id)];
        const TVector3 pred_l = det.GlobalToLocal(det.CalcHitFromTrack(best_track));
        hit_x = lh.localPos.X();
        hit_y = lh.localPos.Y();
        cluster_indices = lh.clusterIndices;
        res_x = hit_x - pred_l.X();
        res_y = hit_y - pred_l.Y();
        t_val->Fill();
      }
    }
    track = best_track;
    t0 = t0_vec.empty() ? 0. : t0_vec[0];
    t_tracks.Fill();
    ++saved;
  }

  out_file.cd();
  t_tracks.Write();
  t_tracks.SetDirectory(nullptr);
  if (t_val) {
    t_val->Write();
    t_val->SetDirectory(nullptr);
  }
  out_file.Close();
  std::cout << "[exp_tracker] Saved " << saved << " tracks -> " << out_path << '\n';
  return 0;
}
