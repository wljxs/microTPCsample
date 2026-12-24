#include "solver/deconv_common_AIinit.h"

#include "solver/analysis_utils_AIinit.h"

#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <unordered_set>

namespace DeconvCommon {

// 与运行脚本保持相同默认值，单步运行不根据目录中残留的文件猜测方法。
const std::string& CommonConfig::ReconstructionInput() const {
  const char* mode = std::getenv("USE_PATHSEG");
  return mode && std::string(mode) == "0" ? deconvFile : pathSegDeconvFile;
}

CommonConfig LoadCommonConfig(const exp_reco::RunContext& ctx) {
  CommonConfig cfg;
  cfg.merged = exp_reco::MergeDeconvConfig(ctx.root_json, ctx.step_json);
  cfg.trackFile = cfg.merged.value("trackFile", cfg.trackFile);
  cfg.matrixFile = cfg.merged.value("matrixFile", cfg.matrixFile);
  // 每个产物由生成它的阶段命名，所有下游读取同一份路径配置。
  const auto output = [&](const char* type, const char* key, const std::string& fallback) {
    std::string name = ctx.root_json.contains("deconvCommon")
                           ? ctx.root_json.at("deconvCommon").value(key, fallback) : fallback;
    if (ctx.root_json.contains("scripts")) {
      for (const auto& step : ctx.root_json.at("scripts")) {
        if (step.value("type", "") == type && step.contains("config"))
          name = step.at("config").value(key, name);
      }
    }
    return name;
  };
  cfg.delayMapFile = output("DeconvDelayScript_AIinit", "delayMapFile", cfg.delayMapFile);
  cfg.deconvFile = output("DeconvNNLSScript_AIinit", "deconvFile", cfg.deconvFile);
  cfg.pathSegDeconvFile = output("PathSegmentNNLS_AIinit", "pathSegDeconvFile", cfg.pathSegDeconvFile);
  cfg.alignedFile = output("DeconvAlignScript_AIinit", "alignedFile", cfg.alignedFile);
  cfg.analysisFile = output("DeconvTrackScript_AIinit", "analysisFile", cfg.analysisFile);
  cfg.plotFile = output("DeconvPlotScript_AIinit", "plotFile", cfg.plotFile);
  cfg.useScintillatorT1 = cfg.merged.value("useScintillatorT1", cfg.useScintillatorT1);
  cfg.waveformScale = cfg.merged.value("waveformScale", cfg.waveformScale);
  cfg.electronicsSampleInterval = cfg.merged.value("electronicsSampleInterval", cfg.electronicsSampleInterval);
  cfg.maxEvents = cfg.merged.value("maxEvents", cfg.maxEvents);
  cfg.cuts.LoadFromJson(cfg.merged);
  return cfg;
}

std::unique_ptr<RawDataParser> OpenRawParser(const exp_reco::RunContext& ctx) {
  if (ctx.raw_file.empty()) {
    std::cerr << "[exp] rawFile is empty in config: " << ctx.config_path << '\n';
    return nullptr;
  }
  std::unordered_set<int> valid_ids;
  for (const auto& plane : ctx.planes) valid_ids.insert(plane.id);
  auto parser = std::make_unique<RawDataParser>(ctx.raw_file, ctx.use_raw_strip_mapping, ctx.geometry_map_file,
                                                std::move(valid_ids));
  if (!parser->Initialize()) return nullptr;
  return parser;
}

bool LoadResponseMatrices(const std::string& matrix_file_path, double sample_interval, double waveform_scale,
                          DeconvCuts& cuts, Eigen::MatrixXd (&response)[kDirections]) {
  TFile matrix_file(matrix_file_path.c_str(), "READ");
  auto* matrix_tree = matrix_file.Get<TTree>("matrix_tree");
  if (!matrix_tree || matrix_tree->GetEntries() < 2 || !matrix_tree->GetBranch("t") ||
      !matrix_tree->GetBranch("sigx_conv") || !matrix_tree->GetBranch("sigy_conv") ||
      !matrix_tree->GetBranch("templateZ")) {
    std::cerr << "[DeconvCommon] Invalid matrix " << matrix_file_path << '\n';
    return false;
  }

  cuts.n_tier = static_cast<int>(matrix_tree->GetEntries());
  const int max_fit_points = std::max(cuts.fit_point[0], cuts.fit_point[1]);
  std::vector<double>* time = nullptr;
  std::vector<double>* signal[kDirections]{nullptr, nullptr};
  double template_z = 0.;
  matrix_tree->SetBranchAddress("t", &time);
  matrix_tree->SetBranchAddress("sigx_conv", &signal[0]);
  matrix_tree->SetBranchAddress("sigy_conv", &signal[1]);
  matrix_tree->SetBranchAddress("templateZ", &template_z);

  std::vector<std::vector<double>> templates[kDirections];
  cuts.z_vec.clear();
  for (int tier = 0; tier < cuts.n_tier; ++tier) {
    matrix_tree->GetEntry(tier);
    if (!time || !signal[0] || !signal[1] || time->size() != signal[0]->size() || time->size() != signal[1]->size() ||
        time->empty() || time->back() < (max_fit_points - 1) * sample_interval) {
      std::cerr << "[DeconvCommon] Invalid matrix tier " << tier << '\n';
      return false;
    }
    cuts.z_vec.push_back(template_z);
    for (int type = 0; type < kDirections; ++type) {
      std::vector<double> tier_resp(cuts.fit_point[type]);
      for (int i_t = 0; i_t < cuts.fit_point[type]; ++i_t) {
        tier_resp[i_t] = AnalysisUtils::InterpolateSignal(*time, *signal[type], i_t * sample_interval) * waveform_scale;
        if (type == 1) tier_resp[i_t] = -tier_resp[i_t];
      }
      templates[type].push_back(std::move(tier_resp));
    }
  }

  std::cout << "[DeconvCommon] Loaded " << cuts.n_tier << " response tiers; z [mm]:";
  for (double z : cuts.z_vec) std::cout << ' ' << z;
  std::cout << '\n';

  for (int type = 0; type < kDirections; ++type) {
    response[type] = AnalysisUtils::DeconvBaseMatrix(templates[type], cuts.fit_point[type]);
  }
  return true;
}

bool LoadDeconvPedestals(RawDataParser& parser, const std::vector<const PlaneGeometry*>& detectors,
                         std::map<int, std::map<int, std::vector<float>>>& pedestal) {
  if (detectors.empty()) return false;
  pedestal.clear();
  for (const auto* det : detectors) {
    if (!det) continue;
    for (int type : det->readout_types) {
      pedestal[det->id][type] = parser.GetPedstd(det->id, type);
    }
  }
  return true;
}

bool LoadEventTimeShifts(RawDataParser& parser, std::vector<double>& event_time_shift) {
  const auto timings = parser.LoadScintillatorTimings();
  if (timings.size() != static_cast<size_t>(parser.GetTotalEvents())) {
    std::cerr << "[DeconvCommon] t1 branch missing or misaligned.\n";
    return false;
  }
  event_time_shift.assign(timings.size(), std::numeric_limits<double>::quiet_NaN());
  long long usable = 0;
  for (size_t i_evt = 0; i_evt < timings.size(); ++i_evt) {
    if (!std::isfinite(timings[i_evt].t1)) continue;
    event_time_shift[i_evt] = timings[i_evt].t1;
    ++usable;
  }
  std::cout << "[DeconvCommon] Scintillator t1: " << usable << "/" << event_time_shift.size()
            << " usable events [ns].\n";
  return true;
}

bool LoadDelayMap(const std::string& delay_file, std::array<std::array<double, kStrips>, kDirections>& delay_map) {
  TFile file(delay_file.c_str(), "READ");
  if (file.IsZombie()) {
    std::cerr << "[DeconvCommon] Cannot open delay map file " << delay_file << '\n';
    return false;
  }
  for (int type = 0; type < kDirections; ++type) {
    const char dir = type == 0 ? 'X' : 'Y';
    auto* hist = file.Get<TH1D>(Form("delayMap%c", dir));
    if (!hist || hist->GetNbinsX() != kStrips) {
      std::cerr << "[DeconvCommon] Missing or invalid delayMap" << dir << " in " << delay_file << '\n';
      return false;
    }
    for (int i_s = 0; i_s < kStrips; ++i_s) {
      delay_map[type][i_s] = hist->GetBinContent(i_s + 1);
    }
  }
  return true;
}

std::array<int, kDirections> LoadOptionalFitPointPair(const nlohmann::json& merged, const char* key) {
  std::array<int, kDirections> out{0, 0};
  if (!merged.contains(key)) return out;
  const auto& v = merged.at(key);
  if (v.is_number_integer()) {
    const int n = v.get<int>();
    out = {n, n};
  } else if (v.is_array() && v.size() == 2) {
    out = {v[0].get<int>(), v[1].get<int>()};
  }
  return out;
}

ClusterTrack FitChargeWeightedTrack(const std::vector<double>& pos_mm, const std::vector<double>& tier_charge,
                                    const std::vector<double>& z_vec, double z_ref) {
  ClusterTrack track;
  constexpr double kTiny = 1e-12;
  const int n_tier = static_cast<int>(std::min({pos_mm.size(), tier_charge.size(), z_vec.size()}));
  double sw = 0., sz = 0., sp = 0., szz = 0., szp = 0.;
  int n_used = 0;
  for (int tier = 0; tier < n_tier; ++tier) {
    const double p = pos_mm[tier];
    const double z = z_vec[tier];
    const double w = tier_charge[tier];
    if (!std::isfinite(p) || !std::isfinite(z) || !(w > kTiny)) continue;
    const double dz = z - z_ref;
    sw += w;
    sz += w * dz;
    sp += w * p;
    szz += w * dz * dz;
    szp += w * dz * p;
    ++n_used;
  }
  if (n_used < 2 || !(sw > kTiny)) return track;
  const double det = sw * szz - sz * sz;
  if (!(std::fabs(det) > kTiny)) return track;

  const double mid = (szz * sp - sz * szp) / det;
  const double slope = (sw * szp - sz * sp) / det;
  if (!std::isfinite(mid) || !std::isfinite(slope)) return track;

  double chi2 = 0.;
  for (int tier = 0; tier < n_tier; ++tier) {
    const double p = pos_mm[tier];
    const double z = z_vec[tier];
    const double w = tier_charge[tier];
    if (!std::isfinite(p) || !std::isfinite(z) || !(w > kTiny)) continue;
    const double r = p - (mid + slope * (z - z_ref));
    chi2 += w * r * r;
  }

  track.nLayers = n_used;
  track.ndf = n_used - 2;
  track.k = slope;
  track.b = mid - slope * z_ref;
  track.microTPCposition = mid;
  track.chi2 = chi2;
  track.chi2_re = track.ndf > 0 ? chi2 / track.ndf : std::numeric_limits<double>::infinity();
  track.isValid = true;
  return track;
}

ClusterTrack FitClusterChargeWeightedTrack(const ClusterDeconv& cluster, const std::vector<double>& z_vec, double z_ref,
                                           double pitch_mm) {
  constexpr double kTiny = 1e-12;
  const size_t n_tier = z_vec.size();
  if (cluster.pos.size() != n_tier || cluster.chargetier.size() != n_tier) return ClusterTrack{};
  std::vector<double> pos_mm(n_tier, std::numeric_limits<double>::quiet_NaN());
  std::vector<double> charge(n_tier, 0.);
  for (size_t tier = 0; tier < n_tier; ++tier) {
    if (cluster.chargetier[tier] > kTiny && std::isfinite(cluster.pos[tier])) {
      pos_mm[tier] = cluster.pos[tier] * pitch_mm;
      charge[tier] = cluster.chargetier[tier];
    }
  }
  return FitChargeWeightedTrack(pos_mm, charge, z_vec, z_ref);
}

void AppendClusterCandidates(const std::vector<StripHitDeconv>& strips, const std::vector<ClusterDeconv>& clusters,
                             int direction, std::vector<StripHitDeconv>& out_strips,
                             std::vector<ClusterDeconv>& out_clusters, int (&out_cluster_num)[kDirections],
                             long long (&cluster_valid)[kDirections], long long (&cluster_all)[kDirections]) {
  for (const auto& cluster : clusters) {
    ++cluster_all[direction];
    out_clusters.push_back(cluster);
    ++out_cluster_num[direction];
    for (const int idx : cluster.stripHitIndices) {
      if (idx >= 0 && idx < static_cast<int>(strips.size())) {
        out_strips.push_back(strips[idx]);
      }
    }
    if (cluster.isValid) ++cluster_valid[direction];
  }
}

void WriteDeconvCommonDiagnostics(const std::map<int, std::map<int, std::vector<float>>>& pedestal, int dut_id,
                                  const int (&fit_points)[kDirections], double sample_interval_ns,
                                  const std::vector<double> (&waveform_sum)[kDirections],
                                  const long long (&mean_waveform_count)[kDirections]) {
  for (int type = 0; type < kDirections; ++type) {
    TH1D h_ped(type ? "h_pedestal_type1" : "h_pedestal_type0", "Pedestal RMS;strip ID;ADC", kStrips, 0.5, kStrips + 0.5);
    const auto ped_it = pedestal.find(dut_id);
    if (ped_it != pedestal.end()) {
      const auto type_it = ped_it->second.find(type);
      if (type_it != ped_it->second.end()) {
        for (int i_s = 0; i_s < kStrips && i_s < static_cast<int>(type_it->second.size()); ++i_s) {
          h_ped.SetBinContent(i_s + 1, type_it->second[i_s]);
        }
      }
    }
    h_ped.Write();

    const char dir = type == 0 ? 'X' : 'Y';
    TGraph g_wf(fit_points[type]);
    g_wf.SetName(Form("meanWaveform%c", dir));
    g_wf.SetTitle(Form("%c accepted delay-corrected mean waveform;time [ns];mean ADC", dir));
    for (int i_t = 0; i_t < fit_points[type]; ++i_t) {
      g_wf.SetPoint(i_t, i_t * sample_interval_ns,
                    mean_waveform_count[type] > 0 ? waveform_sum[type][i_t] / mean_waveform_count[type] : 0.);
    }
    g_wf.Write();
    TParameter<Long64_t>(Form("meanWaveformCount%c", dir), mean_waveform_count[type]).Write();
  }
  TNamed("rnormDefinition", "||Aq-b||_2/||b||_2").Write();
  TNamed("timeUnit", "ns").Write();
  TNamed("waveformUnit", "ADC").Write();
}

}  // namespace DeconvCommon


#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
