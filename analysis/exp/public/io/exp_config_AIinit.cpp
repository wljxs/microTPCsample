#include "io/exp_config_AIinit.h"

#include <filesystem>
#include <fstream>
#include <iostream>

namespace exp_reco {

namespace {

std::string ResolveConfigPath(const std::filesystem::path& config_dir, const std::string& raw_path) {
  if (raw_path.empty()) return raw_path;
  const std::filesystem::path src(raw_path);
  if (src.is_absolute()) return src.lexically_normal().string();
  const std::filesystem::path from_cfg = (config_dir / src).lexically_normal();
  if (std::filesystem::exists(from_cfg)) return from_cfg.string();
  if (std::filesystem::exists(src)) return src.lexically_normal().string();
  return from_cfg.string();
}

void ResolvePathKey(nlohmann::json& obj, const std::filesystem::path& config_dir, const char* key) {
  if (obj.is_object() && obj.contains(key) && obj[key].is_string()) {
    const std::string val = obj[key].get<std::string>();
    if (!val.empty()) obj[key] = ResolveConfigPath(config_dir, val);
  }
}

void ResolveConfigPathsInPlace(nlohmann::json& j, const std::filesystem::path& cfg_dir) {
  ResolvePathKey(j, cfg_dir, "rawFile");
  ResolvePathKey(j, cfg_dir, "geometryMapFile");
  if (j.contains("deconvCommon")) {
    auto& dc = j["deconvCommon"];
    for (const char* k :
         {"matrixFile", "crossingTemplateFile", "trackFile", "waveformCovFileX", "waveformCovFileY", "covMatrixFile"}) {
      ResolvePathKey(dc, cfg_dir, k);
    }
  }
  if (j.contains("scripts") && j["scripts"].is_array()) {
    for (auto& sc_entry : j["scripts"]) {
      if (sc_entry.is_object() && sc_entry.contains("config")) {
        auto& sc = sc_entry["config"];
        for (const char* k : {"matrixFile", "crossingTemplateFile", "trackFile", "waveformCovFileX", "waveformCovFileY",
                              "covMatrixFile"}) {
          ResolvePathKey(sc, cfg_dir, k);
        }
      }
    }
  }
  if (j.contains("detectors") && j["detectors"].is_array()) {
    for (auto& det_cfg : j["detectors"]) {
      ResolvePathKey(det_cfg, cfg_dir, "badStripsFile");
    }
  }
}

// 递归合并 JSON：对象按键合并；scripts 数组按 type 合并；其余标量或数组由 child 覆盖。
void DeepMergeJson(nlohmann::json& base, const nlohmann::json& child) {
  if (!base.is_object() || !child.is_object()) {
    base = child;
    return;
  }
  for (auto it = child.begin(); it != child.end(); ++it) {
    const std::string& key = it.key();
    if (key == "baseConfig") continue;
    if (key == "scripts" && it.value().is_array() && base.contains("scripts") && base["scripts"].is_array()) {
      for (const auto& child_sc : it.value()) {
        if (!child_sc.is_object() || !child_sc.contains("type")) continue;
        const std::string type = child_sc["type"].get<std::string>();
        bool merged = false;
        for (auto& base_sc : base["scripts"]) {
          if (base_sc.is_object() && base_sc.value("type", std::string()) == type) {
            DeepMergeJson(base_sc, child_sc);
            merged = true;
            break;
          }
        }
        if (!merged) base["scripts"].push_back(child_sc);
      }
    } else if (base.contains(key) && base[key].is_object() && it.value().is_object()) {
      DeepMergeJson(base[key], it.value());
    } else {
      base[key] = it.value();
    }
  }
}

bool LoadResolvedConfigJson(const std::filesystem::path& abs_cfg, nlohmann::json& out, int depth = 0) {
  if (depth > 8) {
    std::cerr << "[exp] Cyclic baseConfig detected at: " << abs_cfg << '\n';
    return false;
  }
  std::ifstream in(abs_cfg);
  if (!in.is_open()) {
    std::cerr << "[exp] Cannot open config: " << abs_cfg << '\n';
    return false;
  }
  nlohmann::json cur;
  in >> cur;
  const std::filesystem::path cfg_dir = abs_cfg.parent_path();
  ResolveConfigPathsInPlace(cur, cfg_dir);

  if (cur.contains("baseConfig") && cur["baseConfig"].is_string() && !cur["baseConfig"].get<std::string>().empty()) {
    const std::filesystem::path base_path =
        std::filesystem::absolute(ResolveConfigPath(cfg_dir, cur["baseConfig"].get<std::string>())).lexically_normal();
    nlohmann::json base;
    if (!LoadResolvedConfigJson(base_path, base, depth + 1)) return false;
    DeepMergeJson(base, cur);
    out = std::move(base);
  } else {
    out = std::move(cur);
  }
  return true;
}

PlaneGeometry ParsePlaneGeometry(const nlohmann::json& cfg) {
  PlaneGeometry g;
  g.id = cfg.at("id").get<int>();
  g.name = cfg.value("name", "Detector_" + std::to_string(g.id));

  const std::string role = cfg.value("role", "Tracker");
  if (role == "Tracker") {
    g.role = PlaneGeometry::Role::Tracker;
  } else if (role == "DUT") {
    g.role = PlaneGeometry::Role::DUT;
  } else if (role == "DeConv") {
    g.role = PlaneGeometry::Role::DeConv;
  } else {
    g.role = PlaneGeometry::Role::Ignored;
  }

  const auto& pos = cfg.at("position");
  const auto& rot = cfg.at("rotation");
  g.base_pos.SetXYZ(pos[0].get<double>(), pos[1].get<double>(), pos[2].get<double>());
  g.base_rot.SetXYZ(rot[0].get<double>(), rot[1].get<double>(), rot[2].get<double>());

  if (cfg.contains("readoutPlanes") && cfg["readoutPlanes"].is_object()) {
    for (auto it = cfg["readoutPlanes"].begin(); it != cfg["readoutPlanes"].end(); ++it) {
      const int type = std::stoi(it.key());
      g.readout_types.push_back(type);
      g.readout_pitch[type] = it.value().at("pitch").get<double>();
    }
  }
  if (cfg.contains("badStripsFile") && cfg["badStripsFile"].is_string()) {
    const std::string path = cfg["badStripsFile"].get<std::string>();
    if (!path.empty()) {
      g.bad_mask = BadStripMask::LoadForDetector(path, g.id);
    }
  }

  if (cfg.contains("Algorithms") && cfg["Algorithms"].is_object()) {
    const auto& algos = cfg["Algorithms"];
    if (algos.contains("WaveformProcessor") && algos["WaveformProcessor"].is_object()) {
      const auto& wf = algos["WaveformProcessor"];
      g.wf_noise_threshold = wf.value("noiseThreshold", g.wf_noise_threshold);
      g.wf_cfd_fraction = wf.value("cfdFraction", g.wf_cfd_fraction);
      g.wf_saturation_level = wf.value("saturationLevel", g.wf_saturation_level);
      g.wf_time_pitch = wf.value("timePitch", g.wf_time_pitch);
      if (wf.contains("minTimeNs") && !wf["minTimeNs"].is_null()) {
        g.wf_has_min_time = true;
        g.wf_min_time = wf["minTimeNs"].get<double>();
      }
    }
    if (algos.contains("ClusterBuilder") && algos["ClusterBuilder"].is_object()) {
      const auto& cl = algos["ClusterBuilder"];
      g.cl_max_gap = cl.value("maxGap", g.cl_max_gap);
      g.cl_min_size = cl.value("minClusterSize", g.cl_min_size);
      g.cl_max_size = cl.value("maxClusterSize", g.cl_max_size);
      if (cl.contains("minMaxAmp") && !cl["minMaxAmp"].is_null()) {
        g.cl_has_min_max_amp = true;
        g.cl_min_max_amp = cl["minMaxAmp"].get<double>();
      }
    }
  }
  return g;
}

}  // namespace

std::vector<const PlaneGeometry*> RunContext::GetPlanesByRole(PlaneGeometry::Role role) const {
  std::vector<const PlaneGeometry*> out;
  for (const auto& p : planes) {
    if (p.role == role) out.push_back(&p);
  }
  return out;
}

std::vector<PlaneGeometry> RunContext::CopyPlanesByRole(PlaneGeometry::Role role) const {
  std::vector<PlaneGeometry> out;
  for (const auto& p : planes) {
    if (p.role == role) out.push_back(p);
  }
  return out;
}

const PlaneGeometry* RunContext::FindPlane(int det_id) const {
  const auto it = plane_index_by_id.find(det_id);
  return it != plane_index_by_id.end() ? &planes[it->second] : nullptr;
}

bool LoadRunContext(const std::string& config_path, const std::string& output_dir, const std::string& step_type,
                    RunContext& ctx) {
  ctx = RunContext{};
  const std::filesystem::path abs_cfg = std::filesystem::absolute(config_path).lexically_normal();
  ctx.config_path = abs_cfg.string();
  ctx.output_dir = std::filesystem::absolute(output_dir).lexically_normal().string();
  std::filesystem::create_directories(ctx.output_dir);

  if (!LoadResolvedConfigJson(abs_cfg, ctx.root_json)) return false;

  if (ctx.root_json.contains("scripts") && ctx.root_json["scripts"].is_array()) {
    for (const auto& sc_entry : ctx.root_json["scripts"]) {
      if (!step_type.empty() && sc_entry.is_object() && sc_entry.value("type", std::string()) == step_type &&
          sc_entry.contains("config") && sc_entry["config"].is_object()) {
        ctx.step_json = sc_entry["config"];
      }
    }
  }

  // 自动挂载输出目录下的 bad_strips.json（若存在且未显式指定）
  const std::filesystem::path default_bad = std::filesystem::path(ctx.output_dir) / "bad_strips.json";
  if (ctx.root_json.contains("detectors") && ctx.root_json["detectors"].is_array()) {
    for (auto& det_cfg : ctx.root_json["detectors"]) {
      if (!det_cfg.contains("badStripsFile") && std::filesystem::exists(default_bad)) {
        det_cfg["badStripsFile"] = default_bad.string();
      }
      ctx.plane_index_by_id[det_cfg.at("id").get<int>()] = ctx.planes.size();
      ctx.planes.push_back(ParsePlaneGeometry(det_cfg));
    }
  }

  if (ctx.root_json.contains("rawFile") && ctx.root_json["rawFile"].is_string()) {
    ctx.raw_file = ctx.root_json["rawFile"].get<std::string>();
  }
  ctx.use_raw_strip_mapping = ctx.root_json.value("useRawStripMapping", false);
  if (ctx.root_json.contains("geometryMapFile") && ctx.root_json["geometryMapFile"].is_string()) {
    ctx.geometry_map_file = ctx.root_json["geometryMapFile"].get<std::string>();
  }
  return true;
}

nlohmann::json MergeDeconvConfig(const nlohmann::json& root_json, const nlohmann::json& step_json) {
  nlohmann::json merged = nlohmann::json::object();
  if (root_json.is_object() && root_json.contains("deconvCommon") && root_json["deconvCommon"].is_object()) {
    merged = root_json["deconvCommon"];
  }
  if (!step_json.is_object()) return merged;
  for (auto it = step_json.begin(); it != step_json.end(); ++it) {
    if (it.key() == "cuts" && it.value().is_object() && merged.contains("cuts") && merged["cuts"].is_object()) {
      for (auto cut_it = it.value().begin(); cut_it != it.value().end(); ++cut_it) {
        merged["cuts"][cut_it.key()] = cut_it.value();
      }
    } else {
      merged[it.key()] = it.value();
    }
  }
  return merged;
}

std::string ResolveOutputPath(const std::string& output_dir, const std::string& filename) {
  return (std::filesystem::path(output_dir) / filename).string();
}

std::string ResolveTrackPath(const std::string& output_dir, const std::string& track_file) {
  return track_file.empty() ? (std::filesystem::path(output_dir) / "TrackInfo.root").string() : track_file;
}

}  // namespace exp_reco
