#pragma once


#include <nlohmann/json.hpp>

#include <iostream>
#include <stdexcept>
#include <vector>

// 反卷积物理与筛选参数（对应 config JSON 中的 "cuts" 字段）
struct DeconvCuts {
  int n_tier = 5;
  double pitchwidth[2] = {0.4, 0.4};  // [X, Y] strip pitch [mm]
  double thickness = 5.0;             // 漂移区厚度 [mm]
  double z_ref_position = 2.5;        // 参考 z 位置 [mm]
  std::vector<double> z_vec;          // 每层中心 z [mm]

  int fit_point[2] = {22, 22};        // [X, Y] 波形采样点数
  double rnormlim[2] = {0.5, 0.5};    // [X, Y] 归一化残差上限
  int maxFwhmSamples = 13;            // 单条 FWHM 上限（采样点数，<=0 不限）
  int maxRiseSamples = 7;             // 单条 10%-90% 上升时间上限（采样点数，<=0 不限）

  int clusterMinEnergy[2] = {300, 410};
  int clusterMinMaxAmp = 40;
  int clusterMaxMaxAmp = 0;           // <=0 不限
  int clusterMinTierCharge = 3;

  void LoadFromJson(const nlohmann::json& j) {
    if (!j.contains("cuts") || !j["cuts"].is_object()) return;
    const auto& c = j["cuts"];

    n_tier = c.value("n_tier", n_tier);
    if (c.contains("pitchwidth") && c["pitchwidth"].is_array() && c["pitchwidth"].size() >= 2) {
      pitchwidth[0] = c["pitchwidth"][0].get<double>();
      pitchwidth[1] = c["pitchwidth"][1].get<double>();
    }
    thickness = c.value("thickness", thickness);
    z_ref_position = c.value("z_ref_position", z_ref_position);
    if (c.contains("z_vec") && c["z_vec"].is_array()) {
      z_vec = c["z_vec"].get<std::vector<double>>();
    }
    if (c.contains("fit_point")) {
      const auto& pts = c.at("fit_point");
      if (pts.is_number_integer()) {
        fit_point[0] = fit_point[1] = pts.get<int>();
      } else {
        if (!pts.is_array() || pts.size() != 2 || !pts[0].is_number_integer() || !pts[1].is_number_integer()) {
          throw std::invalid_argument("cuts.fit_point must be an integer or [X, Y]");
        }
        fit_point[0] = pts[0].get<int>();
        fit_point[1] = pts[1].get<int>();
      }
    }
    if (c.contains("rnormlim") && c["rnormlim"].is_array() && c["rnormlim"].size() >= 2) {
      rnormlim[0] = c["rnormlim"][0].get<double>();
      rnormlim[1] = c["rnormlim"][1].get<double>();
    }
    maxFwhmSamples = c.value("maxFwhmSamples", maxFwhmSamples);
    maxRiseSamples = c.value("maxRiseSamples", maxRiseSamples);
    if (c.contains("clusterMinEnergy") && c["clusterMinEnergy"].is_array() && c["clusterMinEnergy"].size() >= 2) {
      clusterMinEnergy[0] = c["clusterMinEnergy"][0].get<int>();
      clusterMinEnergy[1] = c["clusterMinEnergy"][1].get<int>();
    }
    clusterMinMaxAmp = c.value("clusterMinMaxAmp", clusterMinMaxAmp);
    clusterMaxMaxAmp = c.value("clusterMaxMaxAmp", clusterMaxMaxAmp);
    clusterMinTierCharge = c.value("clusterMinTierCharge", clusterMinTierCharge);
  }

  void Print() const {
    std::cout << "  === DeconvCuts ===\n"
              << "  n_tier: " << n_tier << ", pitchwidth: [" << pitchwidth[0] << ", " << pitchwidth[1] << "]\n"
              << "  thickness: " << thickness << ", z_ref_position: " << z_ref_position << ", fit_point: ["
              << fit_point[0] << ", " << fit_point[1] << "]\n"
              << "  rnormlim: [" << rnormlim[0] << ", " << rnormlim[1] << "], maxFwhmSamples: " << maxFwhmSamples
              << ", maxRiseSamples: " << maxRiseSamples << '\n'
              << "  clusterMinEnergy: [" << clusterMinEnergy[0] << ", " << clusterMinEnergy[1]
              << "], clusterMinMaxAmp: " << clusterMinMaxAmp << ", clusterMaxMaxAmp: " << clusterMaxMaxAmp
              << ", clusterMinTierCharge: " << clusterMinTierCharge << '\n';
  }
};


#include "geometry/plane_geometry_AIinit.h"

#include <nlohmann/json.hpp>

#include <map>
#include <string>
#include <vector>

namespace exp_reco {

// 单个独立入口程序的运行时上下文（无全局单例、无工厂注册）。
struct RunContext {
  std::string config_path;
  std::string output_dir;
  std::string raw_file;
  std::string geometry_map_file;
  bool use_raw_strip_mapping = false;

  nlohmann::json root_json = nlohmann::json::object();
  nlohmann::json step_json = nlohmann::json::object();

  std::vector<PlaneGeometry> planes;
  std::map<int, size_t> plane_index_by_id;

  std::vector<const PlaneGeometry*> GetPlanesByRole(PlaneGeometry::Role role) const;
  std::vector<PlaneGeometry> CopyPlanesByRole(PlaneGeometry::Role role) const;
  const PlaneGeometry* FindPlane(int det_id) const;
};

// 解析配置文件与输出目录。step_type 用于从 scripts[] 匹配对应步骤的覆写参数（可为空）。
bool LoadRunContext(const std::string& config_path,
                    const std::string& output_dir,
                    const std::string& step_type,
                    RunContext& ctx);

// 合并顶层 deconvCommon 与当前步骤 config（cuts 按字段级合并）。
nlohmann::json MergeDeconvConfig(const nlohmann::json& root_json,
                                 const nlohmann::json& step_json);

std::string ResolveOutputPath(const std::string& output_dir, const std::string& filename);
std::string ResolveTrackPath(const std::string& output_dir, const std::string& track_file);

}  // namespace exp_reco
