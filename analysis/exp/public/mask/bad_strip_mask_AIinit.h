#pragma once

#include <nlohmann/json.hpp>

#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>

// 单个探测器的坏道屏蔽表，支持 object 与 array 两种 JSON 格式。
class BadStripMask {
 public:
  BadStripMask() = default;

  bool IsBad(int type, int strip_id) const {
    const auto it = bad_by_type_.find(type);
    return it != bad_by_type_.end() && it->second.find(strip_id) != it->second.end();
  }

  size_t Count(int type) const {
    const auto it = bad_by_type_.find(type);
    return it != bad_by_type_.end() ? it->second.size() : 0;
  }

  static std::shared_ptr<BadStripMask> LoadForDetector(const std::string& file_path, int detector_id) {
    std::ifstream in(file_path);
    if (!in.is_open()) {
      std::cerr << "[BadStripMask] Cannot open bad strips file: " << file_path << '\n';
      return nullptr;
    }
    nlohmann::json j;
    try {
      in >> j;
    } catch (const std::exception& e) {
      std::cerr << "[BadStripMask] Failed to parse JSON '" << file_path << "': " << e.what() << '\n';
      return nullptr;
    }
    if (!j.contains("badStrips")) return nullptr;

    auto mask = std::make_shared<BadStripMask>();
    const auto& bs = j["badStrips"];
    if (bs.is_object()) {
      const std::string det_key = std::to_string(detector_id);
      if (!bs.contains(det_key) || !bs[det_key].is_object()) return mask;
      for (auto it = bs[det_key].begin(); it != bs[det_key].end(); ++it) {
        int type = 0;
        try {
          type = std::stoi(it.key());
        } catch (...) {
          continue;
        }
        if (!it.value().is_array()) continue;
        for (const auto& sid : it.value()) {
          if (sid.is_number_integer()) mask->bad_by_type_[type].insert(sid.get<int>());
        }
      }
      return mask;
    }
    if (bs.is_array()) {
      for (const auto& entry : bs) {
        if (!entry.is_object() || !entry.contains("detectorID") || !entry.contains("type") ||
            !entry.contains("strips")) {
          continue;
        }
        if (entry["detectorID"].get<int>() != detector_id) continue;
        const int type = entry["type"].get<int>();
        if (!entry["strips"].is_array()) continue;
        for (const auto& sid : entry["strips"]) {
          if (sid.is_number_integer()) mask->bad_by_type_[type].insert(sid.get<int>());
        }
      }
    }
    return mask;
  }

 private:
  std::unordered_map<int, std::unordered_set<int>> bad_by_type_;
};
