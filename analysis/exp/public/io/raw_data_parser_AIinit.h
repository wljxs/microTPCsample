#pragma once

#include "model/data_model_AIinit.h"

#include <TFile.h>
#include <TTree.h>

#include <map>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

// 原始 ROOT 文件解析器：负责按事例读取 APV25 波形、通道映射、pedestal RMS 与塑闪 t1。
class RawDataParser {
 public:
  struct ScintillatorTiming {
    double t1 = 0.;
    int scope_file_index = 0;
  };

  RawDataParser(const std::string& raw_file,
                bool use_raw_strip_mapping = false,
                const std::string& geometry_map_file = "",
                std::unordered_set<int> valid_detector_ids = {});
  ~RawDataParser();

  bool Initialize();
  std::unordered_map<int, std::vector<RawData>> LoadEvent(int event_id);
  Long64_t GetTotalEvents() const { return num_of_events_; }
  std::vector<float> GetPedstd(int detector_id, int type) const;

  // 按原始 entry 索引读取逐事例塑闪时间偏移 t1 [ns]；缺分支时返回空向量。
  std::vector<ScintillatorTiming> LoadScintillatorTimings();
  bool LoadPedestals();

 private:
  std::string raw_file_;
  bool use_raw_strip_mapping_{false};
  std::string geometry_map_file_;
  std::unordered_set<int> valid_detector_ids_;
  std::map<unsigned int, std::tuple<int, int, std::vector<int>>> geometry_map_;

  Long64_t num_of_events_{0};
  TFile* file_{nullptr};
  TTree* tree_{nullptr};
  TTree* ped_tree_{nullptr};

  std::vector<unsigned int>* apv_id_{nullptr};
  std::vector<unsigned int>* apv_ch_{nullptr};
  std::vector<unsigned int>* mm_strip_{nullptr};
  std::vector<std::vector<short>>* apv_q_{nullptr};
  unsigned int apv_evt_{0};
  std::map<int, std::map<int, std::vector<float>>> pedestal_map_;  // [det_id][type] -> stddev 列表

  std::tuple<int, int, int> MapBoardChannel(unsigned int board_id,
                                            unsigned int channel_id,
                                            unsigned int mm_strip) const;
};
