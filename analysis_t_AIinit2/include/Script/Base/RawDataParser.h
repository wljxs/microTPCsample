/**
 * @file RawDataParser.h
 * @brief 原始数据解析器 - 完全封装ROOT文件和TTree操作
 * @author Huang Qixuan
 */

#pragma once

#include "DataModel.h"
#include <TFile.h>
#include <TTree.h>
#include <string>
#include <tuple>
#include <vector>

class RawDataParser {
   public:
    struct ScintillatorTiming {
      double t1;
      int scopeFileIndex;
    };

    RawDataParser(const std::string& rawFile, bool useRawStripMapping = false,
                  const std::string& geometryMapFile = "");
    ~RawDataParser();

    bool Initialize();

    std::unordered_map<int, std::vector<RawData>> LoadEvent(int eventID);

    Long64_t GetTotalEvents() const { return m_numOfEvents; };

    std::vector<float> GetPedstd(int detectorID,int type) const;

    // The raw entry index is the eventID used by TrackInfo.root.
    // Returns an empty vector when either optional branch is absent.
    std::vector<ScintillatorTiming> LoadScintillatorTimings();

    bool LoadPedestals();

   private:
    std::string m_rawFile;
    bool m_useRawStripMapping{false};
    std::string m_geometryMapFile;
    std::map<unsigned int, std::tuple<int, int, std::vector<int>>> m_geometryMap;

    Long64_t m_numOfEvents{0};

    TFile* m_file{nullptr};
    TTree* m_tree{nullptr};
    TTree* m_pedTree{nullptr};// 用于pedestal数据

    std::vector<unsigned int>* m_apv_id{nullptr};
    std::vector<unsigned int>* m_apv_ch{nullptr};
    std::vector<unsigned int>* m_mm_strip{nullptr};
    std::vector<std::vector<short>>* m_apv_q{nullptr};
    unsigned int m_apv_evt{0};
    std::map<int, std::map<int, std::vector<float>>> m_pedestalMap; // [detID][type] -> stddev列表

    // 硬件通道映射
    std::tuple<int, int, int> MapBoardChannel(
        unsigned int boardID,
        unsigned int channelID,
        unsigned int mm_strip) const;
};
