
#include "Script/Base/RawDataParser.h"
#include "Detector/DetectorFactory.h"
#include <array>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <limits>
#include <nlohmann/json.hpp>

RawDataParser::RawDataParser(const std::string &rawFile, bool useRawStripMapping,
                             const std::string &geometryMapFile)
    : m_rawFile(rawFile), m_useRawStripMapping(useRawStripMapping),
      m_geometryMapFile(geometryMapFile) {}

RawDataParser::~RawDataParser() {
  if (m_file) {
    m_file->Close();
    delete m_file;
    m_file = nullptr;
  }
}

// 该代码是为了读取和解析存储在ROOT文件中的原始数据，然后变成为直接用的东西。

bool RawDataParser::Initialize() {
  if (!m_geometryMapFile.empty()) {
    std::ifstream input(m_geometryMapFile);
    if (!input) {
      std::cerr << "[RawDataParser] Cannot open geometry map: " << m_geometryMapFile << std::endl;
      return false;
    }
    try {
      const auto geometry = nlohmann::json::parse(input);
      if (!geometry.is_array() || geometry.empty())
        throw std::runtime_error("expected a nonempty chip array");
      for (const auto &chip : geometry) {
        const auto board = chip.at("chipId").get<unsigned int>();
        const auto strips = chip.at("id0").get<std::vector<int>>();
        const int plane = chip.at("planeId").get<int>();
        if (strips.size() != 128 || m_geometryMap.count(board) ||
            (plane != 0 && plane != 1) ||
            std::any_of(strips.begin(), strips.end(),
                        [](int strip) { return strip < 1 || strip > 256; }))
          throw std::runtime_error("invalid chip, plane, or strip mapping");
        m_geometryMap.emplace(board, std::make_tuple(
            chip.at("detectorId").get<int>(), plane, strips));
      }
      std::cout << "[RawDataParser] Geometry map: " << m_geometryMapFile
                << " (" << m_geometryMap.size() << " chips)" << std::endl;
    } catch (const std::exception &error) {
      std::cerr << "[RawDataParser] Invalid geometry map: " << error.what() << std::endl;
      return false;
    }
  }
  // 打开ROOT文件
  m_file = TFile::Open(m_rawFile.c_str(), "READ");
  if (!m_file || m_file->IsZombie()) {
    std::cerr << "[RawDataParser] Failed to open file: " << m_rawFile
              << std::endl;
    return false;
  }

  // 获取TTree
  m_tree = (TTree *)m_file->Get("raw");
  if (!m_tree) {
    std::cerr << "[RawDataParser] raw TTree not found in " << m_rawFile
              << std::endl;
    return false;
  }
  m_pedTree = (TTree *)m_file->Get("pedestals");
  if (!m_pedTree) {
    std::cerr << "[RawDataParser] pedestal TTree not found in " << m_rawFile
              << std::endl;
    return false;
  }

  // 设置分支地址
  if (m_tree) {
    m_tree->SetBranchAddress("apv_id", &m_apv_id);
    m_tree->SetBranchAddress("apv_ch", &m_apv_ch);
    m_tree->SetBranchAddress("mm_strip", &m_mm_strip);
    m_tree->SetBranchAddress("apv_q", &m_apv_q);
    m_tree->SetBranchAddress("apv_evt", &m_apv_evt);
    m_numOfEvents = m_tree->GetEntries();
  }

  if(!LoadPedestals()){
      std::cerr << "[RawDataParser] Failed to load pedestals from " << m_rawFile
              << std::endl;
      return false;
  }

  std::cout << "[RawDataParser] Initialized with " << m_file->GetName()
            << " containing " << m_numOfEvents << " events" << std::endl;
  return true;
}

bool RawDataParser::LoadPedestals() {
    if (!m_pedTree) {
        std::cerr << "[RawDataParser] Pedestal TTree not available" << std::endl;
        return false;
    }

  // pedestals 树里的分支通常是 std::vector<...>，ROOT 需要传入“指针的地址”
  // 也就是：std::vector<T>* ptr = nullptr; SetBranchAddress(name, &ptr);
  std::vector<unsigned int>* apv_id_temp = nullptr;
  std::vector<unsigned int>* apv_ch_temp = nullptr;
  std::vector<unsigned int>* mm_strip_temp = nullptr;
  std::vector<float>* stddev = nullptr;

  if (!m_pedTree->GetBranch("apv_id") || !m_pedTree->GetBranch("apv_ch") ||
    !m_pedTree->GetBranch("mm_strip") || !m_pedTree->GetBranch("apv_pedstd")) {
    std::cerr << "[RawDataParser] Pedestal branches missing (need apv_id, apv_ch, mm_strip, apv_pedstd)" << std::endl;
    return false;
  }

  m_pedTree->SetBranchAddress("apv_id", &apv_id_temp);
  m_pedTree->SetBranchAddress("apv_ch", &apv_ch_temp);
  m_pedTree->SetBranchAddress("mm_strip", &mm_strip_temp);
  m_pedTree->SetBranchAddress("apv_pedstd", &stddev);

  const Long64_t nEntries = m_pedTree->GetEntries();
  if (nEntries <= 0) {
    std::cerr << "[RawDataParser] pedestals tree is empty" << std::endl;
    return false;
  }

  m_pedestalMap.clear();
  long long filled = 0;
  long long mappedMatches = 0;
  long long mappedMismatches = 0;

  for (Long64_t entry = 0; entry < nEntries; ++entry) {
    m_pedTree->GetEntry(entry);

    if (!apv_id_temp || !apv_ch_temp || !mm_strip_temp || !stddev) {
      std::cerr << "[RawDataParser] Pedestal branch pointers are null at entry " << entry << std::endl;
      continue;
    }

    const size_t n = apv_id_temp->size();
    if (apv_ch_temp->size() != n || mm_strip_temp->size() != n || stddev->size() != n) {
      std::cerr << "[RawDataParser] Pedestal vector sizes mismatch at entry " << entry
            << " (apv_id=" << apv_id_temp->size()
            << ", apv_ch=" << apv_ch_temp->size()
            << ", mm_strip=" << mm_strip_temp->size()
            << ", apv_pedstd=" << stddev->size() << ")" << std::endl;
      continue;
    }

    for (size_t i = 0; i < n; ++i) {
      auto [detID, stripID, type] =
        MapBoardChannel((*apv_id_temp)[i], (*apv_ch_temp)[i], (*mm_strip_temp)[i]);

      if (!m_geometryMap.empty()) {
        if (stripID == static_cast<int>((*mm_strip_temp)[i])) ++mappedMatches;
        else ++mappedMismatches;
      }

      if (stripID <= 0) {
        continue;
      }

      auto &vec = m_pedestalMap[detID][type];
      if (vec.size() < static_cast<size_t>(stripID)) {
        vec.resize(static_cast<size_t>(stripID), 0.0f);
      }
      vec[static_cast<size_t>(stripID - 1)] = (*stddev)[i];
      filled++;
    }
  }

  std::cout << "[RawDataParser] Loaded pedestal stddev for " << filled << " strips" << std::endl;
  if (!m_geometryMap.empty())
    std::cout << "[RawDataParser] Geometry strip check against ROOT mm_strip: "
              << mappedMatches << " matching, " << mappedMismatches
              << " differing channels" << std::endl;
  if (mappedMismatches != 0) return false;
    return true;
}

std::vector<float> RawDataParser::GetPedstd(int detectorID,int type) const {
    if (m_pedestalMap.find(detectorID) != m_pedestalMap.end() &&
        m_pedestalMap.at(detectorID).find(type) != m_pedestalMap.at(detectorID).end()) {
        return m_pedestalMap.at(detectorID).at(type);
    } else {
        std::cerr << "[RawDataParser] Pedestal stddev not found for detID=" << detectorID
                  << ", type=" << type << std::endl;
        return {};
    }
}

std::vector<RawDataParser::ScintillatorTiming>
RawDataParser::LoadScintillatorTimings() {
  if (!m_tree) return {};
  auto* timeBranch = m_tree->GetBranch("t1");
  auto* fileBranch = m_tree->GetBranch("scope_file_index");
  if (!timeBranch || !fileBranch) return {};

  double t1 = std::numeric_limits<double>::quiet_NaN();
  int fileIndex = -1;
  timeBranch->SetAddress(&t1);
  fileBranch->SetAddress(&fileIndex);
  std::vector<ScintillatorTiming> timings;
  timings.reserve(m_numOfEvents);
  for (Long64_t event = 0; event < m_numOfEvents; ++event) {
    timeBranch->GetEntry(event);
    fileBranch->GetEntry(event);
    timings.push_back({t1, fileIndex});
  }
  // LoadEvent uses TTree::GetEntry; do not leave addresses to stack variables.
  timeBranch->ResetAddress();
  fileBranch->ResetAddress();
  return timings;
}

std::unordered_map<int, std::vector<RawData>>
RawDataParser::LoadEvent(int eventID) {
  std::unordered_map<int, std::vector<RawData>> result;

  if (!m_tree) {
    std::cerr << "[RawDataParser] ERROR: TTree not initialized\n";
    return result;
  }

  if (eventID < 0 || eventID >= GetTotalEvents()) {
    std::cerr << "[RawDataParser] ERROR: Invalid event index " << eventID
              << "\n";
    return result;
  }

  // ---- Load TTree Entry ----
  m_tree->GetEntry(eventID);

  const size_t nHits = m_apv_id->size();
  result.reserve(16);

  auto &factory = DetectorFactory::GetInstance();
  const auto &detectors = factory.GetAllDetectors();

  // ---- Loop all APV hits ----
  for (size_t j = 0; j < nHits; ++j) {

    auto [detID, stripID, type] =
        MapBoardChannel((*m_apv_id)[j], (*m_apv_ch)[j], (*m_mm_strip)[j]);

    if (detectors.find(detID) == detectors.end())
      continue;

    RawData raw{stripID, type, (*m_apv_q)[j]};

    result[detID].push_back(std::move(raw));
  }

  return result;
}

// 硬件映射常量
constexpr std::array<int, 16> kBoardToRawIndex = {0, 0, 1, 1, 2, 2, 3, 3,
                                                  4, 4, 5, 5, 6, 6, 7, 7};

std::tuple<int, int, int>
RawDataParser::MapBoardChannel(unsigned int boardID, unsigned int channelID,
                               unsigned int mm_strip) const {//这里面如果有探测器还需要设置一下

  if (!m_geometryMap.empty()) {
    const auto chip = m_geometryMap.find(boardID);
    if (chip == m_geometryMap.end() || channelID >= std::get<2>(chip->second).size())
      return {-1, -1, -1};
    return {std::get<0>(chip->second), std::get<2>(chip->second)[channelID],
            std::get<1>(chip->second)};
  }

  int rawDataIndex = (boardID < kBoardToRawIndex.size())
                         ? kBoardToRawIndex[boardID]
                         : static_cast<int>(boardID) / 2;

  int type = (rawDataIndex % 2 == 0) ? 0 : 1;
  int detID = (rawDataIndex / 2) + 1;
  int stripID = static_cast<int>(mm_strip);

  // 不同 run 的 DUT 接线不同；选择原始映射时，波形和 pedestal 均使用
  // ROOT 文件中已记录的 mm_strip，跳过下方为 1700 系列保留的修正。
  if (m_useRawStripMapping) return {detID, stripID, type};

//   // 1884
//   if (boardID == 12)
//     stripID = 256 - channelID;
//   else if (boardID == 13)
//     stripID = 128 - channelID;
//   else if (boardID == 14)
//     stripID = 256 - channelID;
//   else if (boardID == 15)
//     stripID = 128 - channelID;
 //1700                               
  if (boardID == 12)
    stripID = channelID + 1;
  else if (boardID == 13)
    stripID = 129 + channelID;
  else if (boardID == 14)
    stripID = 256 - channelID;
  else if (boardID == 15)
    stripID = 128 - channelID;
  // 1978
  // if (boardID == 14) {
  //     if (channelID % 2 == 0)
  //         stripID = channelID + 2;
  //     else
  //         stripID = channelID;
  // } else if (boardID == 15) {
  //     if (channelID % 2 == 0)
  //         stripID = 130 + channelID;
  //     else
  //         stripID = 128 + channelID;
  // }

  return {detID, stripID, type};
}
