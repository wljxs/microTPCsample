#pragma once

#include "Algorithm/Deconvolution/DeconvCuts.h"

#include <Eigen/Dense>
#include <nlohmann/json.hpp>

#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>

class Detector;
class RawDataParser;
class TFile;

namespace DeconvInit {

constexpr int kDirections = 2;
constexpr int kStrips = 256;

struct ScintillatorShiftData {
  std::vector<double> eventTimeShift;
  std::map<int, double> scopeFileMedian;
  std::map<int, int> scopeFileCounts;
  long long usableEvents = 0;
};

// 合并顶层 "deconvCommon" 与当前脚本自身配置；scriptConfig 中的字段优先，
// 且 "cuts" 对象按字段级合并，避免重复抄写公共参数。
nlohmann::json MergeDeconvConfig(const nlohmann::json& rootConfig,
                                 const nlohmann::json& scriptConfig);

std::string ResolveOutputPath(const std::string& outputDir,
                              const std::string& filename);

std::string ResolveTrackPath(const std::string& outputDir,
                             const std::string& trackFile);

// 读取实验响应矩阵（matrix_tree），按电子学采样间隔插值生成 X/Y 响应矩阵和真实 z_vec。
bool LoadResponseMatrices(const std::string& matrixFile,
                          double sampleInterval,
                          double waveformScale,
                          DeconvCuts& cuts,
                          Eigen::MatrixXd (&response)[kDirections]);

// 读取各 DeConv 探测器的 pedestal RMS。
bool LoadDeconvPedestals(
    RawDataParser& parser,
    const std::vector<std::shared_ptr<Detector>>& detectors,
    std::map<int, std::map<int, std::vector<float>>>& pedestal);

// 按 scope 文件计算塑闪 t1 中位数，并生成逐事例时间偏移 t1 - file_median [ns]。
bool ComputeScintillatorTimeShifts(RawDataParser& parser,
                                   ScintillatorShiftData& output);

// 将各 scope 文件的 t1 中位数写入 scopeFileTiming 树。
bool WriteScopeFileTimingTree(TFile& file, const ScintillatorShiftData& data);

// 从已保存的 timingFile（DeconvDelay_t0.root 或兼容旧版 DeConvInfo.root）
// 读取 scopeFileTiming 树，并结合原始塑闪时间生成逐事例偏移 [ns]。
bool LoadScintillatorTimeShifts(RawDataParser& parser,
                                TFile& timingFile,
                                ScintillatorShiftData& output);

// 从 DeconvDelay_t0.root 读取 X/Y 逐条延迟表 [ns]。
bool LoadDelayMap(const std::string& delayFile,
                  std::array<std::array<double, kStrips>, kDirections>& delayMap);

}  // namespace DeconvInit
