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

// 合并顶层 "deconvCommon" 与当前脚本自身配置；scriptConfig 中的字段优先，
// 且 "cuts" 对象按字段级合并，避免重复抄写公共参数。
nlohmann::json MergeDeconvConfig(const nlohmann::json& rootConfig,
                                 const nlohmann::json& scriptConfig);

// 反卷积各脚本共用的路径、采样与筛选配置，由 LoadCommonConfig 统一解析。
struct CommonConfig {
  std::string trackFile;
  std::string matrixFile = "../../../data/template/matrix_drift500_uniform_total_AIinit.root";
  std::string delayMapFile = "DeconvDelay_t0.root";
  std::string deconvFile = "DeConvInfo.root";
  std::string alignedFile = "DeconvAligned_t0.root";
  std::string analysisFile = "DeconvAnalysis_t0.root";
  std::string plotFile = "DeconvPlots_t0.root";
  bool useScintillatorT1 = false;
  double waveformScale = 4200.;
  double electronicsSampleInterval = 25.;
  int maxEvents = 0;
  DeconvCuts cuts;
  nlohmann::json merged = nlohmann::json::object();
};

CommonConfig LoadCommonConfig(const nlohmann::json& rootConfig,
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

// 直接读取原始 ROOT 文件中已由 merge_scope_t1_AIinit 完成阶梯修正的逐事例塑闪时间偏移 t1 [ns]。
bool LoadEventTimeShifts(RawDataParser& parser,
                         std::vector<double>& eventTimeShift);

// 从 DeconvDelay_t0.root 读取 X/Y 逐条延迟表 [ns]。
bool LoadDelayMap(const std::string& delayFile,
                  std::array<std::array<double, kStrips>, kDirections>& delayMap);

}  // namespace DeconvInit
