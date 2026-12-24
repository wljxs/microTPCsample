#pragma once

#include "Algorithm/Deconvolution/DeconvCuts.h"
#include "Event/DataModel.h"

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

// 分层反卷积重建的逐层位置与电荷结果（posMm 单位 mm，无效层为 NaN）。
struct LayerReco {
  std::vector<double> posMm;
  std::vector<double> charge;
};

// 读取可选的 2 方向 fit_point 配置（支持单个整数或长度为 2 的数组）。
std::array<int, kDirections> LoadOptionalFitPointPair(const nlohmann::json& merged,
                                                      const char* key);

// 纯电荷加权最小二乘（WLS）直线拟合：pos(z) = microTPCposition + k * (z - zRef)。
// 仅使用位置有限、z 有限且电荷 > 1e-12 的有效层，不依赖协方差矩阵或逐层偏差修正。
ClusterTrack FitChargeWeightedTrack(const std::vector<double>& posMm,
                                    const std::vector<double>& tierCharge,
                                    const std::vector<double>& zVec,
                                    double zRef);

// 从 ClusterDeconv 的逐层位置（单位 strip）与逐层电荷构造 WLS 径迹。
ClusterTrack FitClusterChargeWeightedTrack(const ClusterDeconv& cluster,
                                           const std::vector<double>& zVec,
                                           double zRef,
                                           double pitchMm);

// 将某方向成簇结果及其关联逐条命中追加到 DeconvTree_Normal 的输出缓存，并累计有效/总簇数。
void AppendClusterCandidates(const std::vector<StripHitDeconv>& strips,
                             const std::vector<ClusterDeconv>& clusters,
                             int direction,
                             std::vector<StripHitDeconv>& outStrips,
                             std::vector<ClusterDeconv>& outClusters,
                             int (&outClusterNum)[kDirections],
                             long long (&clusterValid)[kDirections],
                             long long (&clusterAll)[kDirections]);

// 向当前打开的 DeConvInfo.root 写入 pedestal 直方图、平均延迟波形及公共单位元数据。
void WriteDeconvCommonDiagnostics(
    const std::map<int, std::map<int, std::vector<float>>>& pedestal,
    int dutID,
    const int (&fitPoints)[kDirections],
    double sampleIntervalNs,
    const std::vector<double> (&waveformSum)[kDirections],
    const long long (&meanWaveformCount)[kDirections]);

}  // namespace DeconvInit
