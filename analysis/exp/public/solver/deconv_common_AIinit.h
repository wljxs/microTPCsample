#pragma once

#include "model/data_model_AIinit.h"
#include "io/exp_config_AIinit.h"
#include "geometry/plane_geometry_AIinit.h"
#include "io/raw_data_parser_AIinit.h"

#include <Eigen/Dense>
#include <nlohmann/json.hpp>

#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace DeconvCommon {

constexpr int kDirections = 2;
constexpr int kStrips = 256;

// 反卷积各步骤共用的路径、采样与筛选配置。
struct CommonConfig {
  std::string trackFile;
  std::string matrixFile = "../../../data/template/matrix_drift500_uniform_total_AIinit.root";
  std::string delayMapFile = "DeconvDelay_t0.root";
  std::string deconvFile = "DeConvInfo.root";
  std::string pathSegDeconvFile = "DeConvInfo_pathseg.root";
  const std::string& ReconstructionInput() const;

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

// 分层反卷积重建的逐层位置与电荷结果（posMm 单位 mm，无效层为 NaN）。
struct LayerReco {
  std::vector<double> posMm;
  std::vector<double> charge;
};

CommonConfig LoadCommonConfig(const exp_reco::RunContext& ctx);

// 按需创建并初始化 RawDataParser（仅需读原始波形的步骤调用）。
std::unique_ptr<RawDataParser> OpenRawParser(const exp_reco::RunContext& ctx);

// 读取实验响应矩阵（matrix_tree），按电子学采样间隔插值生成 X/Y 响应矩阵和 z_vec。
bool LoadResponseMatrices(const std::string& matrix_file,
                          double sample_interval,
                          double waveform_scale,
                          DeconvCuts& cuts,
                          Eigen::MatrixXd (&response)[kDirections]);

// 读取各 DeConv 探测器的 pedestal RMS。
bool LoadDeconvPedestals(RawDataParser& parser,
                         const std::vector<const PlaneGeometry*>& detectors,
                         std::map<int, std::map<int, std::vector<float>>>& pedestal);

// 读取原始 ROOT 文件中逐事例塑闪时间偏移 t1 [ns]。
bool LoadEventTimeShifts(RawDataParser& parser, std::vector<double>& event_time_shift);

// 从 DeconvDelay_t0.root 读取 X/Y 逐条延迟表 [ns]。
bool LoadDelayMap(const std::string& delay_file,
                  std::array<std::array<double, kStrips>, kDirections>& delay_map);

// 读取可选的 2 方向 fit_point 配置（单个整数或长度为 2 的数组）。
std::array<int, kDirections> LoadOptionalFitPointPair(const nlohmann::json& merged, const char* key);

// 纯电荷加权最小二乘（WLS）直线拟合：pos(z) = microTPCposition + k * (z - z_ref)。
ClusterTrack FitChargeWeightedTrack(const std::vector<double>& pos_mm,
                                    const std::vector<double>& tier_charge,
                                    const std::vector<double>& z_vec,
                                    double z_ref);

// 从 ClusterDeconv 的逐层位置（strip）与逐层电荷构造 WLS 径迹。
ClusterTrack FitClusterChargeWeightedTrack(const ClusterDeconv& cluster,
                                           const std::vector<double>& z_vec,
                                           double z_ref,
                                           double pitch_mm);

// 将某方向成簇结果及其关联逐条命中追加到 DeconvTree_Normal 缓存。
void AppendClusterCandidates(const std::vector<StripHitDeconv>& strips,
                             const std::vector<ClusterDeconv>& clusters,
                             int direction,
                             std::vector<StripHitDeconv>& out_strips,
                             std::vector<ClusterDeconv>& out_clusters,
                             int (&out_cluster_num)[kDirections],
                             long long (&cluster_valid)[kDirections],
                             long long (&cluster_all)[kDirections]);

// 向当前打开的 DeConvInfo.root 写入 pedestal、平均延迟波形与公共单位元数据。
void WriteDeconvCommonDiagnostics(const std::map<int, std::map<int, std::vector<float>>>& pedestal,
                                  int dut_id,
                                  const int (&fit_points)[kDirections],
                                  double sample_interval_ns,
                                  const std::vector<double> (&waveform_sum)[kDirections],
                                  const long long (&mean_waveform_count)[kDirections]);

}  // namespace DeconvCommon
