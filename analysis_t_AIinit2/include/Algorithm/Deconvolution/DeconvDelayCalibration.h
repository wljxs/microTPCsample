#pragma once

#include "Algorithm/Deconvolution/DeconvCuts.h"

#include <Eigen/Dense>

#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>

class Detector;
class RawDataParser;
class TTree;

namespace DeconvDelayCalibration {

constexpr int kDirections = 2;
constexpr int kStrips = 256;

struct Settings {
  long long entries = 0;
  double sampleInterval = 25.;  // ns
  double scanMin = 0.;          // ns
  double scanMax = 125.;        // ns
  double scanStep = 1.;         // ns
  int minimumHits = 20;
  std::string outputFile;
  const std::vector<double>* eventTimeShiftNs = nullptr;
  bool usePerStripDelay = false;
  bool useRelativeChannelDelay = false;
};

struct Result {
  std::array<std::array<double, kStrips>, kDirections> delayMap{};  // ns
  std::array<double, kDirections> directionDelay{};                 // ns
};

// 使用与主反卷积相同的原始波形特征 cut 标定方向和逐 strip delay。
// 不应用 NNLS、rnorm 或 cluster cut；低统计、坏道和拟合失败的 strip
// 使用对应方向的公共 delay。
bool Calibrate(
    RawDataParser& parser,
    TTree& trackTree,
    const std::vector<std::shared_ptr<Detector>>& detectors,
    const std::map<int, std::map<int, std::vector<float>>>& pedestal,
    const Eigen::MatrixXd (&response)[kDirections],
    const DeconvCuts& cuts,
    const Settings& settings,
    Result& result);

}  // namespace DeconvDelayCalibration
