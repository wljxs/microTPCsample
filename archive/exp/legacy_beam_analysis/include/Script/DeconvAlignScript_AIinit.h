#pragma once

#include <map>
#include <memory>
#include <string>
#include <vector>

#include "Algorithm/Deconvolution/DeconvAlignment_AIinit.h"
#include "Algorithm/Deconvolution/DeconvInit_AIinit.h"
#include "Script/Base/IScript.h"

class Detector;
class TTree;

// DUT 对齐与选簇入口：读取 DeConvInfo.root，依次执行粗对齐、选簇、协方差迭代精对齐，写出 DeconvAligned_t0.root。
class DeconvAlignScript_AIinit : public IScript {
 public:
  DeconvAlignScript_AIinit() = default;
  ~DeconvAlignScript_AIinit() override = default;

  std::string GetName() const override { return "DeconvAlignScript_AIinit"; }
  std::string GetDescription() const override { return "DUT alignment and post-alignment cluster selection"; }

  void LoadConfig(const json& config) override { m_scriptConfig = config; }
  bool Validate() const override;
  void Print() const override;
  bool Execute() override;

 private:
  struct SelectionCounts {
    int noCandidate[2]{};
    int rejectedBad[2]{};
    int rejectedMultiplicity[2]{};
    int rejectedWindow[2]{};
  };

  struct CoarseAlignmentInput {
    std::vector<DeconvAlignment::SelectedCluster> clusters;
    std::map<int, std::shared_ptr<Detector>> detectors;
    std::map<int, int> eventCount;
  };

  struct ClusterSelectionResult {
    std::vector<DeconvAlignment::SelectedCluster> clusters;
    SelectionCounts counts;
  };

  struct AlignParams {
    DeconvInit::CommonConfig common;
    double clusterSelectionWindow = 5.;  // mm
    bool requireBothDirections = true;
    double alignmentMaxMaxAmp = 0.;      // <=0 不限制；>0 仅用非饱和事例（双方向 maxAmp < 阈值）参与粗/精对齐
    double alignmentMaxClusterAmp = 0.;  // <=0 不限制；>0 仅用非饱和簇（单方向 maxAmp < 阈值）参与粗/精对齐（兼容 AIinit2）
    DeconvAlignment::AlignmentOptions alignment;
  };

  AlignParams LoadAlignParams() const;
  static CoarseAlignmentInput CollectCoarseAlignmentClusters(TTree& deconvTree, const DeconvCuts& cuts,
                                                             double alignmentMaxMaxAmp);
  static ClusterSelectionResult SelectMatchedClusters(TTree& deconvTree,
                                                      const std::map<int, std::shared_ptr<Detector>>& alignedDetectors,
                                                      const DeconvCuts& cuts, double selectionWindow,
                                                      bool requireBothDirections);
  static bool WriteAlignedClusters(const std::string& alignedFile,
                                   const std::vector<DeconvAlignment::SelectedCluster>& selectedClusters,
                                   const DeconvAlignment::TierMask& refinedTierMask,
                                   const std::map<int, std::shared_ptr<Detector>>& alignedDetectors,
                                   const SelectionCounts& counts);

  json m_scriptConfig = json::object();
};
