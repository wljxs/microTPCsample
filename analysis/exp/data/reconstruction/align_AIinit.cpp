// 独立选簇与 DUT 对齐入口：所选方法的反卷积文件 -> DeconvAligned_t0.root（不读取原始波形）

#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TVector3.h>

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <string>
#include <vector>

#include "solver/analysis_utils_AIinit.h"
#include "alignment/deconv_alignment_AIinit.h"
#include "solver/deconv_common_AIinit.h"
#include "waveform/waveform_AIinit.h"
#include "io/exp_config_AIinit.h"
#include "model/data_model_AIinit.h"

using DeconvAlignment::AlignmentPass;
using DeconvAlignment::ReferenceLine;
using DeconvAlignment::SelectedCluster;
using DeconvAlignment::TierMask;
using DeconvAlignment::UpdateClusterResidual;


namespace {

struct AlignParams {
  DeconvCommon::CommonConfig common;
  DeconvAlignment::AlignmentOptions alignment;
  double clusterSelectionWindow = 5.0;
  bool requireBothDirections = true;
  double alignmentMaxMaxAmp = 0.;
  double alignmentMaxClusterAmp = 0.;
};

struct SelectionCounts {
  int noCandidate[2]{};
  int rejectedBad[2]{};
  int rejectedMultiplicity[2]{};
  int rejectedWindow[2]{};
};

struct CoarseAlignmentInput {
  std::vector<SelectedCluster> clusters;
  std::map<int, PlaneGeometry> detectors;
  std::map<int, int> eventCount;
};

struct ClusterSelectionResult {
  std::vector<SelectedCluster> clusters;
  SelectionCounts counts;
};

AlignParams LoadAlignParams(const exp_reco::RunContext& ctx) {
  AlignParams p;
  p.common = DeconvCommon::LoadCommonConfig(ctx);
  const auto& m = p.common.merged;
  p.clusterSelectionWindow = m.value("clusterSelectionWindow", p.clusterSelectionWindow);
  p.requireBothDirections = m.value("requireBothDirections", p.requireBothDirections);
  p.alignmentMaxMaxAmp = m.value("alignmentMaxMaxAmp", p.alignmentMaxMaxAmp);
  p.alignmentMaxClusterAmp = m.value("alignmentMaxClusterAmp", p.alignmentMaxClusterAmp);
  p.alignment.refineNSigma = m.value("alignmentRefineNSigma", p.alignment.refineNSigma);
  p.alignment.maxIterations = m.value("alignmentMaxIterations", p.alignment.maxIterations);
  p.alignment.positionTolerance = m.value("alignmentPositionTolerance", p.alignment.positionTolerance);
  p.alignment.zTolerance = m.value("alignmentZTolerance", p.alignment.zTolerance);
  p.alignment.rotationTolerance = m.value("alignmentRotationTolerance", p.alignment.rotationTolerance);
  p.alignment.covarianceTolerance = m.value("alignmentCovarianceTolerance", p.alignment.covarianceTolerance);
  p.alignment.chi2Tolerance = m.value("alignmentChi2Tolerance", p.alignment.chi2Tolerance);
  p.alignment.minimizerTolerance = m.value("alignmentMinimizerTolerance", p.alignment.minimizerTolerance);
  p.alignment.zRange = m.value("alignmentZRange", p.alignment.zRange);
  p.alignment.fitZ = m.value("alignmentFitZ", p.alignment.fitZ);
  return p;
}


CoarseAlignmentInput CollectCoarseAlignmentClusters(
    TTree& deconvTree, const exp_reco::RunContext& ctx, const DeconvCuts& cuts, double alignmentMaxMaxAmp) {
  CoarseAlignmentInput result;
  int evtID = 0, dutID = 0;
  Track* trackPtr = nullptr;
  std::vector<ClusterDeconv>* clustersIn = nullptr;
  deconvTree.SetBranchAddress("eventID", &evtID);
  deconvTree.SetBranchAddress("dutID", &dutID);
  deconvTree.SetBranchAddress("track", &trackPtr);
  deconvTree.SetBranchAddress("ClusterDeconvs", &clustersIn);

  const Long64_t nEntries = deconvTree.GetEntries();
  for (Long64_t entry = 0; entry < nEntries; ++entry) {
    deconvTree.GetEntry(entry);
    if (!trackPtr || !clustersIn) continue;

    const ClusterDeconv* unique[2]{};
    int validClusters[2]{};
    for (const auto& cluster : *clustersIn) {
      if (!IsClusterDeconvCandidate(cluster, cuts) || !cluster.isValid || cluster.isBad) {
        continue;
      }
      ++validClusters[cluster.type];
      unique[cluster.type] = &cluster;
    }
    if (validClusters[0] != 1 || validClusters[1] != 1) continue;
    if (alignmentMaxMaxAmp > 0. &&
        (unique[0]->maxAmp >= alignmentMaxMaxAmp || unique[1]->maxAmp >= alignmentMaxMaxAmp)) {
      continue;
    }

    const PlaneGeometry* detPtr = ctx.FindPlane(dutID);
    if (!detPtr) continue;
    result.detectors.emplace(dutID, *detPtr);
    ++result.eventCount[dutID];
    for (int type = 0; type < 2; ++type) {
      SelectedCluster output;
      output.event = evtID;
      output.dutID = dutID;
      output.referenceTrack = *trackPtr;
      output.cluster = *unique[type];
      result.clusters.push_back(std::move(output));
    }
  }
  deconvTree.ResetBranchAddresses();
  return result;
}

// 第 2 步：在粗对齐后的局域坐标系中正式选择最接近参考径迹的候选 cluster。
ClusterSelectionResult SelectMatchedClusters(
    TTree& deconvTree, const std::map<int, PlaneGeometry>& alignedDetectors, const DeconvCuts& cuts,
    double selectionWindow, bool requireBothDirections) {
  ClusterSelectionResult result;
  int evtID = 0, dutID = 0;
  Track* trackPtr = nullptr;
  std::vector<ClusterDeconv>* clustersIn = nullptr;
  deconvTree.SetBranchAddress("eventID", &evtID);
  deconvTree.SetBranchAddress("dutID", &dutID);
  deconvTree.SetBranchAddress("track", &trackPtr);
  deconvTree.SetBranchAddress("ClusterDeconvs", &clustersIn);

  const Long64_t nEntries = deconvTree.GetEntries();
  for (Long64_t entry = 0; entry < nEntries; ++entry) {
    deconvTree.GetEntry(entry);
    if (!trackPtr || !clustersIn) continue;
    const auto detectorIt = alignedDetectors.find(dutID);
    if (detectorIt == alignedDetectors.end()) continue;
    const auto& detector = detectorIt->second;

    const ClusterDeconv* selected[2]{};
    int validClusters[2]{};
    double selectedDistance[2] = {std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
    for (const auto& cluster : *clustersIn) {
      if (!IsClusterDeconvCandidate(cluster, cuts)) continue;
      if (cluster.isValid && !cluster.isBad) ++validClusters[cluster.type];
      double referenceK = 0., referenceB = 0.;
      ReferenceLine(detector, *trackPtr, cluster.type, referenceK, referenceB);
      if (!std::isfinite(referenceK)) continue;
      const double referencePosition = referenceB + referenceK * cuts.z_ref_position;
      const double distance = std::abs(cluster.chargeposition * cuts.pitchwidth[cluster.type] - referencePosition);
      if (distance < selectedDistance[cluster.type]) {
        selectedDistance[cluster.type] = distance;
        selected[cluster.type] = &cluster;
      }
    }

    // 依次检查坏道、多重性和匹配窗口；最近候选经过坏道时直接拒绝。
    bool accept[2]{};
    for (int type = 0; type < 2; ++type) {
      if (!selected[type]) {
        ++result.counts.noCandidate[type];
      } else if (selected[type]->isBad || !selected[type]->isValid) {
        ++result.counts.rejectedBad[type];
      } else if (validClusters[type] != 1) {
        ++result.counts.rejectedMultiplicity[type];
      } else if (selectedDistance[type] > selectionWindow) {
        ++result.counts.rejectedWindow[type];
      } else {
        accept[type] = true;
      }
    }
    if (requireBothDirections && (!accept[0] || !accept[1])) continue;

    for (int type = 0; type < 2; ++type) {
      if (!accept[type]) continue;
      SelectedCluster output;
      output.event = evtID;
      output.dutID = dutID;
      output.selectionResidual = selectedDistance[type];
      output.referenceTrack = *trackPtr;
      output.cluster = *selected[type];
      UpdateClusterResidual(output, detector, cuts);
      result.clusters.push_back(std::move(output));
    }
  }
  deconvTree.ResetBranchAddresses();
  return result;
}

// 第 3 步：写出对齐后的选中 cluster、5-sigma tierMask、几何与选簇统计。
bool WriteAlignedClusters(const std::string& alignedFile,
                          const std::vector<SelectedCluster>& selectedClusters,
                          const TierMask& refinedTierMask,
                          const std::map<int, PlaneGeometry>& alignedDetectors,
                          const SelectionCounts& counts) {
  const auto parent = std::filesystem::path(alignedFile).parent_path();
  if (!parent.empty()) std::filesystem::create_directories(parent);
  TFile fAligned(alignedFile.c_str(), "RECREATE");
  if (fAligned.IsZombie()) return false;

  int outEvent = 0, outDutID = 0;
  double outSelectionResidual = 0.;
  std::vector<unsigned char> outTierMask;
  ClusterDeconv* outCluster = nullptr;
  ClusterResidual* outResidual = nullptr;
  TTree alignedTree("alignedClusters", "Post-alignment selected clusters and refined tier masks");
  alignedTree.Branch("event", &outEvent);
  alignedTree.Branch("dutID", &outDutID);
  alignedTree.Branch("selectionResidual", &outSelectionResidual);
  alignedTree.Branch("tierMask", &outTierMask);
  alignedTree.Branch("cluster", &outCluster);
  alignedTree.Branch("residual", &outResidual);
  for (size_t i = 0; i < selectedClusters.size(); ++i) {
    outEvent = selectedClusters[i].event;
    outDutID = selectedClusters[i].dutID;
    outSelectionResidual = selectedClusters[i].selectionResidual;
    outTierMask = refinedTierMask[i];
    ClusterDeconv c = selectedClusters[i].cluster;
    ClusterResidual r = selectedClusters[i].residual;
    outCluster = &c;
    outResidual = &r;
    alignedTree.Fill();
  }

  int alignmentDutID = 0;
  double alignmentPosition[3]{}, alignmentRotation[3]{};
  double alignmentCorrectionPosition[3]{}, alignmentCorrectionRotation[3]{};
  TTree alignmentTree("alignment", "全样本对齐后的 DUT 几何");
  alignmentTree.Branch("dutID", &alignmentDutID);
  alignmentTree.Branch("position", alignmentPosition, "position[3]/D");
  alignmentTree.Branch("rotation", alignmentRotation, "rotation[3]/D");
  alignmentTree.Branch("alignmentPosition", alignmentCorrectionPosition, "alignmentPosition[3]/D");
  alignmentTree.Branch("alignmentRotation", alignmentCorrectionRotation, "alignmentRotation[3]/D");
  for (const auto& [detID, detector] : alignedDetectors) {
    alignmentDutID = detID;
    const TVector3 position = detector.Pos();
    const TVector3 rotation = detector.Rot();
    const TVector3 correctionPosition = detector.AlignPos();
    const TVector3 correctionRotation = detector.AlignRot();
    for (int axis = 0; axis < 3; ++axis) {
      alignmentPosition[axis] = position[axis];
      alignmentRotation[axis] = rotation[axis];
      alignmentCorrectionPosition[axis] = correctionPosition[axis];
      alignmentCorrectionRotation[axis] = correctionRotation[axis];
    }
    alignmentTree.Fill();
  }

  int selectionType = 0;
  int selectionNoCandidate = 0, selectionRejectedBad = 0;
  int selectionRejectedMultiplicity = 0, selectionRejectedWindow = 0;
  TTree selectionSummary("clusterSelectionSummary", "Cluster selection rejection counts");
  selectionSummary.Branch("type", &selectionType);
  selectionSummary.Branch("noCandidate", &selectionNoCandidate);
  selectionSummary.Branch("rejectedBad", &selectionRejectedBad);
  selectionSummary.Branch("rejectedMultiplicity", &selectionRejectedMultiplicity);
  selectionSummary.Branch("rejectedWindow", &selectionRejectedWindow);
  for (selectionType = 0; selectionType < 2; ++selectionType) {
    selectionNoCandidate = counts.noCandidate[selectionType];
    selectionRejectedBad = counts.rejectedBad[selectionType];
    selectionRejectedMultiplicity = counts.rejectedMultiplicity[selectionType];
    selectionRejectedWindow = counts.rejectedWindow[selectionType];
    selectionSummary.Fill();
  }

  alignedTree.Write();
  alignmentTree.Write();
  selectionSummary.Write();
  TNamed("lengthUnit", "mm").Write();
  fAligned.Close();
  return true;
}

}  // namespace

int main(int argc, char* argv[]) {
  if (argc != 3) {
    std::cerr << "Usage: " << argv[0] << " <config_json> <output_dir>\n";
    return 1;
  }
  exp_reco::RunContext ctx;
  if (!exp_reco::LoadRunContext(argv[1], argv[2], "DeconvAlignScript_AIinit", ctx)) return 1;
  auto p = LoadAlignParams(ctx);
  if (!(p.clusterSelectionWindow > 0.) || !(p.alignment.refineNSigma > 0.) || p.alignment.maxIterations < 1 ||
      !(p.alignment.zRange > 0.) || p.alignmentMaxMaxAmp < 0. || p.alignmentMaxClusterAmp < 0. ||
      !(p.alignment.minimizerTolerance > 0.)) {
    std::cerr << "[exp_align] Invalid configuration.\n";
    return 1;
  }

  const std::string deconvFile = exp_reco::ResolveOutputPath(ctx.output_dir, p.common.ReconstructionInput());
  TFile fDeconvIn(deconvFile.c_str(), "READ");
  auto* tDeconvIn = fDeconvIn.Get<TTree>("DeconvTree_Normal");
  if (!tDeconvIn) {
    std::cerr << "[exp_align] No DeconvTree_Normal in " << deconvFile << "\n";
    return 1;
  }

  // 1. 粗对齐
  DeconvCuts coarseCuts = p.common.cuts;
  if (p.alignmentMaxClusterAmp > 0.) {
    const int alignAmpLim = static_cast<int>(std::lround(p.alignmentMaxClusterAmp));
    coarseCuts.clusterMaxMaxAmp =
        coarseCuts.clusterMaxMaxAmp > 0 ? std::min(coarseCuts.clusterMaxMaxAmp, alignAmpLim) : alignAmpLim;
  }
  auto coarse = CollectCoarseAlignmentClusters(*tDeconvIn, ctx, coarseCuts, p.alignmentMaxMaxAmp);
  if (coarse.clusters.empty()) return 1;
  for (auto& [detID, detector] : coarse.detectors) {
    std::cout << "DUT " << detID << " coarse alignment uses " << coarse.eventCount[detID]
              << " position-independent single-cluster events.\n";
    DeconvAlignment::RunDetectorAlignment(coarse.clusters, detector, p.common.cuts, AlignmentPass::CoarseOnly,
                                          p.alignment);
  }

  // 2. 粗对齐坐标下正式选簇
  auto selection = SelectMatchedClusters(*tDeconvIn, coarse.detectors, p.common.cuts, p.clusterSelectionWindow,
                                         p.requireBothDirections);
  if (selection.clusters.empty()) return 1;
  auto& selectedClusters = selection.clusters;
  auto& alignedDetectors = coarse.detectors;
  const int nTier = selectedClusters.front().cluster.n_tier;
  const auto tierZ = selectedClusters.front().cluster.z_vec;
  if (nTier < 2 || tierZ.size() != static_cast<size_t>(nTier)) return 1;

  // 3. 协方差迭代精对齐并生成最终 5 sigma mask
  std::vector<SelectedCluster> fineAlignClusters;
  const bool useFineAmpCut = (p.alignmentMaxMaxAmp > 0. || p.alignmentMaxClusterAmp > 0.);
  if (useFineAmpCut) {
    std::map<std::pair<int, int>, bool> eventSaturated;
    if (p.alignmentMaxMaxAmp > 0.) {
      for (const auto& selected : selectedClusters) {
        if (selected.cluster.maxAmp >= p.alignmentMaxMaxAmp) eventSaturated[{selected.dutID, selected.event}] = true;
      }
    }
    for (const auto& selected : selectedClusters) {
      if (p.alignmentMaxMaxAmp > 0. && eventSaturated[{selected.dutID, selected.event}]) continue;
      if (p.alignmentMaxClusterAmp > 0. && selected.cluster.maxAmp >= p.alignmentMaxClusterAmp) continue;
      fineAlignClusters.push_back(selected);
    }
  }
  auto& alignSample = useFineAmpCut ? fineAlignClusters : selectedClusters;
  for (auto& [detID, detector] : alignedDetectors) {
    const bool hasSelected = std::any_of(alignSample.begin(), alignSample.end(),
                                         [detID](const SelectedCluster& s) { return s.dutID == detID; });
    if (!hasSelected) continue;
    if (!DeconvAlignment::RunDetectorAlignment(alignSample, detector, p.common.cuts, AlignmentPass::FineOnly,
                                               p.alignment)) {
      std::cerr << "[exp_align] Fine alignment failed for DUT " << detID << "\n";
      return 1;
    }
  }
  for (auto& selected : selectedClusters) {
    auto it = alignedDetectors.find(selected.dutID);
    if (it != alignedDetectors.end()) UpdateClusterResidual(selected, it->second, p.common.cuts);
  }

  TierMask refinedTierMask(selectedClusters.size(), std::vector<unsigned char>(nTier, 0));
  for (auto& [detID, detector] : alignedDetectors) {
    const TierMask detectorMask =
        DeconvAlignment::BuildAlignmentTierMask(selectedClusters, detector, nTier, p.alignment.refineNSigma);
    for (size_t index = 0; index < selectedClusters.size(); ++index) {
      if (selectedClusters[index].dutID == detID) refinedTierMask[index] = detectorMask[index];
    }
  }

  // 4. 写出 DeconvAligned_t0.root
  const std::string alignedFile = exp_reco::ResolveOutputPath(ctx.output_dir, p.common.alignedFile);
  if (!WriteAlignedClusters(alignedFile, selectedClusters, refinedTierMask, alignedDetectors, selection.counts)) {
    return 1;
  }
  fDeconvIn.Close();
  std::cout << "[exp_align] Output: " << alignedFile << "\n";
  return 0;
}
