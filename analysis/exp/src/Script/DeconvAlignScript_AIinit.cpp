#include "Script/DeconvAlignScript_AIinit.h"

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

#include "Algorithm/AnalysisPlotUtils.h"
#include "Algorithm/AnalysisUtils.h"
#include "Algorithm/Deconvolution/DeconvAlignment_AIinit.h"
#include "Algorithm/Deconvolution/DeconvInit_AIinit.h"
#include "Algorithm/WaveformAnalysis.h"
#include "Detector/Detector.h"
#include "Detector/DetectorFactory.h"
#include "Event/DataModel.h"
#include "Script/Base/ScriptFactory.h"

using DeconvAlignment::AlignmentPass;
using DeconvAlignment::ReferenceLine;
using DeconvAlignment::SelectedCluster;
using DeconvAlignment::TierMask;
using DeconvAlignment::UpdateClusterResidual;

DeconvAlignScript_AIinit::AlignParams DeconvAlignScript_AIinit::LoadAlignParams() const {
  AlignParams p;
  p.common = DeconvInit::LoadCommonConfig(GetConfig(), m_scriptConfig);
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

bool DeconvAlignScript_AIinit::Validate() const {
  const auto p = LoadAlignParams();
  if (!(p.clusterSelectionWindow > 0.) || !(p.alignment.refineNSigma > 0.) || p.alignment.maxIterations < 1 ||
      !(p.alignment.zRange > 0.) || p.alignmentMaxMaxAmp < 0. || p.alignmentMaxClusterAmp < 0. ||
      !(p.alignment.minimizerTolerance > 0.)) {
    std::cerr << "DeconvAlignScript_AIinit: invalid configuration.\n";
    return false;
  }
  return true;
}

void DeconvAlignScript_AIinit::Print() const {
  const auto p = LoadAlignParams();
  std::cout << "  DeconvAlignScript_AIinit Configuration:\n"
            << "  Deconv input: " << DeconvInit::ResolveOutputPath(GetOutputDir(), p.common.deconvFile) << '\n'
            << "  Aligned cluster output: " << DeconvInit::ResolveOutputPath(GetOutputDir(), p.common.alignedFile)
            << '\n'
            << "  Cluster selection window: " << p.clusterSelectionWindow << " mm\n"
            << "  Refine-alignment residual cut: +/-" << p.alignment.refineNSigma << " Gaussian sigma\n"
            << "  Alignment maximum iterations: " << p.alignment.maxIterations << '\n'
            << "  Alignment z: " << (p.alignment.fitZ ? "fit" : "fixed") << ", range=" << p.alignment.zRange << " mm\n"
            << "  Alignment convergence: position=" << p.alignment.positionTolerance
            << " mm, z=" << p.alignment.zTolerance << " mm, rotation=" << p.alignment.rotationTolerance
            << " rad, covariance=" << p.alignment.covarianceTolerance << ", chi2=" << p.alignment.chi2Tolerance
            << ", minimizerTol=" << p.alignment.minimizerTolerance << '\n'
            << "  Alignment maxAmp cut (non-saturated event): "
            << (p.alignmentMaxMaxAmp > 0. ? Form("< %.1f ADC", p.alignmentMaxMaxAmp) : "disabled") << '\n'
            << "  Alignment cluster maxAmp cut: "
            << (p.alignmentMaxClusterAmp > 0. ? Form("< %.1f ADC", p.alignmentMaxClusterAmp) : "disabled") << '\n'
            << "  Require both directions: " << (p.requireBothDirections ? "yes" : "no") << '\n';
  p.common.cuts.Print();
}

bool DeconvAlignScript_AIinit::Execute() {
  if (!Validate()) return false;
  auto p = LoadAlignParams();

  const std::string deconvFile = DeconvInit::ResolveOutputPath(GetOutputDir(), p.common.deconvFile);
  TFile fDeconvIn(deconvFile.c_str(), "READ");
  auto* tDeconvIn = fDeconvIn.Get<TTree>("DeconvTree_Normal");
  if (!tDeconvIn) {
    std::cerr << "DeconvAlignScript_AIinit: no DeconvTree_Normal in " << deconvFile << std::endl;
    return false;
  }

  // 1. 粗对齐选样与三参数粗对齐（可选按事例或按簇剔除饱和事例）
  DeconvCuts coarseCuts = p.common.cuts;
  if (p.alignmentMaxClusterAmp > 0.) {
    const int alignAmpLim = static_cast<int>(std::lround(p.alignmentMaxClusterAmp));
    coarseCuts.clusterMaxMaxAmp =
        coarseCuts.clusterMaxMaxAmp > 0 ? std::min(coarseCuts.clusterMaxMaxAmp, alignAmpLim) : alignAmpLim;
  }
  auto coarse = CollectCoarseAlignmentClusters(*tDeconvIn, coarseCuts, p.alignmentMaxMaxAmp);
  if (coarse.clusters.empty()) {
    std::cerr << "DeconvAlignScript_AIinit: no unambiguous single-cluster events for coarse alignment.\n";
    return false;
  }
  for (const auto& [detID, detector] : coarse.detectors) {
    std::cout << "DUT " << detID << " coarse alignment uses " << coarse.eventCount[detID]
              << " position-independent single-cluster events.\n";
    if (!DeconvAlignment::RunDetectorAlignment(coarse.clusters, detector, p.common.cuts, AlignmentPass::CoarseOnly,
                                               p.alignment)) {
      std::cerr << "DeconvAlignScript_AIinit: coarse-alignment warning for DUT " << detID << std::endl;
    }
  }

  // 2. 粗对齐坐标下正式选簇
  auto selection = SelectMatchedClusters(*tDeconvIn, coarse.detectors, p.common.cuts, p.clusterSelectionWindow,
                                         p.requireBothDirections);
  if (selection.clusters.empty()) {
    std::cerr << "DeconvAlignScript_AIinit: no cluster survived selection.\n";
    return false;
  }
  auto& selectedClusters = selection.clusters;
  auto& alignedDetectors = coarse.detectors;
  const auto& counts = selection.counts;

  const int nTier = selectedClusters.front().cluster.n_tier;
  const auto tierZ = selectedClusters.front().cluster.z_vec;
  if (nTier < 2 || tierZ.size() != static_cast<size_t>(nTier)) return false;
  for (const auto& record : selectedClusters) {
    if (record.cluster.n_tier != nTier || record.cluster.z_vec != tierZ) {
      std::cerr << "DeconvAlignScript_AIinit: inconsistent tier positions in clusters.\n";
      return false;
    }
  }

  // 3. 完整协方差迭代精对齐（可选按事例 alignmentMaxMaxAmp 或按簇 alignmentMaxClusterAmp 剔除饱和）并更新最终 5 sigma mask
  std::vector<SelectedCluster> fineAlignClusters;
  const bool useFineAmpCut = (p.alignmentMaxMaxAmp > 0. || p.alignmentMaxClusterAmp > 0.);
  if (useFineAmpCut) {
    std::map<std::pair<int, int>, bool> eventSaturated;
    if (p.alignmentMaxMaxAmp > 0.) {
      for (const auto& selected : selectedClusters) {
        if (selected.cluster.maxAmp >= p.alignmentMaxMaxAmp) {
          eventSaturated[{selected.dutID, selected.event}] = true;
        }
      }
    }
    fineAlignClusters.reserve(selectedClusters.size());
    for (const auto& selected : selectedClusters) {
      if (p.alignmentMaxMaxAmp > 0. && eventSaturated[{selected.dutID, selected.event}]) continue;
      if (p.alignmentMaxClusterAmp > 0. && selected.cluster.maxAmp >= p.alignmentMaxClusterAmp) continue;
      fineAlignClusters.push_back(selected);
    }
    std::cout << "DeconvAlignScript_AIinit: fine alignment uses " << fineAlignClusters.size() << "/"
              << selectedClusters.size() << " non-saturated cluster entries.\n";
  }
  auto& alignSample = useFineAmpCut ? fineAlignClusters : selectedClusters;
  for (const auto& [detID, detector] : alignedDetectors) {
    const bool hasSelected = std::any_of(alignSample.begin(), alignSample.end(),
                                         [detID](const SelectedCluster& selected) { return selected.dutID == detID; });
    if (!hasSelected) continue;
    if (!DeconvAlignment::RunDetectorAlignment(alignSample, detector, p.common.cuts, AlignmentPass::FineOnly,
                                               p.alignment)) {
      std::cerr << "DeconvAlignScript_AIinit: fine alignment failed for DUT " << detID << std::endl;
      return false;
    }
  }
  for (auto& selected : selectedClusters) {
    const auto detector = alignedDetectors[selected.dutID];
    if (detector) UpdateClusterResidual(selected, *detector, p.common.cuts);
  }

  TierMask refinedTierMask(selectedClusters.size(), std::vector<unsigned char>(nTier, 0));
  for (const auto& [detID, detector] : alignedDetectors) {
    const TierMask detectorMask =
        DeconvAlignment::BuildAlignmentTierMask(selectedClusters, detector, nTier, p.alignment.refineNSigma);
    for (size_t index = 0; index < selectedClusters.size(); ++index) {
      if (selectedClusters[index].dutID == detID) {
        refinedTierMask[index] = detectorMask[index];
      }
    }
  }

  // 4. 写出对齐后的 cluster 与几何文件（DeconvAligned_t0.root）
  const std::string alignedFile = DeconvInit::ResolveOutputPath(GetOutputDir(), p.common.alignedFile);
  if (!WriteAlignedClusters(alignedFile, selectedClusters, refinedTierMask, alignedDetectors, counts)) {
    return false;
  }

  fDeconvIn.Close();
  std::cout << "DeconvAlignScript_AIinit output: " << alignedFile << std::endl;
  return true;
}

REGISTER_SCRIPT("DeconvAlignScript_AIinit", DeconvAlignScript_AIinit);

DeconvAlignScript_AIinit::CoarseAlignmentInput DeconvAlignScript_AIinit::CollectCoarseAlignmentClusters(
    TTree& deconvTree, const DeconvCuts& cuts, double alignmentMaxMaxAmp) {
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

    const auto detector = DetectorFactory::GetInstance().GetDetector(dutID);
    if (!detector) continue;
    result.detectors[dutID] = detector;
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
DeconvAlignScript_AIinit::ClusterSelectionResult DeconvAlignScript_AIinit::SelectMatchedClusters(
    TTree& deconvTree, const std::map<int, std::shared_ptr<Detector>>& alignedDetectors, const DeconvCuts& cuts,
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
    if (detectorIt == alignedDetectors.end() || !detectorIt->second) continue;
    const auto& detector = detectorIt->second;

    const ClusterDeconv* selected[2]{};
    int validClusters[2]{};
    double selectedDistance[2] = {std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
    for (const auto& cluster : *clustersIn) {
      if (!IsClusterDeconvCandidate(cluster, cuts)) continue;
      if (cluster.isValid && !cluster.isBad) ++validClusters[cluster.type];
      double referenceK = 0., referenceB = 0.;
      ReferenceLine(*detector, *trackPtr, cluster.type, referenceK, referenceB);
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
      UpdateClusterResidual(output, *detector, cuts);
      result.clusters.push_back(std::move(output));
    }
  }
  deconvTree.ResetBranchAddresses();
  return result;
}

// 第 3 步：写出对齐后的选中 cluster、5-sigma tierMask、几何与选簇统计。
bool DeconvAlignScript_AIinit::WriteAlignedClusters(const std::string& alignedFile,
                                                    const std::vector<SelectedCluster>& selectedClusters,
                                                    const TierMask& refinedTierMask,
                                                    const std::map<int, std::shared_ptr<Detector>>& alignedDetectors,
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
    if (!detector) continue;
    alignmentDutID = detID;
    const TVector3 position = detector->GetPos();
    const TVector3 rotation = detector->GetRot();
    const TVector3 correctionPosition = detector->GetAlignPos();
    const TVector3 correctionRotation = detector->GetAlignRot();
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
