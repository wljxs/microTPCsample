#include "Script/DeconvAlignScript_AIinit.h"

#include "Algorithm/AnalysisPlotUtils.h"
#include "Algorithm/AnalysisUtils.h"
#include "Algorithm/Deconvolution/DeconvInit_AIinit.h"
#include "Algorithm/WaveformAnalysis.h"
#include "Detector/Detector.h"
#include "Detector/DetectorFactory.h"
#include "Event/DataModel.h"
#include "Script/Base/ScriptFactory.h"

#include <Eigen/Dense>

#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TVector3.h>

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

namespace {

using DeconvAlignment::AlignmentPass;
using DeconvAlignment::ReferenceLine;
using DeconvAlignment::SelectedCluster;
using DeconvAlignment::TierMask;
using DeconvAlignment::UpdateClusterResidual;

struct SelectionCounts {
  int noCandidate[2]{};
  int rejectedBad[2]{};
  int rejectedMultiplicity[2]{};
  int rejectedWindow[2]{};
};

struct TierCovarianceResult {
  Eigen::VectorXd bias[2];
  Eigen::MatrixXd covariance[2];
  Eigen::MatrixXd meanRemovedCovariance[2];
  Eigen::MatrixXd lineRemovedCovariance[2];
  Eigen::MatrixXi pairCount[2];
  int count[2]{};
};

// 第 1 步：只按 cluster 自身质量和 X/Y 多重性收集无歧义单 cluster 事例用于粗对齐。
bool CollectCoarseAlignmentClusters(
    TTree& deconvTree, const DeconvCuts& cuts,
    std::vector<SelectedCluster>& coarseClusters,
    std::map<int, std::shared_ptr<Detector>>& alignedDetectors,
    std::map<int, int>& coarseEventCount) {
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
      if (!IsClusterDeconvCandidate(cluster, cuts) ||
          !cluster.isValid || cluster.isBad) {
        continue;
      }
      ++validClusters[cluster.type];
      unique[cluster.type] = &cluster;
    }
    if (validClusters[0] != 1 || validClusters[1] != 1) continue;

    const auto detector = DetectorFactory::GetInstance().GetDetector(dutID);
    if (!detector) continue;
    alignedDetectors[dutID] = detector;
    ++coarseEventCount[dutID];
    for (int type = 0; type < 2; ++type) {
      SelectedCluster output;
      output.event = evtID;
      output.dutID = dutID;
      output.referenceTrack = *trackPtr;
      output.cluster = *unique[type];
      coarseClusters.push_back(std::move(output));
    }
  }
  deconvTree.ResetBranchAddresses();
  return !coarseClusters.empty();
}

// 第 2 步：在粗对齐后的局域坐标系中正式选择最接近参考径迹的候选 cluster。
bool SelectMatchedClusters(
    TTree& deconvTree,
    const std::map<int, std::shared_ptr<Detector>>& alignedDetectors,
    const DeconvCuts& cuts, double selectionWindow, bool requireBothDirections,
    std::vector<SelectedCluster>& selectedClusters, SelectionCounts& counts) {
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
    double selectedDistance[2] = {std::numeric_limits<double>::infinity(),
                                  std::numeric_limits<double>::infinity()};
    for (const auto& cluster : *clustersIn) {
      if (!IsClusterDeconvCandidate(cluster, cuts)) continue;
      if (cluster.isValid && !cluster.isBad) ++validClusters[cluster.type];
      double referenceK = 0., referenceB = 0.;
      ReferenceLine(*detector, *trackPtr, cluster.type, referenceK, referenceB);
      if (!std::isfinite(referenceK)) continue;
      const double referencePosition =
          referenceB + referenceK * cuts.z_ref_position;
      const double distance = std::abs(
          cluster.chargeposition * cuts.pitchwidth[cluster.type] -
          referencePosition);
      if (distance < selectedDistance[cluster.type]) {
        selectedDistance[cluster.type] = distance;
        selected[cluster.type] = &cluster;
      }
    }

    // 依次检查坏道、多重性和匹配窗口；最近候选经过坏道时直接拒绝。
    bool accept[2]{};
    for (int type = 0; type < 2; ++type) {
      if (!selected[type]) {
        ++counts.noCandidate[type];
      } else if (selected[type]->isBad || !selected[type]->isValid) {
        ++counts.rejectedBad[type];
      } else if (validClusters[type] != 1) {
        ++counts.rejectedMultiplicity[type];
      } else if (selectedDistance[type] > selectionWindow) {
        ++counts.rejectedWindow[type];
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
      selectedClusters.push_back(std::move(output));
    }
  }
  deconvTree.ResetBranchAddresses();
  return !selectedClusters.empty();
}

// 第 3 步：在最终几何与固定 5 sigma mask 下估计逐层偏差和完整样本协方差。
bool EstimateTierCovariance(const std::vector<SelectedCluster>& selectedClusters,
                            const TierMask& refinedTierMask, int nTier,
                            const std::vector<double>& tierZ,
                            TierCovarianceResult& result) {
  const double meanZ =
      std::accumulate(tierZ.begin(), tierZ.end(), 0.) / static_cast<double>(nTier);
  double centeredZ2 = 0.;
  for (const double z : tierZ) centeredZ2 += (z - meanZ) * (z - meanZ);

  for (int type = 0; type < 2; ++type) {
    std::vector<Eigen::VectorXd> samples;
    for (size_t index = 0; index < selectedClusters.size(); ++index) {
      const auto& record = selectedClusters[index];
      if (record.cluster.type != type) continue;
      Eigen::VectorXd sample(nTier);
      bool complete = true;
      for (int tier = 0; tier < nTier; ++tier) {
        if (!refinedTierMask[index][tier] ||
            !std::isfinite(record.residual.residual[tier])) {
          complete = false;
          break;
        }
        sample[tier] = record.residual.residual[tier];
      }
      if (complete) samples.push_back(sample);
    }

    result.count[type] = samples.size();
    if (result.count[type] <= nTier) {
      std::cerr << "DeconvAlignScript_AIinit: insufficient covariance data for type "
                << type << std::endl;
      return false;
    }

    result.bias[type] = Eigen::VectorXd::Zero(nTier);
    for (const auto& sample : samples) result.bias[type] += sample;
    result.bias[type] /= result.count[type];

    result.covariance[type] = Eigen::MatrixXd::Zero(nTier, nTier);
    for (const auto& sample : samples) {
      const Eigen::VectorXd centered = sample - result.bias[type];
      result.covariance[type] += centered * centered.transpose();
    }
    result.covariance[type] /= result.count[type] - 1.;
    result.covariance[type] =
        0.5 * (result.covariance[type] + result.covariance[type].transpose());
    result.pairCount[type] = Eigen::MatrixXi::Constant(
        nTier, nTier, result.count[type]);

    // 构造两套诊断用投影协方差：去共同平移、去关于真实 z 的最佳直线。
    Eigen::VectorXd meanRemovedSum = Eigen::VectorXd::Zero(nTier);
    Eigen::VectorXd lineRemovedSum = Eigen::VectorXd::Zero(nTier);
    Eigen::MatrixXd meanRemovedProducts = Eigen::MatrixXd::Zero(nTier, nTier);
    Eigen::MatrixXd lineRemovedProducts = Eigen::MatrixXd::Zero(nTier, nTier);
    for (const auto& sample : samples) {
      const double meanResidual = sample.mean();
      const Eigen::VectorXd meanRemainder = sample.array() - meanResidual;
      double slopeNumerator = 0.;
      for (int tier = 0; tier < nTier; ++tier) {
        slopeNumerator +=
            (tierZ[tier] - meanZ) * (sample[tier] - meanResidual);
      }
      const double slope = centeredZ2 > 0. ? slopeNumerator / centeredZ2 : 0.;
      Eigen::VectorXd remainder(nTier);
      for (int tier = 0; tier < nTier; ++tier) {
        remainder[tier] =
            sample[tier] - meanResidual - slope * (tierZ[tier] - meanZ);
      }
      meanRemovedSum += meanRemainder;
      meanRemovedProducts += meanRemainder * meanRemainder.transpose();
      lineRemovedSum += remainder;
      lineRemovedProducts += remainder * remainder.transpose();
    }
    const double count = static_cast<double>(samples.size());
    result.meanRemovedCovariance[type] =
        (meanRemovedProducts -
         meanRemovedSum * meanRemovedSum.transpose() / count) /
        (count - 1.);
    result.lineRemovedCovariance[type] =
        (lineRemovedProducts -
         lineRemovedSum * lineRemovedSum.transpose() / count) /
        (count - 1.);
    result.meanRemovedCovariance[type] =
        0.5 * (result.meanRemovedCovariance[type] +
               result.meanRemovedCovariance[type].transpose());
    result.lineRemovedCovariance[type] =
        0.5 * (result.lineRemovedCovariance[type] +
               result.lineRemovedCovariance[type].transpose());
  }
  return true;
}

// 第 4 步：拟合全部选中 cluster 的 ClusterTrack，并写出 DeconvAnalysis_t0.root。
bool WriteAnalysisResults(
    const std::string& analysisFile, TFile& deconvInput,
    std::vector<SelectedCluster>& selectedClusters,
    const TierMask& refinedTierMask,
    const std::map<int, std::shared_ptr<Detector>>& alignedDetectors,
    const TierCovarianceResult& cov, const SelectionCounts& counts,
    const DeconvCuts& cuts, int nTier) {
  const auto parent = std::filesystem::path(analysisFile).parent_path();
  if (!parent.empty()) std::filesystem::create_directories(parent);
  TFile fAnalysis(analysisFile.c_str(), "RECREATE");
  if (fAnalysis.IsZombie()) return false;

  int outputEvent = 0, outputDutID = 0;
  double outputSelectionResidual = 0.;
  std::vector<unsigned char> outputTierMask;
  ClusterDeconv* clusterOutput = nullptr;
  ClusterResidual* residualOutput = nullptr;
  TTree selectedTree("selectedClusters",
                     "Selected experimental clusters and covariance fits");
  selectedTree.Branch("event", &outputEvent);
  selectedTree.Branch("dutID", &outputDutID);
  selectedTree.Branch("selectionResidual", &outputSelectionResidual);
  selectedTree.Branch("tierMask", &outputTierMask);
  selectedTree.Branch("cluster", &clusterOutput);
  selectedTree.Branch("residual", &residualOutput);

  int alignmentDutID = 0;
  double alignmentPosition[3]{}, alignmentRotation[3]{};
  double alignmentCorrectionPosition[3]{}, alignmentCorrectionRotation[3]{};
  TTree alignmentTree("alignment", "全样本对齐后的 DUT 几何");
  alignmentTree.Branch("dutID", &alignmentDutID);
  alignmentTree.Branch("position", alignmentPosition, "position[3]/D");
  alignmentTree.Branch("rotation", alignmentRotation, "rotation[3]/D");
  alignmentTree.Branch("alignmentPosition", alignmentCorrectionPosition,
                       "alignmentPosition[3]/D");
  alignmentTree.Branch("alignmentRotation", alignmentCorrectionRotation,
                       "alignmentRotation[3]/D");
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

  TH1D angleHistogram[2] = {
      TH1D("angleResidualX",
           "X all-event projected-angle residual;reconstructed - reference [deg];clusters",
           800, -10., 10.),
      TH1D("angleResidualY",
           "Y all-event projected-angle residual;reconstructed - reference [deg];clusters",
           800, -10., 10.)};
  TH1D h_res[2] = {
      TH1D("hres_X", "X micro-TPC residual;reconstructed - reference [mm];clusters",
           800, -1., 1.),
      TH1D("hres_Y", "Y micro-TPC residual;reconstructed - reference [mm];clusters",
           800, -1., 1.)};
  TH1D h_res_charge[2] = {
      TH1D("hres_charge_X",
           "X charge-centroid residual;reconstructed - reference [mm];clusters",
           800, -1., 1.),
      TH1D("hres_charge_Y",
           "Y charge-centroid residual;reconstructed - reference [mm];clusters",
           800, -1., 1.)};

  std::vector<std::unique_ptr<TH1D>> h_res_tier[2];
  std::vector<std::unique_ptr<TH2D>> h_res_tier_pair[2];
  std::unique_ptr<TH2D> h_covariance[2];
  std::unique_ptr<TH2D> h_correlation[2];
  std::unique_ptr<TH2D> h_charge_correlation[2];
  std::unique_ptr<TH1D> h_position_bias[2];

  for (int type = 0; type < 2; ++type) {
    angleHistogram[type].SetDirectory(nullptr);
    h_res[type].SetDirectory(nullptr);
    h_res_charge[type].SetDirectory(nullptr);
    const char direction = type == 0 ? 'X' : 'Y';
    h_covariance[type] = std::make_unique<TH2D>(
        Form("covariance%c", direction),
        Form("%c tier position covariance;tier;tier;covariance [mm^{2}]",
             direction),
        nTier, 0, nTier, nTier, 0, nTier);
    h_correlation[type] = std::make_unique<TH2D>(
        Form("correlation%c", direction),
        Form("%c tier position correlation;tier;tier;correlation", direction),
        nTier, 0, nTier, nTier, 0, nTier);
    h_charge_correlation[type] = std::make_unique<TH2D>(
        Form("chargeCorrelation%c", direction),
        Form("%c tier charge correlation;tier;tier;correlation", direction),
        nTier, 0, nTier, nTier, 0, nTier);
    h_position_bias[type] = std::make_unique<TH1D>(
        Form("positionBias%c", direction),
        Form("%c tier position bias;tier;mean residual [mm]", direction),
        nTier, 0, nTier);
    h_covariance[type]->SetDirectory(nullptr);
    h_correlation[type]->SetDirectory(nullptr);
    h_charge_correlation[type]->SetDirectory(nullptr);
    h_position_bias[type]->SetDirectory(nullptr);
    h_covariance[type]->SetStats(false);
    h_correlation[type]->SetStats(false);
    h_charge_correlation[type]->SetStats(false);
    h_position_bias[type]->SetStats(false);
    h_covariance[type]->SetOption("COLZ TEXT");
    h_correlation[type]->SetOption("COLZ TEXT");
    h_charge_correlation[type]->SetOption("COLZ TEXT");
    h_covariance[type]->SetMarkerSize(1.35);
    h_correlation[type]->SetMarkerSize(1.35);
    h_charge_correlation[type]->SetMarkerSize(1.35);
    h_correlation[type]->SetMinimum(-1.);
    h_correlation[type]->SetMaximum(1.);
    h_charge_correlation[type]->SetMinimum(-1.);
    h_charge_correlation[type]->SetMaximum(1.);
    for (int tier = 0; tier < nTier; ++tier) {
      const std::string label = std::to_string(tier);
      h_covariance[type]->GetXaxis()->SetBinLabel(tier + 1, label.c_str());
      h_covariance[type]->GetYaxis()->SetBinLabel(tier + 1, label.c_str());
      h_correlation[type]->GetXaxis()->SetBinLabel(tier + 1, label.c_str());
      h_correlation[type]->GetYaxis()->SetBinLabel(tier + 1, label.c_str());
      h_charge_correlation[type]->GetXaxis()->SetBinLabel(tier + 1,
                                                          label.c_str());
      h_charge_correlation[type]->GetYaxis()->SetBinLabel(tier + 1,
                                                          label.c_str());
      h_position_bias[type]->GetXaxis()->SetBinLabel(tier + 1, label.c_str());
      h_position_bias[type]->SetBinContent(tier + 1, cov.bias[type][tier]);
      for (int j = 0; j < nTier; ++j) {
        h_covariance[type]->SetBinContent(tier + 1, j + 1,
                                          cov.covariance[type](tier, j));
        const double denominator = std::sqrt(
            cov.covariance[type](tier, tier) * cov.covariance[type](j, j));
        h_correlation[type]->SetBinContent(
            tier + 1, j + 1,
            denominator > 0. ? cov.covariance[type](tier, j) / denominator : 0.);
      }
      auto histogram = std::make_unique<TH1D>(
          Form("tierResidual%c%d", direction, tier),
          Form("%c tier %d position residual;reconstructed - reference [mm];clusters",
               direction, tier),
          240, -1.2, 1.2);
      histogram->SetDirectory(nullptr);
      h_res_tier[type].push_back(std::move(histogram));
    }
    for (int first = 0; first < nTier; ++first) {
      for (int second = first + 1; second < nTier; ++second) {
        auto histogram = std::make_unique<TH2D>(
            Form("tierResidualPair%c%d_%d", direction, first, second),
            Form("%c tier %d vs %d;r_{%d} [mm];r_{%d} [mm];clusters",
                 direction, first, second, first, second),
            160, -1.2, 1.2, 160, -1.2, 1.2);
        histogram->SetDirectory(nullptr);
        histogram->SetStats(false);
        h_res_tier_pair[type].push_back(std::move(histogram));
      }
    }
  }

  std::vector<double> positionResiduals[2], angleResiduals[2];
  std::vector<double> chargeResiduals[2];
  for (size_t recordIndex = 0; recordIndex < selectedClusters.size();
       ++recordIndex) {
    auto& record = selectedClusters[recordIndex];
    const int type = record.cluster.type;
    for (int tier = 0; tier < record.residual.n_tier; ++tier) {
      if (refinedTierMask[recordIndex][tier] &&
          std::isfinite(record.residual.residual[tier])) {
        h_res_tier[type][tier]->Fill(record.residual.residual[tier]);
      }
    }
    int pairIndex = 0;
    for (int first = 0; first < record.residual.n_tier; ++first) {
      for (int second = first + 1; second < record.residual.n_tier;
           ++second, ++pairIndex) {
        const double firstResidual = record.residual.residual[first];
        const double secondResidual = record.residual.residual[second];
        if (refinedTierMask[recordIndex][first] &&
            refinedTierMask[recordIndex][second] &&
            std::isfinite(firstResidual) && std::isfinite(secondResidual)) {
          h_res_tier_pair[type][pairIndex]->Fill(firstResidual, secondResidual);
        }
      }
    }
    ClusterResidual fitResidual = record.residual;
    for (int tier = 0; tier < fitResidual.n_tier; ++tier) {
      if (refinedTierMask[recordIndex][tier]) continue;
      fitResidual.position[tier] = std::numeric_limits<double>::quiet_NaN();
      fitResidual.residual[tier] = std::numeric_limits<double>::quiet_NaN();
    }
    record.cluster.track = AnalysisUtils::FitClusterTrack(
        fitResidual, cov.covariance[type], cov.bias[type], cuts.z_ref_position);
    if (record.cluster.track.isValid) {
      const double truthPosition =
          record.residual.trueB + record.residual.trueK * cuts.z_ref_position;
      const double positionResidual =
          record.cluster.track.microTPCposition - truthPosition;
      const double angleResidual =
          (std::atan(record.cluster.track.k) - std::atan(record.residual.trueK)) *
          180. / M_PI;
      positionResiduals[type].push_back(positionResidual);
      angleResiduals[type].push_back(angleResidual);
      const double chargeResidual =
          record.cluster.chargeposition * cuts.pitchwidth[type] - truthPosition;
      chargeResiduals[type].push_back(chargeResidual);
      angleHistogram[type].Fill(angleResidual);
      h_res[type].Fill(positionResidual);
      h_res_charge[type].Fill(chargeResidual);
    }
    outputEvent = record.event;
    outputDutID = record.dutID;
    outputSelectionResidual = record.selectionResidual;
    outputTierMask = refinedTierMask[recordIndex];
    clusterOutput = &record.cluster;
    residualOutput = &record.residual;
    selectedTree.Fill();
  }

  // 统计分层电荷相关性。
  for (int type = 0; type < 2; ++type) {
    std::vector<double> sum(nTier, 0.);
    std::vector<double> sumProducts(nTier * nTier, 0.);
    int count = 0;
    for (const auto& record : selectedClusters) {
      if (record.cluster.type != type ||
          record.cluster.chargetier.size() != static_cast<size_t>(nTier)) {
        continue;
      }
      ++count;
      for (int i = 0; i < nTier; ++i) {
        sum[i] += record.cluster.chargetier[i];
        for (int j = 0; j < nTier; ++j) {
          sumProducts[i * nTier + j] +=
              record.cluster.chargetier[i] * record.cluster.chargetier[j];
        }
      }
    }
    if (count < 2) continue;
    for (int i = 0; i < nTier; ++i) {
      const double varianceI =
          sumProducts[i * nTier + i] - sum[i] * sum[i] / count;
      for (int j = 0; j < nTier; ++j) {
        const double covarianceCharge =
            sumProducts[i * nTier + j] - sum[i] * sum[j] / count;
        const double varianceJ =
            sumProducts[j * nTier + j] - sum[j] * sum[j] / count;
        const double denominator = std::sqrt(varianceI * varianceJ);
        h_charge_correlation[type]->SetBinContent(
            i + 1, j + 1,
            denominator > 0. ? covarianceCharge / denominator : 0.);
      }
    }
  }

  int summaryType = 0, summaryCovarianceCount = 0;
  std::vector<double> summaryBias, summaryCovariance;
  std::vector<double> summaryMeanRemovedCovariance;
  std::vector<double> summaryLineRemovedCovariance;
  std::vector<int> summaryPairCount;
  TTree covarianceTree("covarianceSummary",
                       "Experimental tier residual covariance");
  covarianceTree.Branch("type", &summaryType);
  covarianceTree.Branch("covarianceCount", &summaryCovarianceCount);
  covarianceTree.Branch("bias", &summaryBias);
  covarianceTree.Branch("covariance", &summaryCovariance);
  covarianceTree.Branch("meanRemovedCovariance", &summaryMeanRemovedCovariance);
  covarianceTree.Branch("lineRemovedCovariance", &summaryLineRemovedCovariance);
  covarianceTree.Branch("pairCount", &summaryPairCount);

  int resolutionType = 0, resolutionCount = 0;
  double positionBias = 0., positionSigma = 0.;
  double angleBias = 0., angleSigma = 0.;
  double chargeBias = 0., chargeSigma = 0.;
  double positionRMS = 0., angleRMS = 0., chargeRMS = 0.;
  double positionMean = 0., angleMean = 0., chargeMean = 0.;
  double positionRMSE = 0., angleRMSE = 0., chargeRMSE = 0.;
  double positionBiasError = 0., positionSigmaError = 0.;
  double angleBiasError = 0., angleSigmaError = 0.;
  double chargeBiasError = 0., chargeSigmaError = 0.;
  bool positionFitValid = false, angleFitValid = false, chargeFitValid = false;
  TTree resolutionTree("resolution",
                       "全样本残差高斯拟合（同样本对齐和协方差估计）");
  resolutionTree.Branch("type", &resolutionType);
  resolutionTree.Branch("count", &resolutionCount);
  resolutionTree.Branch("positionBias", &positionBias);
  resolutionTree.Branch("positionSigma", &positionSigma);
  resolutionTree.Branch("positionBiasError", &positionBiasError);
  resolutionTree.Branch("positionSigmaError", &positionSigmaError);
  resolutionTree.Branch("positionRMS", &positionRMS);
  resolutionTree.Branch("positionMean", &positionMean);
  resolutionTree.Branch("positionRMSE", &positionRMSE);
  resolutionTree.Branch("positionFitValid", &positionFitValid);
  resolutionTree.Branch("angleBias", &angleBias);
  resolutionTree.Branch("angleSigma", &angleSigma);
  resolutionTree.Branch("angleBiasError", &angleBiasError);
  resolutionTree.Branch("angleSigmaError", &angleSigmaError);
  resolutionTree.Branch("angleRMS", &angleRMS);
  resolutionTree.Branch("angleMean", &angleMean);
  resolutionTree.Branch("angleRMSE", &angleRMSE);
  resolutionTree.Branch("angleFitValid", &angleFitValid);
  resolutionTree.Branch("chargeBias", &chargeBias);
  resolutionTree.Branch("chargeSigma", &chargeSigma);
  resolutionTree.Branch("chargeBiasError", &chargeBiasError);
  resolutionTree.Branch("chargeSigmaError", &chargeSigmaError);
  resolutionTree.Branch("chargeRMS", &chargeRMS);
  resolutionTree.Branch("chargeMean", &chargeMean);
  resolutionTree.Branch("chargeRMSE", &chargeRMSE);
  resolutionTree.Branch("chargeFitValid", &chargeFitValid);

  const auto statistics = [](const std::vector<double>& values,
                             double& mean, double& sigma) {
    if (values.empty()) {
      mean = sigma = std::numeric_limits<double>::quiet_NaN();
      return;
    }
    mean = std::accumulate(values.begin(), values.end(), 0.) / values.size();
    double m2 = 0.;
    for (double value : values) m2 += (value - mean) * (value - mean);
    sigma = std::sqrt(m2 / values.size());
  };

  for (int type = 0; type < 2; ++type) {
    summaryType = type;
    summaryCovarianceCount = cov.count[type];
    summaryBias.assign(cov.bias[type].data(), cov.bias[type].data() + nTier);
    summaryCovariance.resize(nTier * nTier);
    summaryMeanRemovedCovariance.resize(nTier * nTier);
    summaryLineRemovedCovariance.resize(nTier * nTier);
    summaryPairCount.resize(nTier * nTier);
    for (int i = 0; i < nTier; ++i) {
      for (int j = 0; j < nTier; ++j) {
        summaryCovariance[i * nTier + j] = cov.covariance[type](i, j);
        summaryMeanRemovedCovariance[i * nTier + j] =
            cov.meanRemovedCovariance[type](i, j);
        summaryLineRemovedCovariance[i * nTier + j] =
            cov.lineRemovedCovariance[type](i, j);
        summaryPairCount[i * nTier + j] = cov.pairCount[type](i, j);
      }
    }
    covarianceTree.Fill();

    resolutionType = type;
    resolutionCount = positionResiduals[type].size();
    statistics(positionResiduals[type], positionMean, positionRMS);
    statistics(angleResiduals[type], angleMean, angleRMS);
    statistics(chargeResiduals[type], chargeMean, chargeRMS);
    positionRMSE = std::hypot(positionMean, positionRMS);
    angleRMSE = std::hypot(angleMean, angleRMS);
    chargeRMSE = std::hypot(chargeMean, chargeRMS);

    const char direction = type == 0 ? 'X' : 'Y';
    auto positionGaussian = AnalysisPlotUtils::FitGaussianHistogram(
        positionResiduals[type], h_res[type].GetName(), h_res[type].GetTitle(),
        h_res[type].GetNbinsX(), h_res[type].GetXaxis()->GetXmin(),
        h_res[type].GetXaxis()->GetXmax(), Form("f_res_%c", direction));
    auto angleGaussian = AnalysisPlotUtils::FitGaussianHistogram(
        angleResiduals[type], angleHistogram[type].GetName(),
        angleHistogram[type].GetTitle(), angleHistogram[type].GetNbinsX(),
        angleHistogram[type].GetXaxis()->GetXmin(),
        angleHistogram[type].GetXaxis()->GetXmax(),
        Form("f_angle_res_%c", direction));
    auto chargeGaussian = AnalysisPlotUtils::FitGaussianHistogram(
        chargeResiduals[type], h_res_charge[type].GetName(),
        h_res_charge[type].GetTitle(), h_res_charge[type].GetNbinsX(),
        h_res_charge[type].GetXaxis()->GetXmin(),
        h_res_charge[type].GetXaxis()->GetXmax(),
        Form("f_res_charge_%c", direction));
    if (auto* fit = positionGaussian.histogram->GetFunction(
            Form("f_res_%c", direction))) {
      h_res[type].GetListOfFunctions()->Add(fit->Clone());
    }
    if (auto* fit = angleGaussian.histogram->GetFunction(
            Form("f_angle_res_%c", direction))) {
      angleHistogram[type].GetListOfFunctions()->Add(fit->Clone());
    }
    if (auto* fit = chargeGaussian.histogram->GetFunction(
            Form("f_res_charge_%c", direction))) {
      h_res_charge[type].GetListOfFunctions()->Add(fit->Clone());
    }
    positionFitValid = positionGaussian.fit.valid;
    angleFitValid = angleGaussian.fit.valid;
    chargeFitValid = chargeGaussian.fit.valid;
    positionBias = positionGaussian.fit.mean;
    positionSigma = positionGaussian.fit.sigma;
    positionBiasError = positionGaussian.fit.meanError;
    positionSigmaError = positionGaussian.fit.sigmaError;
    angleBias = angleGaussian.fit.mean;
    angleSigma = angleGaussian.fit.sigma;
    angleBiasError = angleGaussian.fit.meanError;
    angleSigmaError = angleGaussian.fit.sigmaError;
    chargeBias = chargeGaussian.fit.mean;
    chargeSigma = chargeGaussian.fit.sigma;
    chargeBiasError = chargeGaussian.fit.meanError;
    chargeSigmaError = chargeGaussian.fit.sigmaError;
    resolutionTree.Fill();

    fAnalysis.cd();
    angleHistogram[type].Write();
    h_res[type].Write();
    h_res_charge[type].Write();
    std::cout << Form(
        "%c: all events=%d, Gaussian position sigma=%.4f +/- %.4f mm"
        " (bias=%.4f mm, RMS=%.4f mm), angle sigma=%.4f +/- %.4f deg"
        " (bias=%.4f deg, RMS=%.4f deg)\n",
        direction, resolutionCount, positionSigma, positionSigmaError,
        positionBias, positionRMS, angleSigma, angleSigmaError, angleBias,
        angleRMS);
  }

  int selectionType = 0;
  int selectionNoCandidate = 0, selectionRejectedBad = 0;
  int selectionRejectedMultiplicity = 0, selectionRejectedWindow = 0;
  TTree selectionSummary("clusterSelectionSummary",
                         "Cluster selection rejection counts");
  selectionSummary.Branch("type", &selectionType);
  selectionSummary.Branch("noCandidate", &selectionNoCandidate);
  selectionSummary.Branch("rejectedBad", &selectionRejectedBad);
  selectionSummary.Branch("rejectedMultiplicity",
                          &selectionRejectedMultiplicity);
  selectionSummary.Branch("rejectedWindow", &selectionRejectedWindow);
  for (selectionType = 0; selectionType < 2; ++selectionType) {
    selectionNoCandidate = counts.noCandidate[selectionType];
    selectionRejectedBad = counts.rejectedBad[selectionType];
    selectionRejectedMultiplicity = counts.rejectedMultiplicity[selectionType];
    selectionRejectedWindow = counts.rejectedWindow[selectionType];
    selectionSummary.Fill();
  }

  selectedTree.Write();
  alignmentTree.Write();
  covarianceTree.Write();
  resolutionTree.Write();
  selectionSummary.Write();

  for (int type = 0; type < 2; ++type) {
    for (const auto& histogram : h_res_tier[type]) histogram->Write();
    for (const auto& histogram : h_res_tier_pair[type]) histogram->Write();
  }
  for (int type = 0; type < 2; ++type) {
    h_covariance[type]->Write();
    h_correlation[type]->Write();
    h_charge_correlation[type]->Write();
    h_position_bias[type]->Write();
  }

  fAnalysis.cd();
  for (const char direction : {'X', 'Y'}) {
    if (auto* waveform = deconvInput.Get(Form("meanWaveform%c", direction))) {
      waveform->Write();
    }
    if (auto* count = deconvInput.Get<TParameter<Long64_t>>(
            Form("meanWaveformCount%c", direction))) {
      count->Write();
    }
  }
  TNamed("sampleUsage",
         "全部输入事件共同用于延迟、对齐、分层偏差及协方差估计；全部有效径迹参与残差统计，无独立验证样本。")
      .Write();
  TNamed("lengthUnit", "mm").Write();
  TNamed("timeUnit", "ns").Write();
  TNamed("waveformUnit", "ADC").Write();
  fAnalysis.Close();
  return true;
}

}  // namespace

void DeconvAlignScript_AIinit::LoadConfig(const json& config) {
  m_scriptConfig = config;
  m_configResolved = false;
}

void DeconvAlignScript_AIinit::ApplyMergedConfig() const {
  if (m_configResolved) return;
  const json merged = DeconvInit::MergeDeconvConfig(GetConfig(), m_scriptConfig);
  if (merged.contains("deconvFile")) {
    m_deconvFile = merged.value("deconvFile", m_deconvFile);
  } else {
    m_deconvFile = merged.value("inputFile", m_deconvFile);
  }
  if (merged.contains("analysisFile")) {
    m_analysisFile = merged.value("analysisFile", m_analysisFile);
  } else {
    m_analysisFile = merged.value("outputFile", m_analysisFile);
  }
  m_clusterSelectionWindow =
      merged.value("clusterSelectionWindow", m_clusterSelectionWindow);
  m_requireBothDirections =
      merged.value("requireBothDirections", m_requireBothDirections);
  m_alignment.refineNSigma =
      merged.value("alignmentRefineNSigma", m_alignment.refineNSigma);
  m_alignment.maxIterations =
      merged.value("alignmentMaxIterations", m_alignment.maxIterations);
  m_alignment.zRange = merged.value("alignmentZRange", m_alignment.zRange);
  m_alignment.fitZ = merged.value("alignmentFitZ", m_alignment.fitZ);
  m_alignment.positionTolerance = merged.value("alignmentPositionTolerance",
                                               m_alignment.positionTolerance);
  m_alignment.zTolerance =
      merged.value("alignmentZTolerance", m_alignment.zTolerance);
  m_alignment.rotationTolerance = merged.value("alignmentRotationTolerance",
                                               m_alignment.rotationTolerance);
  m_alignment.covarianceTolerance = merged.value(
      "alignmentCovarianceTolerance", m_alignment.covarianceTolerance);
  m_alignment.chi2Tolerance =
      merged.value("alignmentChi2Tolerance", m_alignment.chi2Tolerance);
  m_cuts.LoadFromJson(merged);
  m_configResolved = true;
}

bool DeconvAlignScript_AIinit::Validate() const {
  ApplyMergedConfig();
  if (!(m_clusterSelectionWindow > 0.) || !(m_alignment.refineNSigma > 0.) ||
      m_alignment.maxIterations < 1 || !(m_alignment.zRange > 0.) ||
      !(m_alignment.positionTolerance > 0.) || !(m_alignment.zTolerance > 0.) ||
      !(m_alignment.rotationTolerance > 0.) ||
      !(m_alignment.covarianceTolerance > 0.) ||
      !(m_alignment.chi2Tolerance > 0.)) {
    std::cerr << "DeconvAlignScript_AIinit: invalid configuration.\n";
    return false;
  }
  return true;
}

void DeconvAlignScript_AIinit::Print() const {
  ApplyMergedConfig();
  std::cout << "  DeconvAlignScript_AIinit Configuration:\n"
            << "  Deconv input: "
            << DeconvInit::ResolveOutputPath(GetOutputDir(), m_deconvFile)
            << '\n'
            << "  Analysis output: "
            << DeconvInit::ResolveOutputPath(GetOutputDir(), m_analysisFile)
            << '\n'
            << "  Cluster selection window: " << m_clusterSelectionWindow
            << " mm\n"
            << "  Refine-alignment residual cut: +/-"
            << m_alignment.refineNSigma << " Gaussian sigma\n"
            << "  Alignment maximum iterations: " << m_alignment.maxIterations
            << '\n'
            << "  Alignment z: " << (m_alignment.fitZ ? "fit" : "fixed")
            << ", range=" << m_alignment.zRange << " mm\n"
            << "  Alignment convergence: position="
            << m_alignment.positionTolerance << " mm, z="
            << m_alignment.zTolerance << " mm, rotation="
            << m_alignment.rotationTolerance << " rad, covariance="
            << m_alignment.covarianceTolerance << ", chi2="
            << m_alignment.chi2Tolerance << '\n'
            << "  Require both directions: "
            << (m_requireBothDirections ? "yes" : "no") << '\n';
  m_cuts.Print();
}

bool DeconvAlignScript_AIinit::Execute() {
  if (!Validate()) return false;

  const std::string deconvFile =
      DeconvInit::ResolveOutputPath(GetOutputDir(), m_deconvFile);
  TFile fDeconvIn(deconvFile.c_str(), "READ");
  auto* tDeconvIn = fDeconvIn.Get<TTree>("DeconvTree_Normal");
  if (!tDeconvIn) {
    std::cerr << "DeconvAlignScript_AIinit: no DeconvTree_Normal in "
              << deconvFile << std::endl;
    return false;
  }

  // 1. 粗对齐选样与三参数粗对齐
  std::vector<SelectedCluster> coarseClusters;
  std::map<int, std::shared_ptr<Detector>> alignedDetectors;
  std::map<int, int> coarseEventCount;
  if (!CollectCoarseAlignmentClusters(*tDeconvIn, m_cuts, coarseClusters,
                                      alignedDetectors, coarseEventCount)) {
    std::cerr << "DeconvAlignScript_AIinit: no unambiguous single-cluster "
                 "events for coarse alignment.\n";
    return false;
  }
  for (const auto& [detID, detector] : alignedDetectors) {
    std::cout << "DUT " << detID << " coarse alignment uses "
              << coarseEventCount[detID]
              << " position-independent single-cluster events.\n";
    if (!DeconvAlignment::RunDetectorAlignment(
            coarseClusters, detector, m_cuts, AlignmentPass::CoarseOnly,
            m_alignment)) {
      std::cerr << "DeconvAlignScript_AIinit: coarse-alignment warning for DUT "
                << detID << std::endl;
    }
  }

  // 2. 粗对齐坐标下正式选簇
  std::vector<SelectedCluster> selectedClusters;
  SelectionCounts counts;
  if (!SelectMatchedClusters(*tDeconvIn, alignedDetectors, m_cuts,
                             m_clusterSelectionWindow, m_requireBothDirections,
                             selectedClusters, counts)) {
    std::cerr << "DeconvAlignScript_AIinit: no cluster survived selection.\n";
    return false;
  }

  const int nTier = selectedClusters.front().cluster.n_tier;
  const auto tierZ = selectedClusters.front().cluster.z_vec;
  if (nTier < 2 || tierZ.size() != static_cast<size_t>(nTier)) return false;
  for (const auto& record : selectedClusters) {
    if (record.cluster.n_tier != nTier || record.cluster.z_vec != tierZ) {
      std::cerr << "DeconvAlignScript_AIinit: inconsistent tier positions in clusters.\n";
      return false;
    }
  }

  // 3. 完整协方差迭代精对齐并更新最终 5 sigma mask
  for (const auto& [detID, detector] : alignedDetectors) {
    const bool hasSelected = std::any_of(
        selectedClusters.begin(), selectedClusters.end(),
        [detID](const SelectedCluster& selected) {
          return selected.dutID == detID;
        });
    if (!hasSelected) continue;
    if (!DeconvAlignment::RunDetectorAlignment(
            selectedClusters, detector, m_cuts, AlignmentPass::FineOnly,
            m_alignment)) {
      std::cerr << "DeconvAlignScript_AIinit: fine alignment failed for DUT "
                << detID << std::endl;
      return false;
    }
  }
  for (auto& selected : selectedClusters) {
    const auto detector = alignedDetectors[selected.dutID];
    if (detector) UpdateClusterResidual(selected, *detector, m_cuts);
  }

  TierMask refinedTierMask(selectedClusters.size(),
                           std::vector<unsigned char>(nTier, 0));
  for (const auto& [detID, detector] : alignedDetectors) {
    const TierMask detectorMask = DeconvAlignment::BuildAlignmentTierMask(
        selectedClusters, detector, nTier, m_alignment.refineNSigma);
    for (size_t index = 0; index < selectedClusters.size(); ++index) {
      if (selectedClusters[index].dutID == detID) {
        refinedTierMask[index] = detectorMask[index];
      }
    }
  }

  // 4. 最终逐层偏差与三套协方差估计
  TierCovarianceResult cov;
  if (!EstimateTierCovariance(selectedClusters, refinedTierMask, nTier, tierZ,
                              cov)) {
    return false;
  }

  // 5. 径迹拟合与输出 DeconvAnalysis_t0.root
  const std::string analysisFile =
      DeconvInit::ResolveOutputPath(GetOutputDir(), m_analysisFile);
  if (!WriteAnalysisResults(analysisFile, fDeconvIn, selectedClusters,
                            refinedTierMask, alignedDetectors, cov, counts,
                            m_cuts, nTier)) {
    return false;
  }

  fDeconvIn.Close();
  std::cout << "DeconvAlignScript_AIinit output: " << analysisFile << std::endl;
  return true;
}

REGISTER_SCRIPT("DeconvAlignScript_AIinit", DeconvAlignScript_AIinit);
