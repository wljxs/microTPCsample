#include "Script/DeconvTrackScript_AIinit.h"

#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <string>
#include <vector>

#include "Algorithm/AnalysisPlotUtils.h"
#include "Algorithm/AnalysisUtils.h"
#include "Algorithm/Deconvolution/DeconvAlignment_AIinit.h"
#include "Algorithm/Deconvolution/DeconvInit_AIinit.h"
#include "Event/DataModel.h"
#include "Script/Base/ScriptFactory.h"

using DeconvAlignment::SelectedCluster;
using DeconvAlignment::TierMask;

namespace {

// 纯电荷加权最小二乘（WLS）径迹拟合：仅使用通过 5 sigma mask 的有效层，不依赖协方差矩阵或逐层偏差修正。
ClusterTrack FitChargeWeightedTrack(const ClusterResidual& fitResidual, const std::vector<double>& tierCharge,
                                    double zRef) {
  ClusterTrack track;
  constexpr double kTiny = 1e-12;
  const int nTier = std::min<int>({fitResidual.n_tier, static_cast<int>(fitResidual.position.size()),
                                   static_cast<int>(fitResidual.z_vec.size()), static_cast<int>(tierCharge.size())});
  double sw = 0., sz = 0., sp = 0., szz = 0., szp = 0.;
  int nUsed = 0;
  for (int tier = 0; tier < nTier; ++tier) {
    const double p = fitResidual.position[tier];
    const double z = fitResidual.z_vec[tier];
    const double w = tierCharge[tier];
    if (!std::isfinite(p) || !std::isfinite(z) || !(w > kTiny)) continue;
    const double dz = z - zRef;
    sw += w;
    sz += w * dz;
    sp += w * p;
    szz += w * dz * dz;
    szp += w * dz * p;
    ++nUsed;
  }
  if (nUsed < 2 || !(sw > kTiny)) return track;
  const double det = sw * szz - sz * sz;
  if (!(std::fabs(det) > kTiny)) return track;

  const double mid = (szz * sp - sz * szp) / det;
  const double slope = (sw * szp - sz * sp) / det;
  if (!std::isfinite(mid) || !std::isfinite(slope)) return track;

  double chi2 = 0.;
  for (int tier = 0; tier < nTier; ++tier) {
    const double p = fitResidual.position[tier];
    const double z = fitResidual.z_vec[tier];
    const double w = tierCharge[tier];
    if (!std::isfinite(p) || !std::isfinite(z) || !(w > kTiny)) continue;
    const double r = p - (mid + slope * (z - zRef));
    chi2 += w * r * r;
  }

  track.nLayers = nUsed;
  track.ndf = nUsed - 2;
  track.k = slope;
  track.b = mid - slope * zRef;
  track.microTPCposition = mid;
  track.chi2 = chi2;
  track.chi2_re = track.ndf > 0 ? chi2 / track.ndf : std::numeric_limits<double>::infinity();
  track.isValid = true;
  return track;
}

}  // namespace

bool DeconvTrackScript_AIinit::Validate() const {
  const auto cfg = DeconvInit::LoadCommonConfig(GetConfig(), m_scriptConfig);
  if (cfg.alignedFile.empty() || cfg.analysisFile.empty()) {
    std::cerr << "DeconvTrackScript_AIinit: alignedFile and analysisFile must be non-empty.\n";
    return false;
  }
  const std::string fitMethod = cfg.merged.value("trackFitMethod", std::string("wls"));
  if (fitMethod != "wls" && fitMethod != "WLS" && fitMethod != "cov" && fitMethod != "covariance") {
    std::cerr << "DeconvTrackScript_AIinit: unsupported trackFitMethod '" << fitMethod
              << "' (expected 'wls' or 'cov').\n";
    return false;
  }
  return true;
}

void DeconvTrackScript_AIinit::Print() const {
  const auto cfg = DeconvInit::LoadCommonConfig(GetConfig(), m_scriptConfig);
  const std::string fitMethod = cfg.merged.value("trackFitMethod", std::string("wls"));
  std::cout << "  DeconvTrackScript_AIinit Configuration:\n"
            << "  Aligned cluster input: " << DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.alignedFile) << '\n'
            << "  Deconv input (mean waveforms): " << DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.deconvFile)
            << '\n'
            << "  Analysis output: " << DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.analysisFile) << '\n'
            << "  Track fit method: " << fitMethod << '\n';
  cfg.cuts.Print();
}

bool DeconvTrackScript_AIinit::Execute() {
  if (!Validate()) return false;
  const auto cfg = DeconvInit::LoadCommonConfig(GetConfig(), m_scriptConfig);

  // 1. 读取对齐后的选中 cluster 文件（DeconvAligned_t0.root）
  const std::string alignedPath = DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.alignedFile);
  TFile fAligned(alignedPath.c_str(), "READ");
  auto* alignedTree = fAligned.Get<TTree>("alignedClusters");
  if (!alignedTree || alignedTree->GetEntries() == 0) {
    std::cerr << "DeconvTrackScript_AIinit: missing or empty alignedClusters in " << alignedPath << '\n';
    return false;
  }

  int event = 0, dutID = 0;
  double selectionResidual = 0.;
  std::vector<unsigned char>* tierMaskIn = nullptr;
  ClusterDeconv* clusterIn = nullptr;
  ClusterResidual* residualIn = nullptr;
  alignedTree->SetBranchAddress("event", &event);
  alignedTree->SetBranchAddress("dutID", &dutID);
  alignedTree->SetBranchAddress("selectionResidual", &selectionResidual);
  alignedTree->SetBranchAddress("tierMask", &tierMaskIn);
  alignedTree->SetBranchAddress("cluster", &clusterIn);
  alignedTree->SetBranchAddress("residual", &residualIn);

  std::vector<SelectedCluster> selectedClusters;
  TierMask refinedTierMask;
  const Long64_t nEntries = alignedTree->GetEntries();
  selectedClusters.reserve(static_cast<size_t>(nEntries));
  refinedTierMask.reserve(static_cast<size_t>(nEntries));
  for (Long64_t i = 0; i < nEntries; ++i) {
    alignedTree->GetEntry(i);
    if (!tierMaskIn || !clusterIn || !residualIn) continue;
    SelectedCluster item;
    item.event = event;
    item.dutID = dutID;
    item.selectionResidual = selectionResidual;
    item.cluster = *clusterIn;
    item.residual = *residualIn;
    selectedClusters.push_back(std::move(item));
    refinedTierMask.push_back(*tierMaskIn);
  }
  if (selectedClusters.empty()) return false;

  const int nTier = selectedClusters.front().cluster.n_tier;
  const auto tierZ = selectedClusters.front().cluster.z_vec;
  if (nTier < 2 || tierZ.size() != static_cast<size_t>(nTier)) return false;

  // 2. 估计最终逐层偏差与三套协方差
  const auto cov = EstimateTierCovariance(selectedClusters, refinedTierMask, nTier, tierZ);
  if (!cov.valid) return false;

  // 3. 径迹拟合与写出 DeconvAnalysis_t0.root（默认纯电荷加权 WLS，可通过 trackFitMethod="cov" 切换协方差拟合）
  const std::string fitMethod = cfg.merged.value("trackFitMethod", std::string("wls"));
  const bool useCovFit = (fitMethod == "cov" || fitMethod == "covariance");
  const std::string deconvPath = DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.deconvFile);
  TFile fDeconvIn(deconvPath.c_str(), "READ");
  const std::string analysisFile = DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.analysisFile);
  if (!WriteAnalysisResults(analysisFile, fAligned, fDeconvIn, selectedClusters, refinedTierMask, cov, cfg.cuts,
                            nTier, useCovFit)) {
    return false;
  }

  std::cout << "DeconvTrackScript_AIinit output: " << analysisFile << std::endl;
  return true;
}

REGISTER_SCRIPT("DeconvTrackScript_AIinit", DeconvTrackScript_AIinit);

// 第 2 步：在最终几何与固定 5 sigma mask 下估计逐层偏差和完整样本协方差。
DeconvTrackScript_AIinit::TierCovarianceResult DeconvTrackScript_AIinit::EstimateTierCovariance(
    const std::vector<SelectedCluster>& selectedClusters, const TierMask& refinedTierMask, int nTier,
    const std::vector<double>& tierZ) {
  TierCovarianceResult result;
  const double meanZ = std::accumulate(tierZ.begin(), tierZ.end(), 0.) / static_cast<double>(nTier);
  double centeredZ2 = 0.;
  for (const double z : tierZ) centeredZ2 += (z - meanZ) * (z - meanZ);

  for (int type = 0; type < 2; ++type) {
    std::vector<Eigen::VectorXd> samples;
    if (!DeconvAlignment::ComputeCompleteTierStats(selectedClusters, -1, refinedTierMask, nTier, type, samples,
                                                   result.bias[type], result.covariance[type])) {
      std::cerr << "DeconvTrackScript_AIinit: insufficient covariance data for type " << type << std::endl;
      return result;
    }
    result.count[type] = static_cast<int>(samples.size());
    result.pairCount[type] = Eigen::MatrixXi::Constant(nTier, nTier, result.count[type]);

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
        slopeNumerator += (tierZ[tier] - meanZ) * (sample[tier] - meanResidual);
      }
      const double slope = centeredZ2 > 0. ? slopeNumerator / centeredZ2 : 0.;
      Eigen::VectorXd remainder(nTier);
      for (int tier = 0; tier < nTier; ++tier) {
        remainder[tier] = sample[tier] - meanResidual - slope * (tierZ[tier] - meanZ);
      }
      meanRemovedSum += meanRemainder;
      meanRemovedProducts += meanRemainder * meanRemainder.transpose();
      lineRemovedSum += remainder;
      lineRemovedProducts += remainder * remainder.transpose();
    }
    const double count = static_cast<double>(samples.size());
    result.meanRemovedCovariance[type] =
        (meanRemovedProducts - meanRemovedSum * meanRemovedSum.transpose() / count) / (count - 1.);
    result.lineRemovedCovariance[type] =
        (lineRemovedProducts - lineRemovedSum * lineRemovedSum.transpose() / count) / (count - 1.);
    result.meanRemovedCovariance[type] =
        0.5 * (result.meanRemovedCovariance[type] + result.meanRemovedCovariance[type].transpose());
    result.lineRemovedCovariance[type] =
        0.5 * (result.lineRemovedCovariance[type] + result.lineRemovedCovariance[type].transpose());
  }
  result.valid = true;
  return result;
}

// 第 4 步：拟合全部选中 cluster 的 ClusterTrack，并写出 DeconvAnalysis_t0.root。
bool DeconvTrackScript_AIinit::WriteAnalysisResults(const std::string& analysisFile, TFile& alignedInput,
                                                    TFile& deconvInput, std::vector<SelectedCluster>& selectedClusters,
                                                    const TierMask& refinedTierMask, const TierCovarianceResult& cov,
                                                    const DeconvCuts& cuts, int nTier, bool useCovFit) {
  const auto parent = std::filesystem::path(analysisFile).parent_path();
  if (!parent.empty()) std::filesystem::create_directories(parent);
  TFile fAnalysis(analysisFile.c_str(), "RECREATE");
  if (fAnalysis.IsZombie()) return false;

  int outputEvent = 0, outputDutID = 0;
  double outputSelectionResidual = 0.;
  std::vector<unsigned char> outputTierMask;
  ClusterDeconv* clusterOutput = nullptr;
  ClusterResidual* residualOutput = nullptr;
  TTree selectedTree("selectedClusters", "Selected experimental clusters and covariance fits");
  selectedTree.Branch("event", &outputEvent);
  selectedTree.Branch("dutID", &outputDutID);
  selectedTree.Branch("selectionResidual", &outputSelectionResidual);
  selectedTree.Branch("tierMask", &outputTierMask);
  selectedTree.Branch("cluster", &clusterOutput);
  selectedTree.Branch("residual", &residualOutput);

  TH1D angleHistogram[2] = {
      TH1D("angleResidualX", "X all-event projected-angle residual;reconstructed - reference [deg];clusters", 800, -10.,
           10.),
      TH1D("angleResidualY", "Y all-event projected-angle residual;reconstructed - reference [deg];clusters", 800, -10.,
           10.)};
  TH1D h_res[2] = {TH1D("hres_X", "X micro-TPC residual;reconstructed - reference [mm];clusters", 800, -1., 1.),
                   TH1D("hres_Y", "Y micro-TPC residual;reconstructed - reference [mm];clusters", 800, -1., 1.)};
  TH1D h_res_charge[2] = {
      TH1D("hres_charge_X", "X charge-centroid residual;reconstructed - reference [mm];clusters", 800, -1., 1.),
      TH1D("hres_charge_Y", "Y charge-centroid residual;reconstructed - reference [mm];clusters", 800, -1., 1.)};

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
        Form("covariance%c", direction), Form("%c tier position covariance;tier;tier;covariance [mm^{2}]", direction),
        nTier, 0, nTier, nTier, 0, nTier);
    h_correlation[type] = std::make_unique<TH2D>(Form("correlation%c", direction),
                                                 Form("%c tier position correlation;tier;tier;correlation", direction),
                                                 nTier, 0, nTier, nTier, 0, nTier);
    h_charge_correlation[type] = std::make_unique<TH2D>(
        Form("chargeCorrelation%c", direction), Form("%c tier charge correlation;tier;tier;correlation", direction),
        nTier, 0, nTier, nTier, 0, nTier);
    h_position_bias[type] =
        std::make_unique<TH1D>(Form("positionBias%c", direction),
                               Form("%c tier position bias;tier;mean residual [mm]", direction), nTier, 0, nTier);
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
      h_charge_correlation[type]->GetXaxis()->SetBinLabel(tier + 1, label.c_str());
      h_charge_correlation[type]->GetYaxis()->SetBinLabel(tier + 1, label.c_str());
      h_position_bias[type]->GetXaxis()->SetBinLabel(tier + 1, label.c_str());
      h_position_bias[type]->SetBinContent(tier + 1, cov.bias[type][tier]);
      for (int j = 0; j < nTier; ++j) {
        h_covariance[type]->SetBinContent(tier + 1, j + 1, cov.covariance[type](tier, j));
        const double denominator = std::sqrt(cov.covariance[type](tier, tier) * cov.covariance[type](j, j));
        h_correlation[type]->SetBinContent(tier + 1, j + 1,
                                           denominator > 0. ? cov.covariance[type](tier, j) / denominator : 0.);
      }
      auto histogram = std::make_unique<TH1D>(
          Form("tierResidual%c%d", direction, tier),
          Form("%c tier %d position residual;reconstructed - reference [mm];clusters", direction, tier), 240, -1.2,
          1.2);
      histogram->SetDirectory(nullptr);
      h_res_tier[type].push_back(std::move(histogram));
    }
    for (int first = 0; first < nTier; ++first) {
      for (int second = first + 1; second < nTier; ++second) {
        auto histogram = std::make_unique<TH2D>(
            Form("tierResidualPair%c%d_%d", direction, first, second),
            Form("%c tier %d vs %d;r_{%d} [mm];r_{%d} [mm];clusters", direction, first, second, first, second), 160,
            -1.2, 1.2, 160, -1.2, 1.2);
        histogram->SetDirectory(nullptr);
        histogram->SetStats(false);
        h_res_tier_pair[type].push_back(std::move(histogram));
      }
    }
  }

  std::vector<double> positionResiduals[2], angleResiduals[2];
  std::vector<double> chargeResiduals[2];
  for (size_t recordIndex = 0; recordIndex < selectedClusters.size(); ++recordIndex) {
    auto& record = selectedClusters[recordIndex];
    const int type = record.cluster.type;
    for (int tier = 0; tier < record.residual.n_tier; ++tier) {
      if (refinedTierMask[recordIndex][tier] && std::isfinite(record.residual.residual[tier])) {
        h_res_tier[type][tier]->Fill(record.residual.residual[tier]);
      }
    }
    int pairIndex = 0;
    for (int first = 0; first < record.residual.n_tier; ++first) {
      for (int second = first + 1; second < record.residual.n_tier; ++second, ++pairIndex) {
        const double firstResidual = record.residual.residual[first];
        const double secondResidual = record.residual.residual[second];
        if (refinedTierMask[recordIndex][first] && refinedTierMask[recordIndex][second] &&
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
    if (useCovFit) {
      record.cluster.track =
          AnalysisUtils::FitClusterTrack(fitResidual, cov.covariance[type], cov.bias[type], cuts.z_ref_position);
    } else {
      record.cluster.track = FitChargeWeightedTrack(fitResidual, record.cluster.chargetier, cuts.z_ref_position);
    }
    if (record.cluster.track.isValid) {
      const double truthPosition = record.residual.trueB + record.residual.trueK * cuts.z_ref_position;
      const double positionResidual = record.cluster.track.microTPCposition - truthPosition;
      const double angleResidual = (std::atan(record.cluster.track.k) - std::atan(record.residual.trueK)) * 180. / M_PI;
      positionResiduals[type].push_back(positionResidual);
      angleResiduals[type].push_back(angleResidual);
      const double chargeResidual = record.cluster.chargeposition * cuts.pitchwidth[type] - truthPosition;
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
      if (record.cluster.type != type || record.cluster.chargetier.size() != static_cast<size_t>(nTier)) {
        continue;
      }
      ++count;
      for (int i = 0; i < nTier; ++i) {
        sum[i] += record.cluster.chargetier[i];
        for (int j = 0; j < nTier; ++j) {
          sumProducts[i * nTier + j] += record.cluster.chargetier[i] * record.cluster.chargetier[j];
        }
      }
    }
    if (count < 2) continue;
    for (int i = 0; i < nTier; ++i) {
      const double varianceI = sumProducts[i * nTier + i] - sum[i] * sum[i] / count;
      for (int j = 0; j < nTier; ++j) {
        const double covarianceCharge = sumProducts[i * nTier + j] - sum[i] * sum[j] / count;
        const double varianceJ = sumProducts[j * nTier + j] - sum[j] * sum[j] / count;
        const double denominator = std::sqrt(varianceI * varianceJ);
        h_charge_correlation[type]->SetBinContent(i + 1, j + 1, denominator > 0. ? covarianceCharge / denominator : 0.);
      }
    }
  }

  int summaryType = 0, summaryCovarianceCount = 0;
  std::vector<double> summaryBias, summaryCovariance;
  std::vector<double> summaryMeanRemovedCovariance;
  std::vector<double> summaryLineRemovedCovariance;
  std::vector<int> summaryPairCount;
  TTree covarianceTree("covarianceSummary", "Experimental tier residual covariance");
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
  TTree resolutionTree("resolution", "全样本残差高斯拟合（同样本对齐和协方差估计）");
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

  const auto statistics = [](const std::vector<double>& values, double& mean, double& sigma) {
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
        summaryMeanRemovedCovariance[i * nTier + j] = cov.meanRemovedCovariance[type](i, j);
        summaryLineRemovedCovariance[i * nTier + j] = cov.lineRemovedCovariance[type](i, j);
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
        positionResiduals[type], h_res[type].GetName(), h_res[type].GetTitle(), h_res[type].GetNbinsX(),
        h_res[type].GetXaxis()->GetXmin(), h_res[type].GetXaxis()->GetXmax(), Form("f_res_%c", direction));
    auto angleGaussian = AnalysisPlotUtils::FitGaussianHistogram(
        angleResiduals[type], angleHistogram[type].GetName(), angleHistogram[type].GetTitle(),
        angleHistogram[type].GetNbinsX(), angleHistogram[type].GetXaxis()->GetXmin(),
        angleHistogram[type].GetXaxis()->GetXmax(), Form("f_angle_res_%c", direction));
    auto chargeGaussian = AnalysisPlotUtils::FitGaussianHistogram(
        chargeResiduals[type], h_res_charge[type].GetName(), h_res_charge[type].GetTitle(),
        h_res_charge[type].GetNbinsX(), h_res_charge[type].GetXaxis()->GetXmin(),
        h_res_charge[type].GetXaxis()->GetXmax(), Form("f_res_charge_%c", direction));
    if (auto* fit = positionGaussian.histogram->GetFunction(Form("f_res_%c", direction))) {
      h_res[type].GetListOfFunctions()->Add(fit->Clone());
    }
    if (auto* fit = angleGaussian.histogram->GetFunction(Form("f_angle_res_%c", direction))) {
      angleHistogram[type].GetListOfFunctions()->Add(fit->Clone());
    }
    if (auto* fit = chargeGaussian.histogram->GetFunction(Form("f_res_charge_%c", direction))) {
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
        direction, resolutionCount, positionSigma, positionSigmaError, positionBias, positionRMS, angleSigma,
        angleSigmaError, angleBias, angleRMS);
  }

  fAnalysis.cd();
  selectedTree.Write();
  if (auto* alignIn = alignedInput.Get<TTree>("alignment")) {
    std::unique_ptr<TTree> alignCopy(alignIn->CloneTree(-1, "fast"));
    if (alignCopy) alignCopy->Write();
  }
  covarianceTree.Write();
  resolutionTree.Write();
  if (auto* selIn = alignedInput.Get<TTree>("clusterSelectionSummary")) {
    std::unique_ptr<TTree> selCopy(selIn->CloneTree(-1, "fast"));
    if (selCopy) selCopy->Write();
  }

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
    if (auto* count = deconvInput.Get<TParameter<Long64_t>>(Form("meanWaveformCount%c", direction))) {
      count->Write();
    }
  }
  TNamed("sampleUsage",
         "全部输入事件共同用于延迟、对齐、分层偏差及协方差估计；全部有效径迹参与残差统计，无独立验证样本。")
      .Write();
  TNamed("trackFitMethod", useCovFit ? "covariance" : "WLS_charge_weighted").Write();
  TNamed("lengthUnit", "mm").Write();
  TNamed("timeUnit", "ns").Write();
  TNamed("waveformUnit", "ADC").Write();
  fAnalysis.Close();
  return true;
}
