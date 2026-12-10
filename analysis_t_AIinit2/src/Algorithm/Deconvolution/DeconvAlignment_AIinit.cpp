#include "Algorithm/Deconvolution/DeconvAlignment_AIinit.h"

#include "Algorithm/AnalysisPlotUtils.h"
#include "Detector/Detector.h"

#include <Eigen/Cholesky>
#include <Eigen/Dense>

#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <TString.h>
#include <TVector3.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>

namespace DeconvAlignment {
namespace {

struct AlignmentCovariance {
  Eigen::MatrixXd matrix[2];
  int count[2]{};
};

struct CovarianceInverseCache {
  int nTier = 0;
  std::vector<std::vector<int>> tiers;
  std::vector<Eigen::MatrixXd> inverse;
  std::vector<unsigned char> valid;
};

// 电荷中心只用于候选选择之前的三参数粗对齐；使用光滑 Huber 损失替代硬截断，保证 Migrad 目标函数连续可微。
double ChargeCenterAlignmentChi2(
    const double* par, const std::vector<SelectedCluster>& clusters,
    const std::shared_ptr<Detector>& detector, const DeconvCuts& cuts) {
  detector->SetAlignment(par[0], par[1], 0., 0., 0., par[2]);
  constexpr double kHuberDelta = 2.0;  // mm
  double loss = 0.;
  long long count = 0;
  for (const auto& selected : clusters) {
    if (selected.dutID != detector->GetID()) continue;
    double referenceK = 0., referenceB = 0.;
    ReferenceLine(*detector, selected.referenceTrack, selected.cluster.type,
                  referenceK, referenceB);
    if (!std::isfinite(referenceK) || !std::isfinite(referenceB)) continue;
    const double measured = selected.cluster.chargeposition *
                            cuts.pitchwidth[selected.cluster.type];
    const double reference = referenceB + referenceK * cuts.z_ref_position;
    const double absRes = std::abs(measured - reference);
    if (absRes <= kHuberDelta) {
      loss += absRes * absRes;
    } else {
      loss += 2. * kHuberDelta * absRes - kHuberDelta * kHuberDelta;
    }
    ++count;
  }
  return count > 0 ? loss : 1.e30;
}

// 协方差只用全部入选样本中所有模板层均有效且通过固定 mask 的 cluster 估计。
// 这样得到的是标准样本协方差，保证完整矩阵及其主子矩阵保持正定。
bool CalculateAlignmentCovariance(
    const std::vector<SelectedCluster>& clusters,
    const std::shared_ptr<Detector>& detector, const TierMask& mask,
    int nTier, AlignmentCovariance& output) {
  std::vector<Eigen::VectorXd> samples[2];
  for (size_t index = 0; index < clusters.size(); ++index) {
    const auto& selected = clusters[index];
    if (selected.dutID != detector->GetID() || index >= mask.size()) continue;
    Eigen::VectorXd residual(nTier);
    bool complete = true;
    for (int tier = 0; tier < nTier; ++tier) {
      if (tier >= static_cast<int>(mask[index].size()) || !mask[index][tier] ||
          tier >= static_cast<int>(selected.residual.residual.size()) ||
          !std::isfinite(selected.residual.residual[tier])) {
        complete = false;
        break;
      }
      residual[tier] = selected.residual.residual[tier];
    }
    if (complete) samples[selected.cluster.type].push_back(residual);
  }
  for (int type = 0; type < 2; ++type) {
    output.count[type] = samples[type].size();
    if (output.count[type] <= nTier) {
      std::cerr << "DeconvAlignment: type " << type << " has only "
                << output.count[type] << " complete clusters for "
                << nTier << " tiers; need more than " << nTier
                << " to estimate the full alignment covariance.\n";
      return false;
    }
    Eigen::VectorXd mean = Eigen::VectorXd::Zero(nTier);
    for (const auto& sample : samples[type]) mean += sample;
    mean /= output.count[type];
    output.matrix[type] = Eigen::MatrixXd::Zero(nTier, nTier);
    for (const auto& sample : samples[type]) {
      const Eigen::VectorXd centered = sample - mean;
      output.matrix[type] += centered * centered.transpose();
    }
    output.matrix[type] /= output.count[type] - 1.;
    output.matrix[type] =
        0.5 * (output.matrix[type] + output.matrix[type].transpose());
    Eigen::LLT<Eigen::MatrixXd> decomposition(output.matrix[type]);
    if (decomposition.info() != Eigen::Success) {
      std::cerr << "DeconvAlignment: alignment covariance is not "
                   "positive definite for type " << type << std::endl;
      return false;
    }
  }
  return true;
}

CovarianceInverseCache BuildCovarianceInverseCache(
    const Eigen::MatrixXd& covariance) {
  const int nTier = covariance.rows();
  const int nMasks = 1 << nTier;
  CovarianceInverseCache cache;
  cache.nTier = nTier;
  cache.tiers.resize(nMasks);
  cache.inverse.resize(nMasks);
  cache.valid.assign(nMasks, 0);
  for (int bits = 0; bits < nMasks; ++bits) {
    for (int tier = 0; tier < nTier; ++tier) {
      if (bits & (1 << tier)) cache.tiers[bits].push_back(tier);
    }
    const int nSelected = cache.tiers[bits].size();
    if (nSelected < 2) continue;
    Eigen::MatrixXd sub(nSelected, nSelected);
    for (int i = 0; i < nSelected; ++i) {
      for (int j = 0; j < nSelected; ++j) {
        sub(i, j) = covariance(cache.tiers[bits][i], cache.tiers[bits][j]);
      }
    }
    Eigen::LLT<Eigen::MatrixXd> decomposition(sub);
    if (decomposition.info() != Eigen::Success) continue;
    cache.inverse[bits] = decomposition.solve(
        Eigen::MatrixXd::Identity(nSelected, nSelected));
    cache.valid[bits] = cache.inverse[bits].allFinite();
  }
  return cache;
}

double TierCovarianceAlignmentChi2(
    const double* par, const std::vector<SelectedCluster>& clusters,
    const std::shared_ptr<Detector>& detector, const TierMask& mask,
    const std::array<CovarianceInverseCache, 2>& inverseCache,
    bool sixParameters) {
  if (!sixParameters) {
    detector->SetAlignment(par[0], par[1], 0., 0., 0., par[2]);
  } else {
    detector->SetAlignment(par[0], par[1], par[2], par[3], par[4], par[5]);
  }
  const int nTier = inverseCache[0].nTier;
  double chi2 = 0.;
  long long count = 0;
  for (size_t clusterIndex = 0; clusterIndex < clusters.size(); ++clusterIndex) {
    const auto& selected = clusters[clusterIndex];
    if (selected.dutID != detector->GetID() || clusterIndex >= mask.size()) {
      continue;
    }
    const int type = selected.cluster.type;
    int bits = 0;
    for (int tier = 0; tier < nTier; ++tier) {
      if (tier < static_cast<int>(mask[clusterIndex].size()) &&
          mask[clusterIndex][tier] &&
          tier < static_cast<int>(selected.residual.position.size()) &&
          std::isfinite(selected.residual.position[tier])) {
        bits |= 1 << tier;
      }
    }
    if (bits >= static_cast<int>(inverseCache[type].valid.size()) ||
        !inverseCache[type].valid[bits]) {
      continue;
    }
    double referenceK = 0., referenceB = 0.;
    ReferenceLine(*detector, selected.referenceTrack, type,
                  referenceK, referenceB);
    if (!std::isfinite(referenceK) || !std::isfinite(referenceB)) continue;
    const auto& tiers = inverseCache[type].tiers[bits];
    Eigen::VectorXd residual(tiers.size());
    for (int i = 0; i < static_cast<int>(tiers.size()); ++i) {
      const int tier = tiers[i];
      residual[i] = selected.residual.position[tier] -
                    (referenceB + referenceK * selected.residual.z_vec[tier]);
    }
    chi2 += residual.dot(inverseCache[type].inverse[bits] * residual);
    ++count;
  }
  // 返回总 chi2（不再除以 count），与 Minuit2 默认 ErrorDef=1 的 EDM 停止判据一致
  return count > 0 ? chi2 : 1.e30;
}

}  // namespace

void ReferenceLine(const Detector& detector, const Track& track, int type,
                   double& k, double& b) {
  const TVector3 globalHit = detector.CalcHitFromTrack(track);
  const TVector3 localHit = detector.GlobalToLocal(globalHit);
  const TVector3 globalDirection(track.kx, track.ky, 1.);
  const TVector3 localDirection = detector.GlobalDirToLocal(globalDirection);
  if (std::abs(localDirection.Z()) <= 1.e-12) {
    k = std::numeric_limits<double>::quiet_NaN();
    b = std::numeric_limits<double>::quiet_NaN();
    return;
  }
  k = localDirection[type] / localDirection.Z();
  b = localHit[type];
}

void UpdateClusterResidual(SelectedCluster& selected,
                           const Detector& detector,
                           const DeconvCuts& cuts) {
  selected.residual.event = selected.event;
  selected.residual.type = selected.cluster.type;
  selected.residual.n_tier = selected.cluster.n_tier;
  ReferenceLine(detector, selected.referenceTrack, selected.cluster.type,
                selected.residual.trueK, selected.residual.trueB);
  selected.residual.z_vec = selected.cluster.z_vec;
  selected.residual.position.assign(
      selected.cluster.n_tier, std::numeric_limits<double>::quiet_NaN());
  selected.residual.residual.assign(
      selected.cluster.n_tier, std::numeric_limits<double>::quiet_NaN());
  for (int tier = 0; tier < selected.cluster.n_tier; ++tier) {
    if (!(selected.cluster.chargetier[tier] > 0.) ||
        !std::isfinite(selected.cluster.pos[tier])) {
      continue;
    }
    const double position = selected.cluster.pos[tier] *
                            cuts.pitchwidth[selected.cluster.type];
    const double reference = selected.residual.trueB +
                             selected.residual.trueK *
                                 selected.cluster.z_vec[tier];
    selected.residual.position[tier] = position;
    selected.residual.residual[tier] = position - reference;
  }
}

// 在粗对齐后的几何上生成一次固定的逐层 5 sigma mask。后续迭代只更新
// 几何和协方差，不再改变样本，避免通过改变入选点制造假收敛。
TierMask BuildAlignmentTierMask(
    const std::vector<SelectedCluster>& clusters,
    const std::shared_ptr<Detector>& detector, int nTier,
    double refineNSigma) {
  TierMask mask(clusters.size(), std::vector<unsigned char>(nTier, 0));
  std::vector<std::vector<double>> values[2] = {
      std::vector<std::vector<double>>(nTier),
      std::vector<std::vector<double>>(nTier)};
  for (const auto& selected : clusters) {
    if (selected.dutID != detector->GetID()) continue;
    for (int tier = 0; tier < nTier; ++tier) {
      if (tier < static_cast<int>(selected.residual.residual.size()) &&
          std::isfinite(selected.residual.residual[tier])) {
        values[selected.cluster.type][tier].push_back(
            selected.residual.residual[tier]);
      }
    }
  }
  std::vector<double> mean[2] = {std::vector<double>(nTier),
                                 std::vector<double>(nTier)};
  std::vector<double> sigma[2] = {std::vector<double>(nTier),
                                  std::vector<double>(nTier)};
  for (int type = 0; type < 2; ++type) {
    for (int tier = 0; tier < nTier; ++tier) {
      const char direction = type ? 'Y' : 'X';
      auto fitted = AnalysisPlotUtils::FitGaussianHistogram(
          values[type][tier],
          Form("alignmentMask%cTier%dDet%d", direction, tier,
               detector->GetID()),
          Form("%c tier %d residual for alignment mask;residual [mm];points",
               direction, tier),
          800, -4., 4.,
          Form("alignmentMaskGaussian%cTier%dDet%d", direction, tier,
               detector->GetID()));
      mean[type][tier] = fitted.fit.valid ? fitted.fit.mean
                                          : fitted.histogram->GetMean();
      sigma[type][tier] = fitted.fit.valid ? fitted.fit.sigma
                                           : fitted.histogram->GetRMS();
    }
  }
  long long accepted[2]{}, total[2]{};
  for (size_t index = 0; index < clusters.size(); ++index) {
    const auto& selected = clusters[index];
    if (selected.dutID != detector->GetID()) continue;
    const int type = selected.cluster.type;
    for (int tier = 0; tier < nTier; ++tier) {
      if (tier >= static_cast<int>(selected.residual.residual.size())) continue;
      const double residual = selected.residual.residual[tier];
      if (!std::isfinite(residual)) continue;
      ++total[type];
      const double width = refineNSigma * sigma[type][tier];
      if (!(width > 0.) || std::abs(residual - mean[type][tier]) <= width) {
        mask[index][tier] = 1;
        ++accepted[type];
      }
    }
  }
  std::cout << "DUT " << detector->GetID()
            << " 全样本固定层点筛选 (" << refineNSigma << " sigma): X="
            << accepted[0] << "/" << total[0] << ", Y="
            << accepted[1] << "/" << total[1] << std::endl;
  return mask;
}

bool RunDetectorAlignment(std::vector<SelectedCluster>& clusters,
                          const std::shared_ptr<Detector>& detector,
                          const DeconvCuts& cuts,
                          AlignmentPass pass,
                          const AlignmentOptions& options) {
  if (!detector) return false;
  const TVector3 boundCenterPosition = detector->GetAlignPos();
  const TVector3 boundCenterRotation = detector->GetAlignRot();
  auto run = [&](bool sixParameters, const TierMask* tierMask,
                 const AlignmentCovariance* covariance,
                 double& minimum) {
    auto minimizer = std::unique_ptr<ROOT::Math::Minimizer>(
        ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    if (!minimizer) return false;
    std::array<CovarianceInverseCache, 2> inverseCache;
    if (covariance) {
      inverseCache[0] = BuildCovarianceInverseCache(covariance->matrix[0]);
      inverseCache[1] = BuildCovarianceInverseCache(covariance->matrix[1]);
    }
    const unsigned int nParameters = sixParameters ? 6 : 3;
    auto objective = [&](const double* par) {
      if (!tierMask || !covariance) {
        return ChargeCenterAlignmentChi2(par, clusters, detector, cuts);
      }
      return TierCovarianceAlignmentChi2(
          par, clusters, detector, *tierMask, inverseCache, sixParameters);
    };
    ROOT::Math::Functor function(objective, nParameters);
    minimizer->SetFunction(function);
    minimizer->SetTolerance(0.001);
    minimizer->SetMaxFunctionCalls(200000);
    minimizer->SetPrintLevel(0);
    const TVector3 alignPos = detector->GetAlignPos();
    const TVector3 alignRot = detector->GetAlignRot();
    const double transverseBound = pass == AlignmentPass::CoarseOnly ? 5. : 2.;
    minimizer->SetLimitedVariable(0, "dx", alignPos.X(), 0.001,
                                  boundCenterPosition.X() - transverseBound,
                                  boundCenterPosition.X() + transverseBound);
    minimizer->SetLimitedVariable(1, "dy", alignPos.Y(), 0.001,
                                  boundCenterPosition.Y() - transverseBound,
                                  boundCenterPosition.Y() + transverseBound);
    if (!sixParameters) {
      minimizer->SetLimitedVariable(2, "rotZ", alignRot.Z(), 0.0001,
                                    boundCenterRotation.Z() - 0.05,
                                    boundCenterRotation.Z() + 0.05);
    } else {
      if (options.fitZ) {
        minimizer->SetLimitedVariable(2, "dz", alignPos.Z(), 0.01,
                                      boundCenterPosition.Z() - options.zRange,
                                      boundCenterPosition.Z() + options.zRange);
      } else {
        minimizer->SetFixedVariable(2, "dz", alignPos.Z());
      }
      minimizer->SetLimitedVariable(3, "rotX", alignRot.X(), 0.0001,
                                    boundCenterRotation.X() - 0.1,
                                    boundCenterRotation.X() + 0.1);
      minimizer->SetLimitedVariable(4, "rotY", alignRot.Y(), 0.0001,
                                    boundCenterRotation.Y() - 0.1,
                                    boundCenterRotation.Y() + 0.1);
      minimizer->SetLimitedVariable(5, "rotZ", alignRot.Z(), 0.0001,
                                    boundCenterRotation.Z() - 0.1,
                                    boundCenterRotation.Z() + 0.1);
    }
    const bool success = minimizer->Minimize();
    if (!success) {
      std::cerr << "[DeconvAlignment] Alignment Minimizer did not converge ("
                << (sixParameters ? "6-par" : "3-par")
                << "): status=" << minimizer->Status()
                << ", edm=" << minimizer->Edm()
                << ", nCalls=" << minimizer->NCalls()
                << ", covStatus=" << minimizer->CovMatrixStatus() << "\n";
    }
    const double* result = minimizer->X();
    if (!result) return false;
    for (unsigned int i = 0; i < nParameters; ++i) {
      if (!std::isfinite(result[i])) return false;
    }
    minimum = minimizer->MinValue();
    if (!sixParameters) {
      detector->SetAlignment(result[0], result[1], 0., 0., 0., result[2]);
    } else {
      detector->SetAlignment(result[0], result[1], result[2],
                             result[3], result[4], result[5]);
    }
    return success;
  };

  // 粗对齐只使用不依赖参考位置选出的单 cluster 事例。正式候选必须等这一步
  // 完成后再选择，因此粗对齐和精对齐不能在同一次调用中连续执行。
  if (pass == AlignmentPass::CoarseOnly) {
    double minimum = 0.;
    const bool success = run(false, nullptr, nullptr, minimum);
    const TVector3 position = detector->GetPos();
    const TVector3 rotation = detector->GetRot();
    std::cout << "DUT " << detector->GetID() << " coarse-aligned geometry: "
              << "\"position\": [" << position.X() << ", " << position.Y()
              << ", " << position.Z() << "], \"rotation\": ["
              << rotation.X() << ", " << rotation.Y() << ", "
              << rotation.Z() << "]\n";
    return success;
  }

  const int nTier = clusters.front().cluster.n_tier;
  const TierMask tierMask = BuildAlignmentTierMask(
      clusters, detector, nTier, options.refineNSigma);
  double previousChi2 = std::numeric_limits<double>::infinity();
  int consecutiveConverged = 0;
  bool converged = false;
  for (int iteration = 0; iteration < options.maxIterations; ++iteration) {
    AlignmentCovariance covarianceBefore;
    if (!CalculateAlignmentCovariance(
            clusters, detector, tierMask, nTier, covarianceBefore)) {
      return false;
    }
    const TVector3 positionBefore = detector->GetAlignPos();
    const TVector3 rotationBefore = detector->GetAlignRot();
    double minimum = 0.;
    if (iteration == 0) {
      double coarseMinimum = 0.;
      if (!run(false, &tierMask, &covarianceBefore, coarseMinimum)) {
        return false;
      }
    }
    if (!run(true, &tierMask, &covarianceBefore, minimum)) return false;
    for (auto& selected : clusters) {
      if (selected.dutID == detector->GetID()) {
        UpdateClusterResidual(selected, *detector, cuts);
      }
    }
    AlignmentCovariance covarianceAfter;
    if (!CalculateAlignmentCovariance(
            clusters, detector, tierMask, nTier, covarianceAfter)) {
      return false;
    }
    const TVector3 positionAfter = detector->GetAlignPos();
    const TVector3 rotationAfter = detector->GetAlignRot();
    const double transversePositionChange = std::max(
        std::abs(positionAfter.X() - positionBefore.X()),
        std::abs(positionAfter.Y() - positionBefore.Y()));
    const double zChange =
        std::abs(positionAfter.Z() - positionBefore.Z());
    const double rotationChange = std::max({
        std::abs(rotationAfter.X() - rotationBefore.X()),
        std::abs(rotationAfter.Y() - rotationBefore.Y()),
        std::abs(rotationAfter.Z() - rotationBefore.Z())});
    double covarianceChange = 0.;
    for (int type = 0; type < 2; ++type) {
      const double denominator = covarianceBefore.matrix[type].norm();
      if (denominator > 0.) {
        covarianceChange = std::max(
            covarianceChange,
            (covarianceAfter.matrix[type] -
             covarianceBefore.matrix[type]).norm() / denominator);
      }
    }
    const double chi2Change = std::isfinite(previousChi2) && previousChi2 > 0.
        ? std::abs(minimum - previousChi2) / previousChi2
        : std::numeric_limits<double>::infinity();
    const bool stable =
        transversePositionChange < options.positionTolerance &&
        zChange < options.zTolerance &&
        rotationChange < options.rotationTolerance &&
        covarianceChange < options.covarianceTolerance &&
        chi2Change < options.chi2Tolerance;
    consecutiveConverged = stable ? consecutiveConverged + 1 : 0;
    std::cout << "DUT " << detector->GetID()
              << " covariance alignment iteration " << iteration + 1
              << ": chi2=" << minimum
              << ", dXY=" << transversePositionChange << " mm"
              << ", dZ=" << zChange << " mm"
              << ", dRotation=" << rotationChange << " rad"
              << ", dCovariance=" << covarianceChange
              << ", dChi2=" << chi2Change
              << ", complete X/Y=" << covarianceAfter.count[0] << "/"
              << covarianceAfter.count[1] << std::endl;
    previousChi2 = minimum;
    if (consecutiveConverged >= 2) {
      converged = true;
      break;
    }
  }
  const TVector3 position = detector->GetPos();
  const TVector3 rotation = detector->GetRot();
  std::cout << "DUT " << detector->GetID() << " aligned geometry: "
            << "\"position\": [" << position.X() << ", " << position.Y()
            << ", " << position.Z() << "], \"rotation\": ["
            << rotation.X() << ", " << rotation.Y() << ", "
            << rotation.Z() << "]\n";
  if (!converged) {
    std::cerr << "DeconvAlignment: covariance alignment did not "
                 "converge in " << options.maxIterations << " iterations.\n";
  }
  return converged;
}

}  // namespace DeconvAlignment
