// 独立路径子深度局部模板盲迭代精修入口（接力 exp_nnls）：
// 输入：exp_nnls 产出的初值 DeConvInfo.root + DeconvDelay_t0.root + 原始波形 + 局部模板
// 输出：精修后的 DeConvInfo_pathseg.root（或配置指定的输出文件），与下游 align/track/plot 完全同格式

#include "solver/analysis_utils_AIinit.h"
#include "solver/crossing_template_AIinit.h"
#include "model/data_model_AIinit.h"
#include "solver/deconv_common_AIinit.h"
#include "waveform/waveform_AIinit.h"
#include "io/exp_config_AIinit.h"

#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

namespace {

constexpr int kDirections = DeconvCommon::kDirections;
constexpr int kNLayers = CrossingSubZTemplate::kNLayers;
constexpr int kNSubZ = CrossingSubZTemplate::kNSubZ;
constexpr double kDuHalfMm = 0.40;
constexpr double kTiny = 1e-12;

struct PathSegParams {
  std::string crossingTemplateFile;
  double shaperTauNs = 43.36;
  std::string centroidWeightMode = "signal";
  double saturationAmp = 0.;
  int saturatedFitPoint[kDirections] = {0, 0};
  int pathSamples = 20;
  int maxRounds = 10;
  double damping = 0.5;
  double stepThresholdMm = 0.0005;
  int clusterMaxSize = 10;
  int progressInterval = 1000;
};

struct StripWave {
  int stripID = 0;
  double positionMm = 0.;
  int fitPoints = 0;
  std::vector<double> wave;
};

struct StripDeconvUpdate {
  int stripID = 0;
  std::array<double, kNLayers> charge{};
  double rnormNo = 0.;
  double rnorm = 0.;
};

PathSegParams LoadPathSegParams(const nlohmann::json& merged) {
  PathSegParams p;
  p.crossingTemplateFile = merged.value("crossingTemplateFile", std::string());
  p.shaperTauNs = merged.value("shaperTauNs", p.shaperTauNs);
  p.centroidWeightMode = merged.value("centroidWeightMode", p.centroidWeightMode);
  p.saturationAmp = merged.contains("saturationAmp") ? merged.value("saturationAmp", 0.0)
                                                     : merged.value("saturatedAmpThreshold", 0.0);
  const auto satPts = DeconvCommon::LoadOptionalFitPointPair(merged, "saturatedFitPoint");
  p.saturatedFitPoint[0] = satPts[0];
  p.saturatedFitPoint[1] = satPts[1];
  p.pathSamples = merged.value("pathSamples", p.pathSamples);
  p.maxRounds = merged.value("maxRounds", p.maxRounds);
  p.damping = merged.value("damping", p.damping);
  p.stepThresholdMm = merged.value("stepThresholdMm", p.stepThresholdMm);
  p.clusterMaxSize = merged.value("clusterMaxSize", p.clusterMaxSize);
  p.progressInterval = merged.value("progressInterval", p.progressInterval);
  return p;
}

// 沿当前估计径迹在每层做路径积分查局部模板，构造专属响应矩阵并解 NNLS。
DeconvCommon::LayerReco SolvePathSegmentNNLS(const CrossingSubZTemplate& table, int axis, const ClusterTrack& uTrack,
                                             const ClusterTrack& vTrack, const std::vector<StripWave>& rawStrips,
                                             double zRef, double pitchOrth, int pathSamples, bool signalWeight,
                                             std::vector<StripDeconvUpdate>* stripUpdates) {
  DeconvCommon::LayerReco reco;
  reco.posMm.assign(kNLayers, std::numeric_limits<double>::quiet_NaN());
  reco.charge.assign(kNLayers, 0.);
  if (stripUpdates) stripUpdates->clear();

  double layerDenom[kNLayers]{};
  double layerNumer[kNLayers]{};
  const int maxPts = table.fitPoints[axis];
  std::vector<double> unit(maxPts, 0.);
  std::vector<double> waveSub;
  waveSub.reserve(maxPts);
  std::array<std::vector<double>, kNLayers> col;
  for (int l = 0; l < kNLayers; ++l) col[l].resize(maxPts, 0.);

  for (const auto& strip : rawStrips) {
    const int nPts =
        std::min<int>({strip.fitPoints > 0 ? strip.fitPoints : maxPts, static_cast<int>(strip.wave.size()), maxPts});
    if (nPts <= 0) continue;

    double weightSum[kNLayers]{};
    for (int l = 0; l < kNLayers; ++l) {
      std::fill_n(col[l].data(), nPts, 0.);
      const double zLow = table.tierLower[l];
      const double zSpan = table.tierUpper[l] - zLow;
      for (int m = 0; m < pathSamples; ++m) {
        const double z = zLow + (m + 0.5) * zSpan / pathSamples;
        const double u = uTrack.microTPCposition + uTrack.k * (z - zRef);
        const double v = vTrack.microTPCposition + vTrack.k * (z - zRef);
        const double du = u - strip.positionMm;
        if (!(std::fabs(du) < kDuHalfMm)) continue;
        const double dv = v - std::round(v / pitchOrth) * pitchOrth;
        const double fA = 1. - std::fabs(du) / kDuHalfMm;
        weightSum[l] += fA;
        table.Eval(axis, l, du, dv, z, unit);
        for (int k = 0; k < nPts; ++k) col[l][k] += fA * unit[k];
      }
      if (weightSum[l] > 0.) {
        for (int k = 0; k < nPts; ++k) col[l][k] /= weightSum[l];
      }
    }

    int activeLayers[kNLayers]{};
    int activeCount = 0;
    for (int l = 0; l < kNLayers; ++l) {
      if (weightSum[l] > 0.) activeLayers[activeCount++] = l;
    }
    if (activeCount == 0) continue;

    Eigen::MatrixXd matA(nPts, activeCount);
    double colNorm[kNLayers]{};
    for (int idx = 0; idx < activeCount; ++idx) {
      const int l = activeLayers[idx];
      double normSum = 0.;
      for (int k = 0; k < nPts; ++k) {
        matA(k, idx) = col[l][k];
        normSum += col[l][k];
      }
      colNorm[l] = normSum;
    }

    waveSub.assign(strip.wave.begin(), strip.wave.begin() + nPts);
    const double waveNorm = std::sqrt(std::inner_product(waveSub.begin(), waveSub.end(), waveSub.begin(), 0.));
    const auto [chargeSol, residual] = AnalysisUtils::SolveNNLSLawHanson(waveSub, matA);
    if (static_cast<int>(chargeSol.size()) != activeCount || !std::isfinite(residual)) continue;

    StripDeconvUpdate upd;
    upd.stripID = strip.stripID;
    upd.rnormNo = residual;
    upd.rnorm = (waveNorm > 0.) ? (residual / waveNorm) : 0.;
    for (int idx = 0; idx < activeCount; ++idx) {
      const int l = activeLayers[idx];
      if (!std::isfinite(chargeSol[idx])) continue;
      const double qPos = std::max(0., chargeSol[idx]);
      const double w = signalWeight ? (qPos * colNorm[l]) : qPos;
      upd.charge[l] = w;
      reco.charge[l] += w;
      layerDenom[l] += w;
      layerNumer[l] += w * strip.positionMm;
    }
    if (stripUpdates) stripUpdates->push_back(upd);
  }

  for (int l = 0; l < kNLayers; ++l) {
    if (layerDenom[l] > kTiny) reco.posMm[l] = layerNumer[l] / layerDenom[l];
  }
  return reco;
}

// 两方向 Gauss-Seidel 阻尼盲迭代：以初值簇为起点，零读取 Tracker 真值。
bool IterateClusterPair(const CrossingSubZTemplate& table, const std::vector<double>& zVec, double zRef,
                        const double (&pitch)[kDirections], const PathSegParams& params, bool signalWeight,
                        const ClusterDeconv* pairClusters[kDirections],
                        const std::vector<StripWave> (&rawStrips)[kDirections],
                        ClusterTrack (&finalTrack)[kDirections]) {
  for (int d = 0; d < kDirections; ++d) {
    finalTrack[d] = DeconvCommon::FitClusterChargeWeightedTrack(*pairClusters[d], zVec, zRef, pitch[d]);
  }
  if (!finalTrack[0].isValid || !finalTrack[1].isValid) return false;

  for (int round = 0; round < params.maxRounds; ++round) {
    bool bothValid = true;
    double maxStepMid = 0., maxStepSlope = 0.;
    for (int d = 0; d < kDirections; ++d) {
      const auto candReco = SolvePathSegmentNNLS(table, d, finalTrack[d], finalTrack[1 - d], rawStrips[d], zRef,
                                                 pitch[1 - d], params.pathSamples, signalWeight, nullptr);
      const ClusterTrack cand = DeconvCommon::FitChargeWeightedTrack(candReco.posMm, candReco.charge, zVec, zRef);
      if (!cand.isValid) {
        bothValid = false;
        continue;
      }
      const double dMid = params.damping * (cand.microTPCposition - finalTrack[d].microTPCposition);
      const double dSlope = params.damping * (cand.k - finalTrack[d].k);
      finalTrack[d].microTPCposition += dMid;
      finalTrack[d].k += dSlope;
      finalTrack[d].b = finalTrack[d].microTPCposition - finalTrack[d].k * zRef;
      maxStepMid = std::max(maxStepMid, std::fabs(dMid));
      maxStepSlope = std::max(maxStepSlope, std::fabs(dSlope));
    }
    if (bothValid && maxStepMid < params.stepThresholdMm && maxStepSlope * zRef < params.stepThresholdMm) {
      return true;
    }
  }
  return false;
}

void ApplyClusterPathUpdate(ClusterDeconv& cluster, std::vector<StripHitDeconv>& eventStrips,
                            const DeconvCommon::LayerReco& reco, const std::vector<StripDeconvUpdate>& updates,
                            double pitchAxis, const DeconvCuts& cuts, int clusterMaxSize) {
  for (auto& strip : eventStrips) {
    if (strip.type != cluster.type) continue;
    for (const auto& upd : updates) {
      if (upd.stripID == strip.ID) {
        strip.chargetier.assign(upd.charge.begin(), upd.charge.end());
        strip.rnorm_no = upd.rnormNo;
        strip.rnorm = upd.rnorm;
        break;
      }
    }
  }

  cluster.chargetier.assign(kNLayers, 0.);
  cluster.pos.assign(kNLayers, std::numeric_limits<double>::infinity());
  cluster.tier_hascharge = 0;
  for (int l = 0; l < kNLayers; ++l) {
    cluster.chargetier[l] = reco.charge[l];
    if (reco.charge[l] > kTiny && std::isfinite(reco.posMm[l])) {
      cluster.pos[l] = reco.posMm[l] / pitchAxis;
      ++cluster.tier_hascharge;
    }
  }
  cluster.isValid = IsClusterDeconvCandidate(cluster, cuts) && !cluster.isBad &&
                    (clusterMaxSize <= 0 || cluster.size <= clusterMaxSize);
}

}  // namespace

int main(int argc, char* argv[]) {
  if (argc != 3) {
    std::cerr << "Usage: " << argv[0] << " <config_json> <output_dir>\n";
    return 1;
  }

  // ===== 1. 读取配置、局部模板、延迟表、t1 与上游初值 DeConvInfo.root =====
  exp_reco::RunContext ctx;
  if (!exp_reco::LoadRunContext(argv[1], argv[2], "PathSegmentNNLS_AIinit", ctx)) return 1;
  auto cfg = DeconvCommon::LoadCommonConfig(ctx);
  const auto p = LoadPathSegParams(cfg.merged);
  const bool satInvalid = p.saturationAmp > 0. &&
                          (p.saturatedFitPoint[0] <= 0 || p.saturatedFitPoint[1] <= 0 ||
                           p.saturatedFitPoint[0] > cfg.cuts.fit_point[0] ||
                           p.saturatedFitPoint[1] > cfg.cuts.fit_point[1]);
  if (!(cfg.electronicsSampleInterval > 0.) || cfg.cuts.fit_point[0] <= 0 || cfg.cuts.fit_point[1] <= 0 ||
      p.crossingTemplateFile.empty() || !(p.shaperTauNs > 0.) || p.pathSamples <= 0 || p.maxRounds <= 0 ||
      !(p.damping > 0. && p.damping <= 1.) || !(p.stepThresholdMm > 0.) ||
      (p.centroidWeightMode != "signal" && p.centroidWeightMode != "linear") || satInvalid) {
    std::cerr << "[exp_path_seg] Invalid configuration.\n";
    return 1;
  }

  const std::string inPath = exp_reco::ResolveOutputPath(ctx.output_dir, cfg.deconvFile);
  const std::string outPath = exp_reco::ResolveOutputPath(ctx.output_dir, cfg.pathSegDeconvFile);
  if (std::filesystem::weakly_canonical(inPath) == std::filesystem::weakly_canonical(outPath) ||
      (std::filesystem::exists(inPath) && std::filesystem::exists(outPath) &&
       std::filesystem::equivalent(inPath, outPath))) {
    std::cerr << "[exp_path_seg] pathSegDeconvFile must differ from deconvFile.\n";
    return 1;
  }

  CrossingSubZTemplate table;
  if (!table.LoadAndConvolve(p.crossingTemplateFile, p.shaperTauNs, cfg.cuts.fit_point,
                             cfg.electronicsSampleInterval)) {
    return 1;
  }
  std::cout << "[exp_path_seg] Loaded " << (kDirections * kNLayers * kNSubZ * table.nXYBins * table.nXYBins)
            << " subz cells (" << table.nXYBins << "x" << table.nXYBins << ", "
            << static_cast<int>(std::llround(table.binWidthMm * 1000.0)) << " um), tau=" << p.shaperTauNs
            << " ns, mode=" << p.centroidWeightMode << '\n';

  auto parser = DeconvCommon::OpenRawParser(ctx);
  if (!parser) return 1;

  const std::string delayPath = exp_reco::ResolveOutputPath(ctx.output_dir, cfg.delayMapFile);
  std::array<std::array<double, DeconvCommon::kStrips>, kDirections> delayMap{};
  if (!DeconvCommon::LoadDelayMap(delayPath, delayMap)) return 1;

  std::vector<double> eventTimeShift;
  if (cfg.useScintillatorT1 && !DeconvCommon::LoadEventTimeShifts(*parser, eventTimeShift)) return 1;

  TFile fIn(inPath.c_str(), "READ");
  auto* tIn = fIn.Get<TTree>("DeconvTree_Normal");
  if (!tIn) {
    std::cerr << "[exp_path_seg] Missing DeconvTree_Normal in " << inPath << " (run exp_nnls first).\n";
    return 1;
  }

  int eventID = 0, dutID = 0, clusternum[2]{};
  Track* trackIn = nullptr;
  std::vector<StripHitDeconv>* stripsIn = nullptr;
  std::vector<ClusterDeconv>* clustersIn = nullptr;
  tIn->SetBranchAddress("eventID", &eventID);
  tIn->SetBranchAddress("dutID", &dutID);
  tIn->SetBranchAddress("track", &trackIn);
  tIn->SetBranchAddress("StripHitDeconvs", &stripsIn);
  tIn->SetBranchAddress("ClusterDeconvs", &clustersIn);
  tIn->SetBranchAddress("clusternum_X", &clusternum[0]);
  tIn->SetBranchAddress("clusternum_Y", &clusternum[1]);

  TFile fOut(outPath.c_str(), "RECREATE");
  if (fOut.IsZombie()) return 1;

  Track trackOut{};
  std::vector<StripHitDeconv> stripsOut;
  std::vector<ClusterDeconv> clustersOut;
  TTree tOut("DeconvTree_Normal", "路径平均子深度 NNLS 精修后的逐条电荷与 cluster 候选");
  tOut.Branch("eventID", &eventID);
  tOut.Branch("dutID", &dutID);
  tOut.Branch("StripHitDeconvs", &stripsOut);
  tOut.Branch("ClusterDeconvs", &clustersOut);
  tOut.Branch("track", &trackOut);
  tOut.Branch("clusternum_X", &clusternum[0]);
  tOut.Branch("clusternum_Y", &clusternum[1]);

  // ===== 2. 逐事例读取初值簇并执行 PathSegment 盲迭代精修 =====
  const bool signalWeight = (p.centroidWeightMode == "signal");
  const Long64_t entries =
      cfg.maxEvents > 0 ? std::min<Long64_t>(cfg.maxEvents, tIn->GetEntries()) : tIn->GetEntries();
  Long64_t totalPairs = 0, convergedPairs = 0;
  long long clusterValid[2]{}, clusterAll[2]{};

  for (Long64_t entry = 0; entry < entries; ++entry) {
    if (p.progressInterval > 0 && entry % p.progressInterval == 0) {
      std::cout << "\r[exp_path_seg] " << entry << "/" << entries << std::flush;
    }
    tIn->GetEntry(entry);
    if (!trackIn || !stripsIn || !clustersIn) continue;

    trackOut = *trackIn;
    stripsOut = *stripsIn;
    clustersOut = *clustersIn;

    // 找出两方向能量最大的有效初值簇（以及对应层 z_vec）
    int bestValid[kDirections] = {-1, -1};
    double maxEnergy[kDirections] = {-1., -1.};
    std::vector<double> tierZ;
    for (int ci = 0; ci < static_cast<int>(clustersOut.size()); ++ci) {
      const auto& c = clustersOut[ci];
      if (tierZ.empty() && static_cast<int>(c.z_vec.size()) == kNLayers) tierZ = c.z_vec;
      if (c.type >= 0 && c.type < kDirections && c.isValid && !c.isBad && c.energy > maxEnergy[c.type]) {
        maxEnergy[c.type] = c.energy;
        bestValid[c.type] = ci;
      }
    }

    if (bestValid[0] >= 0 && bestValid[1] >= 0 && static_cast<int>(tierZ.size()) == kNLayers) {
      double eventShift = 0.;
      bool shiftOk = true;
      if (cfg.useScintillatorT1) {
        if (eventID < 0 || eventID >= static_cast<int>(eventTimeShift.size()) ||
            !std::isfinite(eventTimeShift[eventID])) {
          shiftOk = false;
        } else {
          eventShift = eventTimeShift[eventID];
        }
      }
      if (shiftOk) {
        const auto rawMap = parser->LoadEvent(eventID);
        const auto rawIt = rawMap.find(dutID);
        if (rawIt != rawMap.end()) {
          std::vector<StripWave> rawStrips[kDirections];
          for (const auto& raw : rawIt->second) {
            if (raw.type < 0 || raw.type >= kDirections || raw.stripID < 1 || raw.stripID > DeconvCommon::kStrips) {
              continue;
            }
            const double rawPeak =
                raw.adc.empty() ? 0. : static_cast<double>(*std::max_element(raw.adc.begin(), raw.adc.end()));
            if (cfg.cuts.clusterMaxMaxAmp > 0 && rawPeak >= cfg.cuts.clusterMaxMaxAmp) continue;
            const bool isSat = (p.saturationAmp > 0. && rawPeak >= p.saturationAmp);
            const int fitPts = isSat ? p.saturatedFitPoint[raw.type] : cfg.cuts.fit_point[raw.type];
            const double delaySamples = (delayMap[raw.type][raw.stripID - 1] + eventShift) / cfg.electronicsSampleInterval;
            if (raw.adc.size() < static_cast<size_t>(fitPts) || !std::isfinite(delaySamples) || delaySamples < 0. ||
                delaySamples + fitPts > raw.adc.size()) {
              continue;
            }
            const auto delayed = AnalysisUtils::DelaySignal(raw.adc, delaySamples);
            rawStrips[raw.type].push_back(StripWave{raw.stripID, raw.stripID * cfg.cuts.pitchwidth[raw.type], fitPts,
                                                    std::vector<double>(delayed.begin(), delayed.begin() + fitPts)});
          }

          const ClusterDeconv initialBest[kDirections] = {clustersOut[bestValid[0]], clustersOut[bestValid[1]]};
          auto run_pair = [&](const ClusterDeconv* pairPtr[kDirections], int updateDir, int clusterIdx) {
            ClusterTrack finalTrack[kDirections];
            ++totalPairs;
            if (IterateClusterPair(table, tierZ, cfg.cuts.z_ref_position, cfg.cuts.pitchwidth, p, signalWeight,
                                   pairPtr, rawStrips, finalTrack)) {
              ++convergedPairs;
            }
            if (!finalTrack[0].isValid || !finalTrack[1].isValid) return;
            for (int d = 0; d < kDirections; ++d) {
              if (updateDir >= 0 && d != updateDir) continue;
              const int targetIdx = (updateDir >= 0) ? clusterIdx : bestValid[d];
              std::vector<StripDeconvUpdate> updates;
              const auto reco = SolvePathSegmentNNLS(table, d, finalTrack[d], finalTrack[1 - d], rawStrips[d],
                                                     cfg.cuts.z_ref_position, cfg.cuts.pitchwidth[1 - d], p.pathSamples,
                                                     signalWeight, &updates);
              ApplyClusterPathUpdate(clustersOut[targetIdx], stripsOut, reco, updates, cfg.cuts.pitchwidth[d], cfg.cuts,
                                     p.clusterMaxSize);
            }
          };

          const ClusterDeconv* mainPair[kDirections] = {&initialBest[0], &initialBest[1]};
          run_pair(mainPair, -1, -1);

          for (int ci = 0; ci < static_cast<int>(clustersOut.size()); ++ci) {
            const int d = clustersOut[ci].type;
            if (d < 0 || d >= kDirections || ci == bestValid[d] || !clustersOut[ci].isValid) continue;
            const ClusterDeconv* pairPtr[kDirections]{};
            pairPtr[d] = &clustersOut[ci];
            pairPtr[1 - d] = &initialBest[1 - d];
            run_pair(pairPtr, d, ci);
          }
        }
      }
    }

    for (const auto& c : clustersOut) {
      if (c.type >= 0 && c.type < kDirections) {
        ++clusterAll[c.type];
        if (c.isValid) ++clusterValid[c.type];
      }
    }
    tOut.Fill();
  }
  std::cout << "\r[exp_path_seg] " << entries << "/" << entries << '\n';

  // ===== 3. 写出精修结果并继承上游诊断对象 =====
  fOut.cd();
  tOut.Write();
  tOut.SetDirectory(nullptr);
  for (const char* name : {"h_pedestal_type0", "h_pedestal_type1", "meanWaveformX", "meanWaveformY",
                           "meanWaveformCountX", "meanWaveformCountY", "rnormDefinition", "timeUnit", "waveformUnit"}) {
    if (auto* obj = fIn.Get(name)) obj->Write(name);
  }
  TNamed("deconvMethod", "PathSegmentNNLS").Write();
  TNamed("centroidWeightMode", p.centroidWeightMode.c_str()).Write();
  TParameter<double>("shaperTauNs", p.shaperTauNs).Write();
  TParameter<double>("saturationAmp", p.saturationAmp).Write();
  TParameter<int>("saturatedFitPointX", p.saturatedFitPoint[0]).Write();
  TParameter<int>("saturatedFitPointY", p.saturatedFitPoint[1]).Write();
  TParameter<Long64_t>("pathTotalPairs", totalPairs).Write();
  TParameter<Long64_t>("pathConvergedPairs", convergedPairs).Write();
  fOut.Close();
  fIn.Close();

  std::cout << "[exp_path_seg] Output: " << outPath << '\n';
  std::cout << "[exp_path_seg] Converged pairs: " << convergedPairs << "/" << totalPairs
            << (totalPairs > 0 ? Form(" (%.2f%%)", 100.0 * convergedPairs / totalPairs) : "") << '\n';
  std::cout << "  X valid/all=" << clusterValid[0] << "/" << clusterAll[0] << ", Y valid/all=" << clusterValid[1] << "/"
            << clusterAll[1] << '\n';
  return 0;
}
