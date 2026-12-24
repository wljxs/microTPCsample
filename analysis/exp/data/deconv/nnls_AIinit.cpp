// 独立逐条 NNLS（可选协方差白化）反卷积入口：
// 原始波形 + TrackInfo.root + DeconvDelay_t0.root + 响应矩阵 -> DeConvInfo.root

#include "solver/analysis_utils_AIinit.h"
#include "model/data_model_AIinit.h"
#include "solver/deconv_common_AIinit.h"
#include "waveform/waveform_AIinit.h"
#include "io/exp_config_AIinit.h"

#include <TFile.h>
#include <TParameter.h>
#include <TTree.h>

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <sstream>
#include <vector>

namespace {

bool LoadCsvSquareSubmatrix(const std::string& path, int dim, Eigen::MatrixXd& out) {
  std::ifstream input(path);
  if (!input) {
    std::cerr << "[exp_nnls] Cannot open covariance CSV " << path << '\n';
    return false;
  }
  out.resize(dim, dim);
  std::string line;
  int row = 0;
  while (row < dim && std::getline(input, line)) {
    if (line.empty()) continue;
    std::stringstream ss(line);
    std::string token;
    int col = 0;
    while (col < dim && std::getline(ss, token, ',')) {
      out(row, col) = std::stod(token);
      ++col;
    }
    if (col < dim) return false;
    ++row;
  }
  if (row < dim) return false;
  out = 0.5 * (out + out.transpose());
  return out.allFinite();
}

}  // namespace

int main(int argc, char* argv[]) {
  if (argc != 3) {
    std::cerr << "Usage: " << argv[0] << " <config_json> <output_dir>\n";
    return 1;
  }

  // ===== 1. 读取配置、响应矩阵、协方差（可选）、pedestal、延迟表与 t1 =====
  exp_reco::RunContext ctx;
  if (!exp_reco::LoadRunContext(argv[1], argv[2], "DeconvNNLSScript_AIinit", ctx)) return 1;
  auto cfg = DeconvCommon::LoadCommonConfig(ctx);

  const std::string cov_file[2] = {cfg.merged.value("waveformCovFileX", std::string()),
                                   cfg.merged.value("waveformCovFileY", std::string())};
  const bool cov_add_ped = cfg.merged.value("covAddPedestal", true);
  const int cluster_max_size = cfg.merged.value("clusterMaxSize", 10);
  const int progress_interval = cfg.merged.value("progressInterval", 1000);
  const double sat_amp_th =
      cfg.merged.contains("saturatedAmpThreshold") ? cfg.merged.value("saturatedAmpThreshold", 0.0)
                                                   : cfg.merged.value("saturationAmp", 0.0);
  const auto sat_fit_pt = DeconvCommon::LoadOptionalFitPointPair(cfg.merged, "saturatedFitPoint");

  if (!(cfg.waveformScale > 0.) || !(cfg.electronicsSampleInterval > 0.) || cluster_max_size < 0 ||
      cfg.cuts.fit_point[0] <= 0 || cfg.cuts.fit_point[1] <= 0 || sat_amp_th < 0. || sat_fit_pt[0] < 0 ||
      sat_fit_pt[1] < 0) {
    std::cerr << "[exp_nnls] Invalid configuration.\n";
    return 1;
  }

  auto parser = DeconvCommon::OpenRawParser(ctx);
  if (!parser) return 1;

  const std::string track_path = exp_reco::ResolveTrackPath(ctx.output_dir, cfg.trackFile);
  TFile track_file(track_path.c_str(), "READ");
  auto* track_tree = track_file.Get<TTree>("Tracks");
  if (!track_tree) {
    std::cerr << "[exp_nnls] Missing Tracks tree in " << track_path << '\n';
    return 1;
  }

  Eigen::MatrixXd response[DeconvCommon::kDirections];
  if (!DeconvCommon::LoadResponseMatrices(cfg.matrixFile, cfg.electronicsSampleInterval, cfg.waveformScale, cfg.cuts,
                                          response)) {
    return 1;
  }

  Eigen::MatrixXd response_sat[DeconvCommon::kDirections];
  int sat_pts_eff[DeconvCommon::kDirections]{0, 0};
  for (int type = 0; type < DeconvCommon::kDirections; ++type) {
    if (sat_amp_th > 0. && sat_fit_pt[type] > 0 && sat_fit_pt[type] < cfg.cuts.fit_point[type]) {
      sat_pts_eff[type] = sat_fit_pt[type];
      response_sat[type] = response[type].topRows(sat_pts_eff[type]);
    }
  }

  bool use_cov_whiten[DeconvCommon::kDirections]{false, false};
  Eigen::VectorXd cov_evals[DeconvCommon::kDirections];
  Eigen::MatrixXd cov_qt[DeconvCommon::kDirections];
  Eigen::MatrixXd cov_qt_resp[DeconvCommon::kDirections];
  for (int type = 0; type < DeconvCommon::kDirections; ++type) {
    if (cov_file[type].empty()) continue;
    Eigen::MatrixXd cov_mat;
    if (!LoadCsvSquareSubmatrix(cov_file[type], cfg.cuts.fit_point[type], cov_mat)) return 1;
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(cov_mat);
    if (es.info() != Eigen::Success) return 1;
    cov_evals[type] = es.eigenvalues().cwiseMax(0.);
    cov_qt[type] = es.eigenvectors().transpose();
    cov_qt_resp[type] = cov_qt[type] * response[type];
    use_cov_whiten[type] = true;
  }

  const auto deconvs = ctx.GetPlanesByRole(PlaneGeometry::Role::DeConv);
  std::map<int, std::map<int, std::vector<float>>> pedestal;
  if (!DeconvCommon::LoadDeconvPedestals(*parser, deconvs, pedestal)) return 1;

  const std::string delay_path = exp_reco::ResolveOutputPath(ctx.output_dir, cfg.delayMapFile);
  std::array<std::array<double, DeconvCommon::kStrips>, DeconvCommon::kDirections> delay_map{};
  if (!DeconvCommon::LoadDelayMap(delay_path, delay_map)) return 1;

  std::vector<double> event_time_shift;
  if (cfg.useScintillatorT1 && !DeconvCommon::LoadEventTimeShifts(*parser, event_time_shift)) return 1;

  // ===== 2. 事例循环：延迟波形 -> 逐条 NNLS -> 成簇 =====
  int event_id = 0;
  Track* input_track = nullptr;
  track_tree->SetBranchAddress("eventID", &event_id);
  track_tree->SetBranchAddress("track", &input_track);
  const Long64_t entries =
      cfg.maxEvents > 0 ? std::min<Long64_t>(cfg.maxEvents, track_tree->GetEntries()) : track_tree->GetEntries();

  const std::string out_path = exp_reco::ResolveOutputPath(ctx.output_dir, cfg.deconvFile);
  TFile out_file(out_path.c_str(), "RECREATE");
  if (out_file.IsZombie()) return 1;

  int dut_id = 0;
  int clusternum[2]{};
  Track track{};
  std::vector<StripHitDeconv> strip_hits_out;
  std::vector<ClusterDeconv> clusters_out;
  TTree deconv_tree("DeconvTree_Normal", "全部逐条电荷与 cluster 候选");
  deconv_tree.Branch("eventID", &event_id);
  deconv_tree.Branch("dutID", &dut_id);
  deconv_tree.Branch("StripHitDeconvs", &strip_hits_out);
  deconv_tree.Branch("ClusterDeconvs", &clusters_out);
  deconv_tree.Branch("track", &track);
  deconv_tree.Branch("clusternum_X", &clusternum[0]);
  deconv_tree.Branch("clusternum_Y", &clusternum[1]);

  long long wf_acc[2]{}, wf_rej[2]{}, sat_tot[2]{}, sat_acc[2]{};
  std::vector<double> wf_sum[2] = {std::vector<double>(cfg.cuts.fit_point[0], 0.),
                                   std::vector<double>(cfg.cuts.fit_point[1], 0.)};
  long long cl_valid[2]{}, cl_all[2]{};

  for (Long64_t i_evt = 0; i_evt < entries; ++i_evt) {
    if (progress_interval > 0 && i_evt % progress_interval == 0) {
      std::cout << "\r[exp_nnls] " << i_evt << "/" << entries << std::flush;
    }
    track_tree->GetEntry(i_evt);
    if (!input_track) continue;
    double event_shift = 0.;
    if (cfg.useScintillatorT1) {
      if (event_id < 0 || event_id >= static_cast<int>(event_time_shift.size()) ||
          !std::isfinite(event_time_shift[event_id])) {
        continue;
      }
      event_shift = event_time_shift[event_id];
    }

    const auto raw_map = parser->LoadEvent(event_id);
    for (const auto* det : deconvs) {
      const auto raw_it = raw_map.find(det->id);
      if (raw_it == raw_map.end()) continue;
      dut_id = det->id;
      track = *input_track;
      strip_hits_out.clear();
      clusters_out.clear();
      clusternum[0] = clusternum[1] = 0;

      std::vector<StripHitDeconv> strips[2];
      for (const auto& raw : raw_it->second) {
        if (raw.type < 0 || raw.type > 1 || raw.stripID < 1 || raw.stripID > DeconvCommon::kStrips) continue;
        const int fit_pts = cfg.cuts.fit_point[raw.type];
        if (raw.adc.size() < static_cast<size_t>(fit_pts)) continue;
        const auto& ped = pedestal[dut_id][raw.type];
        const double noise = raw.stripID <= static_cast<int>(ped.size()) ? 5. * ped[raw.stripID - 1] : 0.;

        StripHitDeconv strip{};
        strip.ID = raw.stripID;
        strip.type = raw.type;
        strip.isBad = det->bad_mask && det->bad_mask->IsBad(raw.type, raw.stripID);
        const double delay = delay_map[raw.type][raw.stripID - 1] + event_shift;
        const double delay_samples = delay / cfg.electronicsSampleInterval;
        if (!AnalyzeWaveformFeatures(raw.adc, noise, delay, &strip, cfg.electronicsSampleInterval, nullptr,
                                     cfg.cuts.maxFwhmSamples, cfg.cuts.maxRiseSamples) ||
            delay_samples < 0. || delay_samples + fit_pts > raw.adc.size()) {
          ++wf_rej[raw.type];
          continue;
        }
        const auto delayed = AnalysisUtils::DelaySignal(raw.adc, delay_samples);
        const bool is_sat = (sat_amp_th > 0. && strip.amp >= sat_amp_th);
        if (is_sat) ++sat_tot[raw.type];
        const int eff_pts = (is_sat && sat_pts_eff[raw.type] > 0) ? sat_pts_eff[raw.type] : fit_pts;
        std::vector<double> wf(delayed.begin(), delayed.begin() + eff_pts);

        std::vector<double> charge;
        double residual = std::numeric_limits<double>::quiet_NaN();
        if (use_cov_whiten[raw.type] && eff_pts == fit_pts) {
          Eigen::VectorXd inv_sqrt(fit_pts);
          if (cov_add_ped) {
            const double ped_sigma = (raw.stripID <= static_cast<int>(ped.size()) && ped[raw.stripID - 1] > 0.)
                                         ? static_cast<double>(ped[raw.stripID - 1])
                                         : 1.0;
            inv_sqrt = (cov_evals[raw.type].array() + ped_sigma * ped_sigma).rsqrt().matrix();
          } else {
            const double floor_eig = 1e-6 * std::max(cov_evals[raw.type].maxCoeff(), 1e-12);
            inv_sqrt = cov_evals[raw.type].cwiseMax(floor_eig).array().rsqrt().matrix();
          }
          const Eigen::Map<const Eigen::VectorXd> y_eig(wf.data(), fit_pts);
          const Eigen::VectorXd y_white = inv_sqrt.asDiagonal() * (cov_qt[raw.type] * y_eig);
          const Eigen::MatrixXd a_white = inv_sqrt.asDiagonal() * cov_qt_resp[raw.type];
          std::vector<double> y_white_vec(y_white.data(), y_white.data() + y_white.size());
          auto [q_w, res_w] = AnalysisUtils::SolveNNLSLawHanson(y_white_vec, a_white);
          charge = std::move(q_w);
          if (charge.size() == static_cast<size_t>(cfg.cuts.n_tier) && std::isfinite(res_w)) {
            const Eigen::Map<const Eigen::VectorXd> q_eig(charge.data(), charge.size());
            residual = (y_eig - response[raw.type] * q_eig).norm();
          }
        } else {
          const Eigen::MatrixXd& active_resp = (eff_pts < fit_pts) ? response_sat[raw.type] : response[raw.type];
          auto [q_n, res_n] = AnalysisUtils::SolveNNLSLawHanson(wf, active_resp);
          charge = std::move(q_n);
          residual = res_n;
        }

        const double wf_norm = std::sqrt(std::inner_product(wf.begin(), wf.end(), wf.begin(), 0.));
        if (charge.size() != static_cast<size_t>(cfg.cuts.n_tier) || !(wf_norm > 0.) || !std::isfinite(residual)) {
          ++wf_rej[raw.type];
          continue;
        }
        strip.chargetier = std::move(charge);
        strip.rnorm_no = residual;
        strip.rnorm = residual / wf_norm;
        strip.rawIndices = static_cast<int>(&raw - raw_it->second.data());
        if (strip.rnorm > cfg.cuts.rnormlim[raw.type]) {
          ++wf_rej[raw.type];
          continue;
        }
        strips[raw.type].push_back(std::move(strip));
        if (is_sat) ++sat_acc[raw.type];
        for (int k = 0; k < fit_pts; ++k) wf_sum[raw.type][k] += delayed[k];
        ++wf_acc[raw.type];
      }

      for (int type = 0; type < 2; ++type) {
        std::sort(strips[type].begin(), strips[type].end(), [](const auto& a, const auto& b) { return a.ID < b.ID; });
        int valid_cnt = 0;
        std::vector<ClusterDeconv> clusters;
        ClusterStripHits(strips[type], det->bad_mask.get(), cfg.cuts, event_id, type, valid_cnt, clusters);
        if (cluster_max_size > 0) {
          for (auto& c : clusters) {
            if (c.size > cluster_max_size && c.isValid) c.isValid = false;
          }
        }
        DeconvCommon::AppendClusterCandidates(strips[type], clusters, type, strip_hits_out, clusters_out, clusternum,
                                              cl_valid, cl_all);
      }
      deconv_tree.Fill();
    }
  }
  std::cout << "\r[exp_nnls] " << entries << "/" << entries << '\n';

  // ===== 3. 写出 DeConvInfo.root 与公共诊断 =====
  deconv_tree.Write();
  deconv_tree.SetDirectory(nullptr);
  DeconvCommon::WriteDeconvCommonDiagnostics(pedestal, dut_id, cfg.cuts.fit_point, cfg.electronicsSampleInterval,
                                             wf_sum, wf_acc);
  for (int type = 0; type < 2; ++type) {
    const char dir = type == 0 ? 'X' : 'Y';
    TParameter<Long64_t>(Form("saturatedTotal%c", dir), sat_tot[type]).Write();
    TParameter<Long64_t>(Form("saturatedAccepted%c", dir), sat_acc[type]).Write();
    TParameter<int>(Form("saturatedFitPoint%c", dir),
                    sat_pts_eff[type] > 0 ? sat_pts_eff[type] : cfg.cuts.fit_point[type])
        .Write();
  }
  TParameter<double>("saturatedAmpThreshold", sat_amp_th).Write();
  out_file.Close();

  std::cout << "[exp_nnls] Output: " << out_path << '\n';
  for (int type = 0; type < 2; ++type) {
    std::cout << "  " << (type ? "Y" : "X") << ": wf=" << wf_acc[type] << "/" << wf_rej[type]
              << ", clusters=" << cl_valid[type] << "/" << cl_all[type] << '\n';
  }
  return 0;
}
