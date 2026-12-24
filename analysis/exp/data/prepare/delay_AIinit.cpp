// 独立前沿定时标定入口：
// 原始波形 + TrackInfo.root + 响应矩阵 -> X/Y 平均波形起跳拟合 -> DeconvDelay_t0.root

#include "solver/analysis_utils_AIinit.h"
#include "model/data_model_AIinit.h"
#include "solver/deconv_common_AIinit.h"
#include "waveform/waveform_AIinit.h"
#include "io/exp_config_AIinit.h"

#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <vector>

namespace {

constexpr int kDirections = DeconvCommon::kDirections;
constexpr int kStrips = DeconvCommon::kStrips;

struct MeanWaveform {
  std::vector<double> sum;
  int count = 0;

  template <typename T>
  void Add(const std::vector<T>& wf) {
    if (sum.empty()) sum.assign(wf.size(), 0.);
    if (sum.size() != wf.size()) return;
    for (size_t i = 0; i < wf.size(); ++i) sum[i] += wf[i];
    ++count;
  }

  std::vector<double> Mean() const {
    std::vector<double> out = sum;
    if (count > 0) {
      for (double& v : out) v /= count;
    }
    return out;
  }
};

// 用 CR-RC 前沿模型 y(t) = B(t-t0)^2 + A(t-t0)^3 提取起跳零点 t0 [ns]。
bool FitOnsetT0(const std::vector<double>& wf, double dt, bool subtract_baseline, double& t0_out) {
  const int n = static_cast<int>(wf.size());
  if (n < 6 || !(dt > 0.)) return false;
  double base = 0.;
  if (subtract_baseline) {
    const int n_base = std::min(3, n);
    for (int k = 0; k < n_base; ++k) base += wf[k];
    base /= n_base;
  }

  std::vector<double> y(n, 0.);
  int pk = 0;
  for (int k = 0; k < n; ++k) {
    y[k] = wf[k] - base;
    if (y[k] > y[pk]) pk = k;
  }
  if (pk < 2 || !(y[pk] > 0.)) return false;
  const double ymax = y[pk];
  for (double& v : y) v /= ymax;

  std::vector<double> tx, yx;
  for (int k = 0; k <= pk; ++k) {
    if (y[k] >= 0.01) {
      tx.push_back(k * dt);
      yx.push_back(y[k]);
      if (tx.size() >= 6) break;
    }
  }
  if (tx.size() < 4) return false;

  TGraph g(static_cast<int>(tx.size()), tx.data(), yx.data());
  TF1 f("fOnsetDelay", "x > [0] ? ([1]*TMath::Power(x-[0],2) + [2]*TMath::Power(x-[0],3)) : 0.0", tx.front() - 30.,
        tx.back() + 5.);
  f.SetParameters(tx.front() - 15., 1e-4, -4e-7);
  f.SetParLimits(1, 0., 1.);
  if (g.Fit(&f, "RQ0") != 0) return false;
  const double t0 = f.GetParameter(0);
  if (!std::isfinite(t0) || t0 < tx.front() - 100. || t0 > tx.back()) return false;
  t0_out = t0;
  return true;
}

}  // namespace

int main(int argc, char* argv[]) {
  if (argc != 3) {
    std::cerr << "Usage: " << argv[0] << " <config_json> <output_dir>\n";
    return 1;
  }

  // ===== 1. 读取配置、TrackInfo、响应矩阵、pedestal 与 t1 =====
  exp_reco::RunContext ctx;
  if (!exp_reco::LoadRunContext(argv[1], argv[2], "DeconvDelayScript_AIinit", ctx)) return 1;
  auto cfg = DeconvCommon::LoadCommonConfig(ctx);
  const double scan_min = cfg.merged.value("delayScanMin", 0.);
  const double scan_max = cfg.merged.value("delayScanMax", 125.);
  const double dt = cfg.electronicsSampleInterval;
  if (!(cfg.waveformScale > 0.) || !(dt > 0.) || scan_max < scan_min || cfg.cuts.fit_point[0] <= 0 ||
      cfg.cuts.fit_point[1] <= 0) {
    std::cerr << "[exp_delay] Invalid configuration.\n";
    return 1;
  }

  auto parser = DeconvCommon::OpenRawParser(ctx);
  if (!parser) return 1;

  const std::string track_path = exp_reco::ResolveTrackPath(ctx.output_dir, cfg.trackFile);
  TFile track_file(track_path.c_str(), "READ");
  auto* track_tree = track_file.Get<TTree>("Tracks");
  if (!track_tree) {
    std::cerr << "[exp_delay] Missing Tracks tree in " << track_path << '\n';
    return 1;
  }

  Eigen::MatrixXd response[kDirections];
  if (!DeconvCommon::LoadResponseMatrices(cfg.matrixFile, dt, cfg.waveformScale, cfg.cuts, response)) return 1;

  const auto deconvs = ctx.GetPlanesByRole(PlaneGeometry::Role::DeConv);
  std::map<int, std::map<int, std::vector<float>>> pedestal;
  if (!DeconvCommon::LoadDeconvPedestals(*parser, deconvs, pedestal)) return 1;

  std::vector<double> event_time_shift;
  if (cfg.useScintillatorT1 && !DeconvCommon::LoadEventTimeShifts(*parser, event_time_shift)) return 1;

  const Long64_t entries =
      cfg.maxEvents > 0 ? std::min<Long64_t>(cfg.maxEvents, track_tree->GetEntries()) : track_tree->GetEntries();
  if (entries <= 0) return 1;

  // ===== 2. 事例循环：累加平均波形 =====
  int event_id = 0;
  track_tree->SetBranchAddress("eventID", &event_id);
  MeanWaveform dir_mean[kDirections];
  MeanWaveform dir_onset_mean[kDirections];
  std::array<std::array<MeanWaveform, kStrips>, kDirections> strip_mean;

  const double onset_max_amp = cfg.cuts.clusterMaxMaxAmp > 0 ? static_cast<double>(cfg.cuts.clusterMaxMaxAmp) : 1500.;
  for (Long64_t i_evt = 0; i_evt < entries; ++i_evt) {
    track_tree->GetEntry(i_evt);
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
      const auto ped_it = pedestal.find(det->id);
      if (ped_it == pedestal.end()) continue;
      for (const auto& raw : raw_it->second) {
        if (raw.type < 0 || raw.type >= kDirections || raw.stripID < 1 || raw.stripID > kStrips ||
            raw.adc.size() < static_cast<size_t>(cfg.cuts.fit_point[raw.type])) {
          continue;
        }
        if (det->bad_mask && det->bad_mask->IsBad(raw.type, raw.stripID)) continue;
        const auto ped_type = ped_it->second.find(raw.type);
        if (ped_type == ped_it->second.end()) continue;
        const auto& ped_rms = ped_type->second;
        const double noise = raw.stripID <= static_cast<int>(ped_rms.size()) ? 5. * ped_rms[raw.stripID - 1] : 0.;
        const auto wf = event_shift == 0. ? std::vector<double>(raw.adc.begin(), raw.adc.end())
                                          : AnalysisUtils::DelaySignal(raw.adc, event_shift / dt);
        StripHitDeconv feat{};
        if (!AnalyzeWaveformFeatures(wf, noise, 0., &feat, dt, nullptr, cfg.cuts.maxFwhmSamples,
                                     cfg.cuts.maxRiseSamples)) {
          continue;
        }
        strip_mean[raw.type][raw.stripID - 1].Add(wf);
        dir_mean[raw.type].Add(wf);
        if (feat.amp > 300. && feat.amp < onset_max_amp) dir_onset_mean[raw.type].Add(wf);
      }
    }
  }

  // ===== 3. 前沿起跳拟合标定 X/Y 公共延迟 =====
  std::array<double, kDirections> dir_delay{};
  for (int type = 0; type < kDirections; ++type) {
    const int fit_pts = cfg.cuts.fit_point[type];
    std::vector<double> sim_sum(fit_pts, 0.);
    for (int k = 0; k < fit_pts && k < response[type].rows(); ++k) {
      for (int t = 0; t < response[type].cols(); ++t) sim_sum[k] += response[type](k, t);
    }
    const auto exp_wf = (dir_onset_mean[type].count >= 50) ? dir_onset_mean[type].Mean() : dir_mean[type].Mean();
    double t0_sim = 0., t0_exp = 0.;
    if (!FitOnsetT0(sim_sum, dt, false, t0_sim) || !FitOnsetT0(exp_wf, dt, true, t0_exp)) {
      std::cerr << "[exp_delay] " << (type == 0 ? "X" : "Y") << " onset-poly23 fit failed.\n";
      return 1;
    }
    dir_delay[type] = std::clamp(t0_exp - t0_sim, scan_min, scan_max);
    std::cout << "[exp_delay] " << (type == 0 ? "X" : "Y") << " onset-poly23 (N=" << dir_onset_mean[type].count
              << "): t0_exp=" << t0_exp << " ns, t0_sim=" << t0_sim << " ns -> delay=" << dir_delay[type] << " ns\n";
  }

  // ===== 4. 写出 DeconvDelay_t0.root =====
  const std::string out_path = exp_reco::ResolveOutputPath(ctx.output_dir, cfg.delayMapFile);
  TFile out_file(out_path.c_str(), "RECREATE");
  if (out_file.IsZombie()) return 1;
  TNamed("timingMethod", "direction-only onset-poly23 delay").Write();
  TParameter<Long64_t>("inputTrackEntries", entries).Write();
  const size_t n_samples = std::max(dir_mean[0].sum.size(), dir_mean[1].sum.size());
  if (n_samples == 0) return 1;

  int direction = 0, wf_count = 0;
  double delay = 0., search_min = scan_min, search_max = scan_max;
  TTree delay_tree("directionDelay", "Direction mean-waveform delay");
  delay_tree.Branch("type", &direction);
  delay_tree.Branch("delay", &delay);
  delay_tree.Branch("searchMin", &search_min);
  delay_tree.Branch("searchMax", &search_max);
  delay_tree.Branch("waveformCount", &wf_count);

  for (int type = 0; type < kDirections; ++type) {
    const char name = type == 0 ? 'X' : 'Y';
    const auto mean = dir_mean[type].Mean();
    TGraph g_mean(static_cast<int>(mean.size()));
    g_mean.SetName(Form("meanWaveform%c", name));
    g_mean.SetTitle(Form("%c direction mean waveform;time [ns];mean ADC", name));
    for (size_t k = 0; k < mean.size(); ++k) g_mean.SetPoint(static_cast<int>(k), k * dt, mean[k]);

    TH2D h2_strip(Form("meanWaveformStrip%c", name), Form("%c strip mean waveforms;strip ID;time [ns];mean ADC", name),
                  kStrips, 0.5, kStrips + 0.5, static_cast<int>(n_samples), -0.5 * dt,
                  (static_cast<double>(n_samples) - 0.5) * dt);
    TH1D h_dist(Form("delayDistribution%c", name), Form("%c strip delay;delay [ns];strips", name),
                std::max(1, static_cast<int>(std::ceil(scan_max - scan_min))), scan_min, scan_max);
    TH1D h_map(Form("delayMap%c", name), Form("%c delay map;strip ID;delay [ns]", name), kStrips, 0.5, kStrips + 0.5);
    TH1D h_cnt(Form("waveformCount%c", name), Form("%c delay calibration count;strip ID;waveforms", name), kStrips, 0.5,
               kStrips + 0.5);
    for (int i_s = 0; i_s < kStrips; ++i_s) {
      const auto swf = strip_mean[type][i_s].Mean();
      for (size_t k = 0; k < swf.size(); ++k) h2_strip.SetBinContent(i_s + 1, static_cast<int>(k) + 1, swf[k]);
      h_dist.Fill(dir_delay[type]);
      h_map.SetBinContent(i_s + 1, dir_delay[type]);
      h_cnt.SetBinContent(i_s + 1, strip_mean[type][i_s].count);
    }
    g_mean.Write();
    h2_strip.Write();
    h_dist.Write();
    h_map.Write();
    h_cnt.Write();

    direction = type;
    delay = dir_delay[type];
    wf_count = dir_mean[type].count;
    delay_tree.Fill();
  }
  delay_tree.Write();
  delay_tree.SetDirectory(nullptr);
  TNamed("timeUnit", "ns").Write();
  TNamed("waveformUnit", "ADC").Write();
  out_file.Close();
  std::cout << "[exp_delay] Output: " << out_path << '\n';
  return 0;
}
