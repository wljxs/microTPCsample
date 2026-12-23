#include "Algorithm/AnalysisUtils.h"
#include "Event/DetectorFrame.h"
#include "TTree.h"

#include <TFile.h>
#include <TH1D.h>
#include <TVirtualFFT.h>

#include "Algorithm/RootMatrixUtils.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <ostream>
#include <unordered_map>

using namespace std;


namespace AnalysisUtils {

Track FitTrack(const vector<TVector3> &hits) {
  Track t{};
  size_t n = hits.size();
  if (n < 2)
    return t;

  double sum_x = 0, sum_y = 0, sum_z = 0;
  for (auto &p : hits) {
    sum_x += p.X();
    sum_y += p.Y();
    sum_z += p.Z();
  }
  double mean_x = sum_x / n, mean_y = sum_y / n, mean_z = sum_z / n;

  double szz = 0, szx = 0, szy = 0;
  for (auto &p : hits) {
    double dz = p.Z() - mean_z;
    szz += dz * dz;
    szx += dz * (p.X() - mean_x);
    szy += dz * (p.Y() - mean_y);
  }

  if (szz == 0.0) {
    std::cerr << "[AnalysisUtils] FitTrack: all hits have the same z coordinate, cannot fit." << std::endl;
    return t;
  }
  t.kx = szx / szz;
  t.ky = szy / szz;
  t.bx = mean_x - t.kx * mean_z;
  t.by = mean_y - t.ky * mean_z;

  double chi2 = 0;
  for (auto &p : hits) {
    double dx = p.X() - (t.kx * p.Z() + t.bx);
    double dy = p.Y() - (t.ky * p.Z() + t.by);
    chi2 += dx * dx + dy * dy;
  }
  t.chi2 = chi2 / (2 * n - 4);
  return t;
}

ClusterTrack FitClusterTrack(const ClusterResidual& cluster,
                             const TMatrixD& covariance,
                             const TVectorD& positionBias,
                             double referenceZ) {
  ClusterTrack result;
  if (cluster.n_tier <= 0 ||
      cluster.z_vec.size() != static_cast<size_t>(cluster.n_tier) ||
      cluster.position.size() != static_cast<size_t>(cluster.n_tier) ||
      covariance.GetNrows() != cluster.n_tier ||
      covariance.GetNcols() != cluster.n_tier ||
      positionBias.GetNrows() != cluster.n_tier) return result;

  std::vector<int> tiers;
  for (int tier = 0; tier < cluster.n_tier; ++tier)
    if (std::isfinite(cluster.position[tier])) tiers.push_back(tier);
  result.nLayers = tiers.size();
  if (result.nLayers < 2) return result;

  TVectorD z(result.nLayers), position(result.nLayers);
  TMatrixD selectedCovariance(result.nLayers, result.nLayers);
  for (int i = 0; i < result.nLayers; ++i) {
    z[i] = cluster.z_vec[tiers[i]];
    position[i] = cluster.position[tiers[i]] - positionBias[tiers[i]];
    for (int j = 0; j < result.nLayers; ++j)
      selectedCovariance(i, j) = covariance(tiers[i], tiers[j]);
  }
  if (!AnalysisUtils::IsFinite(selectedCovariance)) return result;
  TDecompChol covarianceDecomposition(selectedCovariance);
  if (!covarianceDecomposition.Decompose()) return result;

  TMatrixD design(result.nLayers, 2);
  for (int i = 0; i < result.nLayers; ++i) {
    design(i, 0) = 1.;
    design(i, 1) = z[i];
  }
  TMatrixD weightedDesign(design);
  TVectorD weightedPosition(position);
  if (!covarianceDecomposition.MultiSolve(weightedDesign) ||
      !covarianceDecomposition.Solve(weightedPosition)) return result;
  const TMatrixD transpose(TMatrixD::kTransposed, design);
  const TMatrixD normal = transpose * weightedDesign;
  TDecompChol normalDecomposition(normal);
  TVectorD beta = transpose * weightedPosition;
  if (!normalDecomposition.Solve(beta)) return result;
  const TVectorD residual = position - design * beta;
  TVectorD weightedResidual(residual);
  if (!covarianceDecomposition.Solve(weightedResidual)) return result;
  result.b = beta[0];
  result.k = beta[1];
  result.chi2 = residual * weightedResidual;
  result.ndf = result.nLayers - 2;
  if (result.ndf > 0) result.chi2_re = result.chi2 / result.ndf;
  result.microTPCposition = result.b + result.k * referenceZ;
  result.isValid = AnalysisUtils::IsFinite(beta) && std::isfinite(result.chi2);
  return result;
}

double InterpolateSignal(const std::vector<double>& time,
                         const std::vector<double>& signal,
                         double sampleTime) {
  if (time.empty() || time.size() != signal.size() ||
      sampleTime < time.front() || sampleTime > time.back()) return 0.;
  const auto upper = std::lower_bound(time.begin(), time.end(), sampleTime);
  if (upper == time.begin()) return signal.front();
  if (upper == time.end()) return signal.back();
  const size_t right = upper - time.begin();
  if (*upper == sampleTime) return signal[right];
  const size_t left = right - 1;
  const double fraction = (sampleTime - time[left]) /
                          (time[right] - time[left]);
  return signal[left] + fraction * (signal[right] - signal[left]);
}

std::pair<double, double> GetRange(const std::vector<double> &v) {
  if (v.size() < 3)
    return std::make_pair(0.0, 1.0);
  const double k = 5;

  // -----------------------------
  // 1st pass: raw mean / sigma
  // -----------------------------
  double sum1 = 0, sq1 = 0;
  for (double x : v)
    sum1 += x;
  double mean1 = sum1 / v.size();

  for (double x : v)
    sq1 += (x - mean1) * (x - mean1);
  double sigma1 = std::sqrt(sq1 / v.size());

  double low1 = mean1 - k * sigma1;
  double high1 = mean1 + k * sigma1;

  double sum2 = 0, sq2 = 0;
  int n2 = 0;

  for (double x : v) {
    if (x >= low1 && x <= high1) {
      sum2 += x;
      n2++;
    }
  }

  double mean2 = (n2 > 0) ? sum2 / n2 : mean1;
  if (n2 == 0) return std::make_pair(mean1, mean1);

  for (double x : v) {
    if (x >= low1 && x <= high1)
      sq2 += (x - mean2) * (x - mean2);
  }

  double sigma2 = std::sqrt(sq2 / n2);

  return std::make_pair(mean2 - k * sigma2, mean2 + k * sigma2);
}

void FFTAnalyzer(Cluster &cluster, Event &evt, int det_id) {

  // ========= 静态累积对象 =========
  static TH1D *h_spectrum = nullptr;
  static int n_accumulated = 0;
  constexpr int n_samples = 26;

  // ---------- 1. 初始化直方图（只做一次） ----------
  if (!h_spectrum) {
    const double dt = 25;                      // ns
    const double df = 1.0 / (n_samples * dt);  // GHz
    const int n_freq = n_samples / 2 + 1;

    h_spectrum =
        new TH1D("h_spectrum", "Accumulated Power Spectrum;Frequency;Power",
                 n_freq, 0, n_freq * df);
  }

  for (int strip_index : cluster.stripHitIndices) {
    StripHit hit = evt.detectorFramesMap[det_id]->GetStripHit(strip_index);
    auto raw_data = evt.detectorFramesMap[det_id]->GetRawFromStrip(hit);
    const auto &waveform = raw_data->adc;

    if (waveform.size() < static_cast<size_t>(n_samples)) continue;

    std::vector<double> time_signal(n_samples);
    for (int i = 0; i < n_samples; ++i)
      time_signal[i] = static_cast<double>(waveform[i]);

    int n_fft = n_samples;
    TVirtualFFT *fft = TVirtualFFT::FFT(1, &n_fft, "R2C M K");
    fft->SetPoints(time_signal.data());
    fft->Transform();

    const int n_freq = n_samples / 2 + 1;

    // ---------- 3. 累积功率谱 ----------
    double re = 0.0, im = 0.0;
    for (int k = 0; k < n_freq; ++k) {
      fft->GetPointComplex(k, re, im);

      double power = re * re + im * im;

      // 单边谱修正
      if (k != 0 && k != n_samples / 2)
        power *= 2.0;

      power *= 1. / ((n_samples * n_samples));

      h_spectrum->AddBinContent(k + 1, power);
    }

    delete fft;
    ++n_accumulated;
  }

  // ---------- 2. FFT ----------

  if (n_accumulated % 10000 == 0) {
    h_spectrum->Scale(1.0 / n_accumulated);

    TFile f_out("spectrum.root", "RECREATE");
    h_spectrum->Write();
    f_out.Close();

    std::cout << "[Mode1] Power spectrum written, N = " << n_accumulated
              << std::endl;
  }
}

double CalculateMean(const std::vector<double> &values) {
  if (values.empty())
    return 0.0;

  double sum = 0.0;
  for (double val : values) {
    sum += val;
  }
  return sum / values.size();
}

double CalculateRMS(const std::vector<double> &values) {
  if (values.empty())
    return 0.0;

  double mean = CalculateMean(values);
  double sum_sq = 0.0;
  for (double val : values) {
    sum_sq += (val - mean) * (val - mean);
  }
  return std::sqrt(sum_sq / values.size());
}

TMatrixD DeconvBaseMatrix(std::vector<double> sigzero_sample,int n_sig_track_sample, int n_tier) {
    if (sigzero_sample.empty()) {
      std::cerr << "[AnalysisUtils] sigzero_sample is empty." << std::endl;
      return {};
    }
    if (n_tier <= 0) {
      std::cerr << "[AnalysisUtils] invalid n_tier for deconvolution base matrix."
                << std::endl;
      return {};
    }

  int n_sample_signal = sigzero_sample.size();
  TMatrixD A(n_sig_track_sample, n_tier);
  A.Zero();

  for (int i = 0; i < n_tier; i++) {
    for (int k = i; k < n_sig_track_sample; ++k) {
      // Use zero-based template index to avoid shifting the response.
      const int idx = k - i;
      if (idx >= n_sample_signal) {
        break;
      }
      A(k, i) = sigzero_sample.at(idx);
    }
  }
  return A;
}

TMatrixD DeconvBaseMatrix(std::vector<std::vector<double>> sigzero_samples,int n_sig_track_sample){
  if(sigzero_samples.empty()){
      std::cerr << "[AnalysisUtils] sigzero_samples is empty." << std::endl;
      return {};
  }
  int n_tier = sigzero_samples.size();
  std::cout << "DeconvBaseMatrix has " << n_sig_track_sample << " raw " << n_tier << " column" <<std::endl;
  TMatrixD A(n_sig_track_sample,n_tier);
  A.Zero();

  for(int i=0;i<n_sig_track_sample;i++){
    for(int j=0;j<n_tier;j++){
      A(i,j) = sigzero_samples[j][i];
    }
  }
  return A;
}

std::pair<std::vector<double>, double> SolveNNLSLawHanson(
    std::vector<double> b_vec, const TMatrixD &A)
{
  TVectorD b = TVectorD(b_vec.size(), b_vec.data());
  TVectorD x;
  double rnorm;
  const int m = static_cast<int>(A.GetNrows());
  const int n = static_cast<int>(A.GetNcols());
  if (n == 0) {
    x.ResizeTo(0);
    rnorm = std::sqrt((b).Norm2Sqr());
    return {{}, rnorm};
  }

  const double tol = 1e-12;
  x.ResizeTo(n);
  x.Zero();

  std::vector<int> passive;
  std::vector<int> active;
  active.reserve(n);
  for (int i = 0; i < n; ++i) {
    active.push_back(i);
  }

  auto remove_index = [](std::vector<int> &v, int idx) {
    v.erase(std::remove(v.begin(), v.end(), idx), v.end());
  };

  TVectorD w = TMatrixD(TMatrixD::kTransposed, A) * (b - A * x);
  while (true) {
    int t = -1;
    double wmax = tol;
    for (int idx : active) {
      if (w(idx) > wmax) {
        wmax = w(idx);
        t = idx;
      }
    }
    if (t < 0) {
      break;
    }

    remove_index(active, t);
    passive.push_back(t);

    while (true) {
      if (passive.empty()) {
        break;
      }

      TMatrixD A_p(m, static_cast<int>(passive.size()));
      for (size_t k = 0; k < passive.size(); ++k) {
        for (int row = 0; row < m; ++row) A_p(row, k) = A(row, passive[k]);
      }

      Bool_t solved = false;
      TDecompSVD decomposition(A_p);
      TVectorD z = decomposition.Solve(b, solved);
      if (!solved) return {{}, std::numeric_limits<double>::quiet_NaN()};
      TVectorD x_new = TVectorD(n);
      for (size_t k = 0; k < passive.size(); ++k) {
        x_new(passive[k]) = z(static_cast<int>(k));
      }

      bool all_positive = true;
      for (size_t k = 0; k < passive.size(); ++k) {
        if (x_new(passive[k]) <= 0.0) {
          all_positive = false;
          break;
        }
      }

      if (all_positive) {
        x = x_new;
        break;
      }

      double alpha = 1.0;
      for (size_t k = 0; k < passive.size(); ++k) {
        const int idx = passive[k];
        if (x_new(idx) <= 0.0) {
          const double denom = x(idx) - x_new(idx);
          if (denom > 0.0) {
            alpha = std::min(alpha, x(idx) / denom);
          }
        }
      }

      x = x + alpha * (x_new - x);

      std::vector<int> to_move;
      for (int idx : passive) {
        if (x(idx) <= tol) {
          x(idx) = 0.0;
          to_move.push_back(idx);
        }
      }
      for (int idx : to_move) {
        remove_index(passive, idx);
        active.push_back(idx);
      }
    }

    w = TMatrixD(TMatrixD::kTransposed, A) * (b - A * x);
  }

  rnorm = std::sqrt(((b - A * x)).Norm2Sqr());

  std::vector<double> x_vec(x.GetMatrixArray(), x.GetMatrixArray() + x.GetNrows()); 
  return {x_vec, rnorm};
}

std::pair<std::vector<double>, double> SolveNNLSTikhonov(
    std::vector<double> b_vec, const TMatrixD &A, double lambda)
{
  const int m = static_cast<int>(A.GetNrows());  // 采样点数
  const int n = static_cast<int>(A.GetNcols());  // tier 数
  if (n <= 1 || lambda <= 0.0) {
    // 退化: tier 数不足或正则化为零 → 直接调用原始 NNLS
    return SolveNNLSLawHanson(std::move(b_vec), A);
  }

  // ---- 构造一阶差分矩阵 L : (n-1) × n ----
  // L = [ -1  1  0 ...  0 ]
  //     [  0 -1  1 ...  0 ]
  //     [  .............. ]
  //     [  0 ...  0 -1  1 ]
  TMatrixD L(n - 1, n);
  L.Zero();
  for (int i = 0; i < n - 1; ++i) {
    L(i, i)     = -1.0;
    L(i, i + 1) =  1.0;
  }

  const double sqrt_lambda = std::sqrt(lambda);

  // ---- 构造增广矩阵 A_aug = [A; sqrt(lambda) * L] ----
  TMatrixD A_aug(m + n - 1, n);
  A_aug.SetSub(0, 0, A);
  A_aug.SetSub(m, 0, sqrt_lambda * L);

  // ---- 构造增广向量 b_aug = [b; 0] ----
  std::vector<double> b_aug(m + n - 1, 0.0);
  std::copy(b_vec.begin(), b_vec.end(), b_aug.begin());

  return SolveNNLSLawHanson(std::move(b_aug), A_aug);
}

std::pair<std::vector<double>, double> SolveNNLSLasso(
    std::vector<double> b_vec, const TMatrixD &A, double lambda)
{
  const int m = static_cast<int>(A.GetNrows());
  const int n = static_cast<int>(A.GetNcols());
  if (n == 0) {
    double rnorm = std::sqrt((TVectorD(b_vec.size(), b_vec.data())).Norm2Sqr());
    return {{}, rnorm};
  }
  if (lambda <= 0.0) {
    return SolveNNLSLawHanson(std::move(b_vec), A);
  }

  TVectorD b = TVectorD(b_vec.size(), b_vec.data());
  const double tol = 1e-12;
  const double lambda_half = lambda / 2.0;  // KKT 条件中 λ/2

  TVectorD x = TVectorD(n);

  std::vector<int> passive;
  std::vector<int> active;
  active.reserve(n);
  for (int i = 0; i < n; ++i) {
    active.push_back(i);
  }

  auto remove_index = [](std::vector<int> &v, int idx) {
    v.erase(std::remove(v.begin(), v.end(), idx), v.end());
  };

  // 对偶变量 w = A^T(b - Ax)，但判断时用 w_j - λ/2 > tol
  TVectorD w = TMatrixD(TMatrixD::kTransposed, A) * (b - A * x);

  while (true) {
    int t = -1;
    double wmax = tol;
    for (int idx : active) {
      if (w(idx) - lambda_half > wmax) {
        wmax = w(idx) - lambda_half;
        t = idx;
      }
    }
    if (t < 0) {
      break;  // 最优解
    }

    remove_index(active, t);
    passive.push_back(t);

    while (true) {
      if (passive.empty()) {
        break;
      }

      const int np = static_cast<int>(passive.size());
      TMatrixD A_p(m, np);
      for (int k = 0; k < np; ++k) {
        for (int row = 0; row < m; ++row) A_p(row, k) = A(row, passive[k]);
      }

      // 求解 A_P^T A_P z = A_P^T b - (λ/2)·1_P
      TVectorD rhs = TMatrixD(TMatrixD::kTransposed, A_p) * b;
      rhs -= lambda_half;
      TMatrixD AtA = TMatrixD(TMatrixD::kTransposed, A_p) * A_p;
      Bool_t solved = false;
      TDecompSVD decomposition(AtA);
      TVectorD z = decomposition.Solve(rhs, solved);
      if (!solved) return {{}, std::numeric_limits<double>::quiet_NaN()};

      TVectorD x_new = TVectorD(n);
      for (int k = 0; k < np; ++k) {
        x_new(passive[k]) = z(k);
      }

      bool all_positive = true;
      for (int k = 0; k < np; ++k) {
        if (x_new(passive[k]) <= 0.0) {
          all_positive = false;
          break;
        }
      }

      if (all_positive) {
        x = x_new;
        break;
      }

      // 计算 α，使 x + α*(x_new - x) 刚好碰到非负边界
      double alpha = 1.0;
      for (int k = 0; k < np; ++k) {
        const int idx = passive[k];
        if (x_new(idx) <= 0.0) {
          const double denom = x(idx) - x_new(idx);
          if (denom > 0.0) {
            alpha = std::min(alpha, x(idx) / denom);
          }
        }
      }

      x = x + alpha * (x_new - x);

      std::vector<int> to_move;
      for (int idx : passive) {
        if (x(idx) <= tol) {
          x(idx) = 0.0;
          to_move.push_back(idx);
        }
      }
      for (int idx : to_move) {
        remove_index(passive, idx);
        active.push_back(idx);
      }
    }

    w = TMatrixD(TMatrixD::kTransposed, A) * (b - A * x);
  }

  double rnorm = std::sqrt(((b - A * x)).Norm2Sqr());

  std::vector<double> x_vec(x.GetMatrixArray(), x.GetMatrixArray() + x.GetNrows());
  return {x_vec, rnorm};
}

TV2DResult SolveNNLSTV2D(
    const std::vector<int>& stripIDs,
    const std::vector<std::vector<double>>& waveforms,
    const TMatrixD& response,
    double lambdaStrip,
    double lambdaTier) {
  TV2DResult result;
  const int nStrip = static_cast<int>(stripIDs.size());
  const int nSample = static_cast<int>(response.GetNrows());
  const int nTier = static_cast<int>(response.GetNcols());
  result.charge.assign(nStrip, std::vector<double>(nTier, 0.0));

  // 1. 检查维度和数值。错误时返回converged=false，不在内部静默回退。
  if (nStrip == 0) {
    result.converged = true;
    return result;
  }
  if (waveforms.size() != stripIDs.size() || nSample == 0 || nTier == 0 ||
      lambdaStrip < 0.0 || lambdaTier < 0.0 ||
      !std::isfinite(lambdaStrip) || !std::isfinite(lambdaTier) ||
      !AnalysisUtils::IsFinite(response)) {
    return result;
  }
  for (const auto& waveform : waveforms) {
    if (static_cast<int>(waveform.size()) != nSample ||
        !std::all_of(waveform.begin(), waveform.end(),
                     [](double value) { return std::isfinite(value); })) {
      return result;
    }
  }

  // 2. 建立条方向的TV边。只有真实相邻的strip ID才连接。
  std::unordered_map<int, int> rowByStrip;
  rowByStrip.reserve(stripIDs.size());
  for (int row = 0; row < nStrip; ++row) {
    if (!rowByStrip.emplace(stripIDs[row], row).second) return result;
  }
  std::vector<std::pair<int, int>> stripEdges;
  for (int row = 0; row < nStrip; ++row) {
    const auto next = rowByStrip.find(stripIDs[row] + 1);
    if (next != rowByStrip.end()) stripEdges.emplace_back(row, next->second);
  }

  // 3. 逐条NNLS作为初值；lambda=0时它同时就是精确返回结果。
  TMatrixD data(nStrip, nSample);
  TMatrixD charge = TMatrixD(nStrip, nTier);
  for (int row = 0; row < nStrip; ++row) {
    for (int sample = 0; sample < nSample; ++sample) {
      data(row, sample) = waveforms[row][sample];
    }
    auto [initial, residual] =
        SolveNNLSLawHanson(waveforms[row], response);
    if (static_cast<int>(initial.size()) != nTier ||
        !std::isfinite(residual)) {
      return result;
    }
    for (int tier = 0; tier < nTier; ++tier) {
      if (!std::isfinite(initial[tier]) || initial[tier] < -1e-9) return result;
      charge(row, tier) = std::max(0.0, initial[tier]);
    }
  }

  // 统一计算数据残差、两个TV项和完整目标函数，便于输出诊断。
  auto calculateObjectiveParts = [&](const TMatrixD& q) {
    const TMatrixD difference = q * TMatrixD(TMatrixD::kTransposed, response) - data;
    double stripTV = 0.0;
    for (const auto& edge : stripEdges) {
      for (int tier = 0; tier < nTier; ++tier)
        stripTV += std::abs(q(edge.second, tier) - q(edge.first, tier));
    }
    double tierTV = 0.0;
    for (int row = 0; row < nStrip; ++row) {
      for (int tier = 0; tier + 1 < nTier; ++tier) {
        tierTV += std::abs(q(row, tier + 1) - q(row, tier));
      }
    }
    const double residual2 = difference.E2Norm();
    return std::array<double, 4>{
        residual2, stripTV, tierTV,
        0.5 * residual2 +
            lambdaStrip * stripTV + lambdaTier * tierTV};
  };

  if (lambdaStrip == 0.0 && lambdaTier == 0.0) {
    result.converged = true;
  } else {
    // 4. PDHG对偶变量：波形残差、条差分、层差分。
    TMatrixD dualData = TMatrixD(nStrip, nSample);
    TMatrixD dualTier =
        TMatrixD(nStrip, std::max(0, nTier - 1));
    TMatrixD dualStrip =
        TMatrixD(static_cast<int>(stripEdges.size()), nTier);
    dualData = charge * TMatrixD(TMatrixD::kTransposed, response) - data;
    for (int edge = 0; edge < static_cast<int>(stripEdges.size()); ++edge) {
      for (int tier = 0; tier < nTier; ++tier) {
        const double difference = charge(stripEdges[edge].second, tier) -
                                  charge(stripEdges[edge].first, tier);
        dualStrip(edge, tier) =
            difference > 0.0 ? 1.0 : difference < 0.0 ? -1.0 : 0.0;
      }
    }
    for (int row = 0; row < nStrip; ++row) {
      for (int tier = 0; tier + 1 < nTier; ++tier) {
        const double difference = charge(row, tier + 1) - charge(row, tier);
        dualTier(row, tier) =
            difference > 0.0 ? 1.0
            : difference < 0.0 ? -1.0 : 0.0;
      }
    }
    TMatrixD extrapolated = charge;
    int stableChecks = 0;

    // 5. 对角预条件：不同算子各用自己的步长，避免波形矩阵限制TV更新。
    // 0.99安全因子保证预条件后的PDHG算子范数小于1。
    TVectorD dataStep(nSample);
    for (int sample = 0; sample < nSample; ++sample) {
      double rowSum = 0.;
      for (int tier = 0; tier < nTier; ++tier) rowSum += std::abs(response(sample, tier));
      dataStep(sample) = 0.99 / std::max(1e-12, rowSum);
    }
    std::vector<int> stripDegree(nStrip, 0);
    for (const auto& edge : stripEdges) {
      ++stripDegree[edge.first];
      ++stripDegree[edge.second];
    }
    TMatrixD primalStep(nStrip, nTier);
    for (int row = 0; row < nStrip; ++row) {
      for (int tier = 0; tier < nTier; ++tier) {
        const int tierDegree =
            (tier > 0 ? 1 : 0) + (tier + 1 < nTier ? 1 : 0);
        double columnSum = lambdaStrip * stripDegree[row] + lambdaTier * tierDegree;
        for (int sample = 0; sample < nSample; ++sample)
          columnSum += std::abs(response(sample, tier));
        primalStep(row, tier) = 0.99 / std::max(1e-12, columnSum);
      }
    }
    constexpr double kDifferenceStep = 0.99 / 2.0;
    constexpr int kMaxIterations = 3000;
    constexpr double kTolerance = 1e-6;
    for (int iteration = 1; iteration <= kMaxIterations; ++iteration) {
      const TMatrixD dataDifference =
          extrapolated * TMatrixD(TMatrixD::kTransposed, response) - data;
      for (int row = 0; row < nStrip; ++row) {
        for (int sample = 0; sample < nSample; ++sample) {
          dualData(row, sample) =
              (dualData(row, sample) +
               dataStep(sample) * dataDifference(row, sample)) /
              (1.0 + dataStep(sample));
        }
      }

      for (int edge = 0; edge < static_cast<int>(stripEdges.size()); ++edge) {
        for (int tier = 0; tier < nTier; ++tier) {
          dualStrip(edge, tier) += kDifferenceStep *
              (extrapolated(stripEdges[edge].second, tier) -
               extrapolated(stripEdges[edge].first, tier));
          const double limit = lambdaStrip > 0.0 ? 1.0 : 0.0;
          dualStrip(edge, tier) = std::clamp(dualStrip(edge, tier), -limit, limit);
        }
      }
      for (int row = 0; row < nStrip; ++row) {
        for (int tier = 0; tier + 1 < nTier; ++tier) {
          dualTier(row, tier) += kDifferenceStep *
              (extrapolated(row, tier + 1) - extrapolated(row, tier));
          dualTier(row, tier) =
              std::max(lambdaTier > 0.0 ? -1.0 : 0.0,
                       std::min(lambdaTier > 0.0 ? 1.0 : 0.0,
                                dualTier(row, tier)));
        }
      }

      TMatrixD gradient = dualData * response;
      for (int edge = 0; edge < static_cast<int>(stripEdges.size()); ++edge) {
        for (int tier = 0; tier < nTier; ++tier) {
          gradient(stripEdges[edge].first, tier) -= lambdaStrip * dualStrip(edge, tier);
          gradient(stripEdges[edge].second, tier) += lambdaStrip * dualStrip(edge, tier);
        }
      }
      for (int row = 0; row < nStrip; ++row) {
        for (int tier = 0; tier + 1 < nTier; ++tier) {
          gradient(row, tier) -= lambdaTier * dualTier(row, tier);
          gradient(row, tier + 1) += lambdaTier * dualTier(row, tier);
        }
      }

      const TMatrixD previous = charge;
      for (int row = 0; row < nStrip; ++row)
        for (int tier = 0; tier < nTier; ++tier)
          charge(row, tier) = std::max(0., charge(row, tier) -
                                           primalStep(row, tier) * gradient(row, tier));
      extrapolated = 2.0 * charge - previous;
      result.iterations = iteration;
      result.relativeChange =
          std::sqrt((charge - previous).E2Norm()) / std::max(1.0, std::sqrt(previous.E2Norm()));

      if (iteration % 10 == 0) {
        if (result.relativeChange < kTolerance) {
          ++stableChecks;
          if (stableChecks == 3) {
            result.converged = true;
            break;
          }
        } else {
          stableChecks = 0;
        }
      }
    }
  }

  // 6. 将矩阵结果转回简单vector，并集中填写诊断量。
  const auto values = calculateObjectiveParts(charge);
  result.residual = std::sqrt(values[0]);
  result.tvStrip = values[1];
  result.tvTier = values[2];
  result.objective = values[3];
  if (!AnalysisUtils::IsFinite(charge)) {
    result.converged = false;
    return result;
  }
  for (int row = 0; row < nStrip; ++row) {
    for (int tier = 0; tier < nTier; ++tier) {
      result.charge[row][tier] = charge(row, tier);
    }
  }
  return result;
}

TV2DDebiasResult DebiasTV2D(
    const std::vector<std::vector<double>>& waveforms,
    const TMatrixD& response,
    const std::vector<std::vector<double>>& tvCharge,
    double noiseRms,
    double supportNSigma) {
  TV2DDebiasResult result;
  const int nTier = response.GetNcols();
  if (waveforms.empty() || waveforms.size() != tvCharge.size() ||
      response.GetNrows() <= 0 || nTier <= 0 || noiseRms < 0.0 ||
      supportNSigma < 0.0 || !std::isfinite(noiseRms) ||
      !std::isfinite(supportNSigma)) {
    return result;
  }

  // 独立最小二乘协方差给出每个tier的电荷噪声尺度。
  const TMatrixD gram = TMatrixD(TMatrixD::kTransposed, response) * response;
  TDecompSVD decomposition(gram);
  Bool_t solved = false;
  const TMatrixD covariance = decomposition.Invert(solved);
  if (!solved) return result;
  if (!AnalysisUtils::IsFinite(covariance)) return result;
  std::vector<double> sigma(nTier, 0.0);
  for (int tier = 0; tier < nTier; ++tier) {
    sigma[tier] = noiseRms *
        std::sqrt(std::max(0.0, covariance(tier, tier)));
  }

  result.charge.assign(
      waveforms.size(), std::vector<double>(nTier, 0.0));
  std::vector<std::vector<int>> supports(waveforms.size());
  std::vector<bool> tierPresent(nTier, false);
  for (size_t row = 0; row < waveforms.size(); ++row) {
    if (waveforms[row].size() != static_cast<size_t>(response.GetNrows()) ||
        tvCharge[row].size() != static_cast<size_t>(nTier)) {
      result.charge.clear();
      return result;
    }
    for (int tier = 0; tier < nTier; ++tier) {
      const double value = tvCharge[row][tier];
      if (std::isfinite(value) &&
          value > supportNSigma * sigma[tier]) {
        supports[row].push_back(tier);
        tierPresent[tier] = true;
      }
    }
  }

  // 阈值可能偶尔删空一整层。每层至少保留TV响应最大的strip，
  // 避免仅因支持过稀而无法进行五层直线拟合。
  for (int tier = 0; tier < nTier; ++tier) {
    if (tierPresent[tier]) continue;
    size_t bestRow = 0;
    double bestCharge = 0.0;
    for (size_t row = 0; row < tvCharge.size(); ++row) {
      if (std::isfinite(tvCharge[row][tier]) &&
          tvCharge[row][tier] > bestCharge) {
        bestCharge = tvCharge[row][tier];
        bestRow = row;
      }
    }
    if (bestCharge > 0.0) supports[bestRow].push_back(tier);
  }

  double residual2 = 0.0;
  for (size_t row = 0; row < waveforms.size(); ++row) {
    const std::vector<int>& support = supports[row];
    if (support.empty()) {
      const TVectorD waveform(waveforms[row].size(), waveforms[row].data());
      residual2 += (waveform).Norm2Sqr();
      continue;
    }

    TMatrixD supportedResponse(response.GetNrows(), support.size());
    for (size_t index = 0; index < support.size(); ++index) {
      for (int sample = 0; sample < response.GetNrows(); ++sample)
        supportedResponse(sample, index) = response(sample, support[index]);
    }
    auto [supportedCharge, residual] = SolveNNLSLawHanson(
        waveforms[row], supportedResponse);
    if (supportedCharge.size() != support.size() ||
        !std::isfinite(residual)) {
      result.charge.clear();
      return result;
    }
    residual2 += residual * residual;
    for (size_t index = 0; index < support.size(); ++index) {
      const double value = supportedCharge[index];
      if (!std::isfinite(value) || value < -1e-9) {
        result.charge.clear();
        return result;
      }
      result.charge[row][support[index]] = std::max(0.0, value);
    }
  }
  result.residual = std::sqrt(residual2);
  result.success = true;
  return result;
}

TV2DDebiasResult SoftThresholdTV2D(
    const std::vector<std::vector<double>>& waveforms,
    const TMatrixD& response,
    const std::vector<std::vector<double>>& tvCharge,
    double noiseRms,
    double supportNSigma) {
  TV2DDebiasResult result;
  const int nTier = response.GetNcols();
  if (waveforms.empty() || waveforms.size() != tvCharge.size() ||
      response.GetNrows() <= 0 || nTier <= 0 || noiseRms < 0.0 ||
      supportNSigma < 0.0 || !std::isfinite(noiseRms) ||
      !std::isfinite(supportNSigma)) {
    return result;
  }
  const TMatrixD gram = TMatrixD(TMatrixD::kTransposed, response) * response;
  TDecompSVD decomposition(gram);
  Bool_t solved = false;
  const TMatrixD covariance = decomposition.Invert(solved);
  if (!solved) return result;
  if (!AnalysisUtils::IsFinite(covariance)) return result;
  std::vector<double> sigma(nTier, 0.0);
  for (int tier = 0; tier < nTier; ++tier) {
    sigma[tier] = noiseRms *
        std::sqrt(std::max(0.0, covariance(tier, tier)));
  }

  result.charge.assign(waveforms.size(), std::vector<double>(nTier, 0.0));
  double residual2 = 0.0;
  for (size_t row = 0; row < waveforms.size(); ++row) {
    if (waveforms[row].size() != static_cast<size_t>(response.GetNrows()) ||
        tvCharge[row].size() != static_cast<size_t>(nTier)) {
      result.charge.clear();
      return result;
    }
    TVectorD charge(nTier);
    for (int tier = 0; tier < nTier; ++tier) {
      const double value = tvCharge[row][tier];
      if (!std::isfinite(value)) {
        result.charge.clear();
        return result;
      }
      charge(tier) = std::max(0.0, value - supportNSigma * sigma[tier]);
      result.charge[row][tier] = charge(tier);
    }
    const TVectorD waveform(waveforms[row].size(), waveforms[row].data());
    residual2 += ((response * charge - waveform)).Norm2Sqr();
  }
  result.residual = std::sqrt(residual2);
  result.success = true;
  return result;
}


template <typename T> std::vector<double> DelaySignal(const std::vector<T> &signal, double delay_index) {
  std::vector<double> delay_signal(signal.size(), 0.0);

  for (size_t i = 0; i < signal.size(); i++) {
    double idx = static_cast<double>(i) + delay_index;
    double val = 0.0;
      
    InterpLinear(signal, idx, val);

    delay_signal[i] = val;
  }

  return delay_signal;
}


template <typename T> bool InterpLinear(const std::vector<T> &v, double index, double &out) {
  if (v.empty())
    return false;

  const double eps = 1e-12;
  const double max_idx = static_cast<double>(v.size() - 1);

  if (index < 0.0 && index > -eps)
    index = 0.0;

  if (index > max_idx && index < max_idx + eps)
    index = max_idx;

  if (index < 0.0 || index > max_idx)
    return false;

  const size_t i0 = static_cast<size_t>(std::floor(index));

  const size_t i1 = (i0 + 1 >= v.size()) ? i0 : i0 + 1;

  const double frac = index - static_cast<double>(i0);

  out = static_cast<double>(v[i0]) +
        (static_cast<double>(v[i1]) - static_cast<double>(v[i0])) * frac;

  return true;
}

static DelayFitResult FitDelayLeastSquaresImpl(const std::vector<double> &signal,
                                               const std::vector<double> &reference,
                                               double dt,
                                               double search_min,
                                               double search_max,
                                               double step,
                                               bool fit_offset) {
  DelayFitResult best{};
  best.chi2 = std::numeric_limits<double>::infinity();

  if (signal.size() < 3 || reference.size() < 3 || dt <= 0.0) {
    return best;
  }
  if (step <= 0.0) {
    step = dt;
  }
  if (search_min > search_max) {
    std::swap(search_min, search_max);
  }

  const double ref_max_t = (reference.size() - 1) * dt;

  for (double delay = search_min; delay <= search_max; delay += step) {
    double Sx = 0.0, Sy = 0.0, Sxx = 0.0, Sxy = 0.0;
    int n = 0;

    for (size_t i = 0; i < signal.size(); ++i) {
      const double t = static_cast<double>(i) * dt;
      const double tref = t - delay;
      // if (tref < 0.0 || tref > ref_max_t) {
      //   continue;
      // }

      double ref_val = 0.0;
      const double ref_idx = tref / dt;
      if (!InterpLinear(reference, ref_idx, ref_val)) {
        ref_val = 0;
      }

      const double y = signal[i];
      const double x = ref_val;
      Sx += x;
      Sy += y;
      Sxx += x * x;
      Sxy += x * y;
      ++n;
    }

    if (n < 3) {
      continue;
    }

    double a = 0.0;
    double b = 0.0;
    if (fit_offset) {
      const double denom = n * Sxx - Sx * Sx;
      if (std::fabs(denom) > 0.0) {
        a = (n * Sxy - Sx * Sy) / denom;
        b = (Sy - a * Sx) / n;
      } else {
        b = Sy / n;
      }
    } else if (std::fabs(Sxx) > 0.0) {
      a = Sxy / Sxx;
    }
    double chi2 = 0.0;
    double y_mean = Sy / n;
    double sst = 0.0;

    for (size_t i = 0; i < signal.size(); ++i) {
      const double t = static_cast<double>(i) * dt;
      const double tref = t - delay;
      // if (tref < 0.0 || tref > ref_max_t) {
      //   continue;
      // }

      double ref_val = 0.0;
      const double ref_idx = tref / dt;
      if (!InterpLinear(reference, ref_idx, ref_val)) {
        ref_val = 0;
      }

      const double y = signal[i];
      const double y_fit = a * ref_val + b;
      const double resid = y - y_fit;
      chi2 += resid * resid;

      const double dy = y - y_mean;
      sst += dy * dy;
    }
    // std::cout << delay << "," << chi2 << ","<< a << std::endl;
    if (chi2 < best.chi2) {
      best.delay = delay;
      best.scale = a;
      best.offset = b;
      best.chi2 = chi2;
      best.ndf = static_cast<double>(n - (fit_offset ? 2 : 1));
      best.r2 = (sst > 0.0) ? (1.0 - chi2 / sst) : 0.0;
    }
  }
  if (best.scale < 0) {
    std::cerr << "[AnalysisUtils] FitDelayLeastSquares: negative best scale=" << best.scale
              << " delay=" << best.delay << " chi2=" << best.chi2
              << " r2=" << best.r2 << std::endl;
  }
  return best;
}

DelayFitResult FitDelayLeastSquares(const std::vector<double> &signal,
                                    const std::vector<double> &reference,
                                    double dt,
                                    double search_min,
                                    double search_max,
                                    double step) {
  return FitDelayLeastSquaresImpl(signal, reference, dt, search_min, search_max,
                                  step, false);
}

DelayFitResult FitDelayLeastSquaresWithOffset(const std::vector<double> &signal,
                                              const std::vector<double> &reference,
                                              double dt,
                                              double search_min,
                                              double search_max,
                                              double step) {
  return FitDelayLeastSquaresImpl(signal, reference, dt, search_min, search_max,
                                  step, true);
}

DelayFitResult FitDelayLeastSquaresImpl_TGraph(const std::vector<double> &signal,
                                               const TGraph *gRef,
                                               double dt,
                                               double search_min,
                                               double search_max,
                                               double step,
                                               bool fit_offset,
                                               int fit_start,int fit_end) {
  DelayFitResult best{};
  best.chi2 = std::numeric_limits<double>::infinity();

  for (double delay = search_min; delay <= search_max; delay += step) {
    double Sx = 0.0, Sy = 0.0, Sxx = 0.0, Sxy = 0.0;
    int n = 0;

    for (size_t i = fit_start; i < fit_end; ++i) {
      const double t = static_cast<double>(i) * dt;
      const double tref = t - delay;

      double ref_val = 0.0;

      double xmin = gRef->GetX()[0];
      double xmax = gRef->GetX()[gRef->GetN() - 1];
      if (tref < xmin || tref > xmax) {
        ref_val = 0;
      } else {
        ref_val = gRef->Eval(tref);
      }

      const double y = signal[i];
      const double x = ref_val;
      Sx += x;
      Sy += y;
      Sxx += x * x;
      Sxy += x * y;
      ++n;
    }

    if (n < 3) {
      continue;
    }

    double a = 0.0;
    double b = 0.0;
    if (fit_offset) {
      const double denom = n * Sxx - Sx * Sx;
      if (std::fabs(denom) > 0.0) {
        a = (n * Sxy - Sx * Sy) / denom;
        b = (Sy - a * Sx) / n;
      } else {
        b = Sy / n;
      }
    } else if (std::fabs(Sxx) > 0.0) {
      a = Sxy / Sxx;
    }
    double chi2 = 0.0;
    double y_mean = Sy / n;
    double sst = 0.0;

    for (size_t i = fit_start; i < fit_end; ++i) {
      const double t = static_cast<double>(i) * dt;
      const double tref = t - delay;
      // if (tref < 0.0 || tref > ref_max_t) {
      //   continue;
      // }

      double ref_val = 0.0;

      double xmin = gRef->GetX()[0];
      double xmax = gRef->GetX()[gRef->GetN() - 1];
      if (tref < xmin || tref > xmax) {
        ref_val = 0;
      } else {
        ref_val = gRef->Eval(tref);
      }

      const double y = signal[i];
      const double y_fit = a * ref_val + b;
      const double resid = y - y_fit;
      chi2 += resid * resid;

      const double dy = y - y_mean;
      sst += dy * dy;
    }
    // std::cout << delay << "," << chi2 << ","<< a << std::endl;
    if (chi2 < best.chi2) {
      best.delay = delay;
      best.scale = a;
      best.offset = b;
      best.chi2 = chi2;
      best.ndf = static_cast<double>(n - (fit_offset ? 2 : 1));
      best.r2 = (sst > 0.0) ? (1.0 - chi2 / sst) : 0.0;
    }
  }
  if (best.scale < 0) {
    std::cerr << "[AnalysisUtils] FitDelayLeastSquares: negative best scale=" << best.scale
              << " delay=" << best.delay << " chi2=" << best.chi2
              << " r2=" << best.r2 << std::endl;
  }
  return best;
}


double FindT0(const std::vector<double> &adc, TGraph *gTemplate) {
  double bestT0 = 0;
  double bestCorr = -1e30;

  for (double t0 = -100; t0 < 300; t0 += 0.1) {
    double corr = Correlation(adc, gTemplate, t0);

    if (corr > bestCorr) {
      bestCorr = corr;
      bestT0 = t0;
    }
  }

  return bestT0;
}

double Correlation(const std::vector<double> &adc, TGraph *gTemplate, double t0) {
  double sumDT = 0.0;
  double sumD2 = 0.0;
  double sumT2 = 0.0;

  for (size_t i = 0; i < adc.size(); i++) {
    double tData = i * 25.0; // ns

    double D = adc[i];

    double T = gTemplate->Eval(tData - t0);

    sumDT += D * T;
    sumD2 += D * D;
    sumT2 += T * T;
  }

  if (sumD2 <= 0 || sumT2 <= 0)
    return 0;

  return sumDT / std::sqrt(sumD2 * sumT2);
}

// 显式模板实例化，供其他翻译单元（如 DeconvAnalysisScript.cpp）链接
template std::vector<double> DelaySignal<short>(const std::vector<short>&, double);
template std::vector<double> DelaySignal<double>(const std::vector<double>&, double);
template bool InterpLinear<short>(const std::vector<short>&, double, double&);
template bool InterpLinear<double>(const std::vector<double>&, double, double&);

}
