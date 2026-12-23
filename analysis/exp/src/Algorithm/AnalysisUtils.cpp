#include "Algorithm/AnalysisUtils.h"
#include "Event/DetectorFrame.h"
#include "TTree.h"

#include <TFile.h>
#include <TH1D.h>

#include <Eigen/Cholesky>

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
                             const Eigen::MatrixXd& covariance,
                             const Eigen::VectorXd& positionBias,
                             double referenceZ) {
  ClusterTrack result;
  if (cluster.n_tier <= 0 ||
      cluster.z_vec.size() != static_cast<size_t>(cluster.n_tier) ||
      cluster.position.size() != static_cast<size_t>(cluster.n_tier) ||
      covariance.rows() != cluster.n_tier ||
      covariance.cols() != cluster.n_tier ||
      positionBias.size() != cluster.n_tier) return result;

  std::vector<int> tiers;
  for (int tier = 0; tier < cluster.n_tier; ++tier)
    if (std::isfinite(cluster.position[tier])) tiers.push_back(tier);
  result.nLayers = tiers.size();
  if (result.nLayers < 2) return result;

  Eigen::VectorXd z(result.nLayers), position(result.nLayers);
  Eigen::MatrixXd selectedCovariance(result.nLayers, result.nLayers);
  for (int i = 0; i < result.nLayers; ++i) {
    z[i] = cluster.z_vec[tiers[i]];
    position[i] = cluster.position[tiers[i]] - positionBias[tiers[i]];
    for (int j = 0; j < result.nLayers; ++j)
      selectedCovariance(i, j) = covariance(tiers[i], tiers[j]);
  }
  if (!selectedCovariance.allFinite()) return result;
  Eigen::LLT<Eigen::MatrixXd> covarianceDecomposition(selectedCovariance);
  if (covarianceDecomposition.info() != Eigen::Success) return result;

  Eigen::MatrixXd design(result.nLayers, 2);
  design.col(0).setOnes();
  design.col(1) = z;
  const Eigen::Matrix2d normal =
      design.transpose() * covarianceDecomposition.solve(design);
  Eigen::LLT<Eigen::Matrix2d> normalDecomposition(normal);
  if (normalDecomposition.info() != Eigen::Success) return result;

  const Eigen::Vector2d beta = normalDecomposition.solve(
      design.transpose() * covarianceDecomposition.solve(position));
  const Eigen::VectorXd residual = position - design * beta;
  result.b = beta[0];
  result.k = beta[1];
  result.chi2 = residual.dot(covarianceDecomposition.solve(residual));
  result.ndf = result.nLayers - 2;
  if (result.ndf > 0) result.chi2_re = result.chi2 / result.ndf;
  result.microTPCposition = result.b + result.k * referenceZ;
  result.isValid = beta.allFinite() && std::isfinite(result.chi2);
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


Eigen::MatrixXd DeconvBaseMatrix(std::vector<std::vector<double>> sigzero_samples,int n_sig_track_sample){
  if(sigzero_samples.empty()){
      std::cerr << "[AnalysisUtils] sigzero_samples is empty." << std::endl;
      return {};
  }
  int n_tier = sigzero_samples.size();
  std::cout << "DeconvBaseMatrix has " << n_sig_track_sample << " raw " << n_tier << " column" <<std::endl;
  Eigen::MatrixXd A(n_sig_track_sample,n_tier);
  A.setZero();

  for(int i=0;i<n_sig_track_sample;i++){
    for(int j=0;j<n_tier;j++){
      A(i,j) = sigzero_samples[j][i];
    }
  }
  return A;
}

std::pair<std::vector<double>, double> SolveNNLSLawHanson(
    std::vector<double> b_vec, const Eigen::MatrixXd &A)
{
  Eigen::VectorXd b = Eigen::Map<Eigen::VectorXd>(b_vec.data(), b_vec.size());
  Eigen::VectorXd x;
  double rnorm;
  const int m = static_cast<int>(A.rows());
  const int n = static_cast<int>(A.cols());
  if (n == 0) {
    x.resize(0);
    rnorm = b.norm();
    return {{}, rnorm};
  }

  const double tol = 1e-12;
  x = Eigen::VectorXd::Zero(n);

  std::vector<int> passive;
  std::vector<int> active;
  active.reserve(n);
  for (int i = 0; i < n; ++i) {
    active.push_back(i);
  }

  auto remove_index = [](std::vector<int> &v, int idx) {
    v.erase(std::remove(v.begin(), v.end(), idx), v.end());
  };

  Eigen::VectorXd w = A.transpose() * (b - A * x);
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

      Eigen::MatrixXd A_p(m, static_cast<int>(passive.size()));
      for (size_t k = 0; k < passive.size(); ++k) {
        A_p.col(static_cast<int>(k)) = A.col(passive[k]);
      }

      Eigen::VectorXd z = A_p.colPivHouseholderQr().solve(b);
      Eigen::VectorXd x_new = Eigen::VectorXd::Zero(n);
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

    w = A.transpose() * (b - A * x);
  }

  rnorm = (b - A * x).norm();

  std::vector<double> x_vec(x.data(), x.data() + x.size()); 
  return {x_vec, rnorm};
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


template std::vector<double> DelaySignal<short>(const std::vector<short>&, double);
template std::vector<double> DelaySignal<double>(const std::vector<double>&, double);
template bool InterpLinear<short>(const std::vector<short>&, double, double&);
template bool InterpLinear<double>(const std::vector<double>&, double, double&);

}
