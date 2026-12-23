#ifndef TRACK1_PHASE_HET_GLS_UTILS_AIINIT_H
#define TRACK1_PHASE_HET_GLS_UTILS_AIINIT_H

#include "../../../../../../pubilc/MatrixUtils.h"

#include <TDecompChol.h>
#include <TFile.h>
#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include <TSystem.h>

namespace Track1PhaseHet {

constexpr int kSamples = 28;
constexpr int kLayers = 5;
constexpr int kBins = 10;
constexpr int kDirs = 2; // 0=X, 1=Y
constexpr double kAdcSigma = 5.0;
constexpr double kAdcVar = kAdcSigma * kAdcSigma;

struct TrackEvent {
    int event = 0;
    double truth_y = 0.;
    int truth_bin = -1;
    double reco_y = 0.;
    int eta_bin = -1;
    int reco_status = 0;
    std::array<double, kLayers> truth_ne{};
    std::array<TVectorD, kDirs> observed = {TVectorD(kSamples), TVectorD(kSamples)};
};

struct PreparedDataset {
    std::array<TMatrixD, kDirs> mat_fixed_a;
    std::array<TMatrixD, kDirs> mat_global_v;
    std::array<std::array<TMatrixD, kBins>, kDirs> mat_phase_a;
    std::array<std::array<TMatrixD, kBins>, kDirs> mat_phase_v;
    std::array<std::array<TMatrixD, kBins>, kDirs> mat_phase_v2;
    std::array<std::array<TVectorD, kBins>, kDirs> vec_phase_bias;
    double phase_origin_mm = 0.8;
    double pitch_mm = 0.4;
    std::vector<TrackEvent> events;
};

inline PreparedDataset load_prepared_dataset(const char* prepared_file, Long64_t max_events = 0) {
    TFile input(prepared_file, "READ");
    if (input.IsZombie())
        throw std::runtime_error(std::string("无法打开准备文件：") + prepared_file);
    const auto* st = input.Get<TNamed>("data/solve_status");
    auto* tree = input.Get<TTree>("data/events");
    if (!st || TString(st->GetTitle()) != "success" || !tree)
        throw std::runtime_error("准备文件缺少有效 solve_status 或 data/events");

    PreparedDataset ds;
    const char* dir_names[kDirs] = {"X", "Y"};
    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        auto copy_mat = [&](const char* name, TMatrixD& dst) {
            const auto* p = input.Get<TMatrixD>(name);
            if (!p)
                throw std::runtime_error(std::string("缺少矩阵：") + name);
            dst.ResizeTo(*p);
            dst = *p;
        };
        auto copy_vec = [&](const char* name, TVectorD& dst) {
            const auto* p = input.Get<TVectorD>(name);
            if (!p)
                throw std::runtime_error(std::string("缺少向量：") + name);
            dst.ResizeTo(*p);
            dst = *p;
        };
        copy_mat(Form("data/A_fixed_%s", dir_names[i_dir]), ds.mat_fixed_a[i_dir]);
        copy_mat(Form("data/Vwave_global_%s", dir_names[i_dir]), ds.mat_global_v[i_dir]);
        for (int i_bin = 0; i_bin < kBins; ++i_bin) {
            copy_mat(Form("data/A_%s_%d", dir_names[i_dir], i_bin), ds.mat_phase_a[i_dir][i_bin]);
            copy_mat(Form("data/V_phase_%s_%d", dir_names[i_dir], i_bin), ds.mat_phase_v[i_dir][i_bin]);
            copy_mat(Form("data/V2_phase_%s_%d", dir_names[i_dir], i_bin), ds.mat_phase_v2[i_dir][i_bin]);
            copy_vec(Form("data/b_phase_%s_%d", dir_names[i_dir], i_bin), ds.vec_phase_bias[i_dir][i_bin]);
        }
    }
    ds.phase_origin_mm = input.Get<TParameter<double>>("data/phase_origin_mm")->GetVal();
    ds.pitch_mm = input.Get<TParameter<double>>("data/pitch_mm")->GetVal();

    int ev = 0, truth_bin = -1, eta_bin = -1, reco_status = 0;
    double truth_y = 0., reco_y = 0.;
    double truth_ne[kLayers]{}, obs_x[kSamples]{}, obs_y[kSamples]{};
    tree->SetBranchAddress("event", &ev);
    tree->SetBranchAddress("truth_y_mm", &truth_y);
    tree->SetBranchAddress("truth_bin", &truth_bin);
    tree->SetBranchAddress("reco_y_mm", &reco_y);
    tree->SetBranchAddress("eta_bin", &eta_bin);
    tree->SetBranchAddress("reco_status", &reco_status);
    tree->SetBranchAddress("truth_ne", truth_ne);
    tree->SetBranchAddress("observed_X", obs_x);
    tree->SetBranchAddress("observed_Y", obs_y);

    const Long64_t n_entries = (max_events > 0) ? std::min(max_events, tree->GetEntries()) : tree->GetEntries();
    ds.events.reserve(n_entries);
    for (Long64_t i = 0; i < n_entries; ++i) {
        if (tree->GetEntry(i) <= 0)
            throw std::runtime_error("读取准备事例失败");
        TrackEvent item;
        item.event = ev;
        item.truth_y = truth_y;
        item.truth_bin = truth_bin;
        item.reco_y = reco_y;
        item.eta_bin = eta_bin;
        item.reco_status = reco_status;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            item.truth_ne[i_layer] = truth_ne[i_layer];
        for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
            item.observed[0][i_sample] = obs_x[i_sample];
            item.observed[1][i_sample] = obs_y[i_sample];
        }
        ds.events.push_back(std::move(item));
    }
    return ds;
}

// Cholesky 白化缓存（固定 V）
struct CholWhitener {
    TMatrixD mat_u = TMatrixD(kSamples, kSamples);
    TMatrixD mat_a_white = TMatrixD(kSamples, kLayers);
    double log_det_v = 0.;

    CholWhitener() = default;
    CholWhitener(const CholWhitener& o) : mat_u(o.mat_u), mat_a_white(o.mat_a_white), log_det_v(o.log_det_v) {}
    CholWhitener& operator=(const CholWhitener& o) {
        if (this != &o) {
            mat_u.ResizeTo(o.mat_u);
            mat_u = o.mat_u;
            mat_a_white.ResizeTo(o.mat_a_white);
            mat_a_white = o.mat_a_white;
            log_det_v = o.log_det_v;
        }
        return *this;
    }
};

inline CholWhitener build_chol_whitener(const TMatrixD& mat_a, const TMatrixD& mat_v) {
    TMatrixDSym mat_v_sym = SimAnalysis::Symmetric(mat_v);
    TDecompChol chol(mat_v_sym);
    if (!chol.Decompose())
        throw std::runtime_error("5 层 Vwave Cholesky 分解失败");
    CholWhitener w;
    w.mat_u.ResizeTo(kSamples, kSamples);
    w.mat_u = chol.GetU();
    w.log_det_v = 0.;
    for (int i_row = 0; i_row < kSamples; ++i_row)
        w.log_det_v += 2.0 * std::log(w.mat_u(i_row, i_row));
    w.mat_a_white.ResizeTo(kSamples, kLayers);
    for (int i_col = 0; i_col < kLayers; ++i_col) {
        for (int i_row = 0; i_row < kSamples; ++i_row) {
            double sum = mat_a(i_row, i_col);
            for (int i_prev = 0; i_prev < i_row; ++i_prev)
                sum -= w.mat_u(i_prev, i_row) * w.mat_a_white(i_prev, i_col);
            w.mat_a_white(i_row, i_col) = sum / w.mat_u(i_row, i_row);
        }
    }
    return w;
}

inline TVectorD whiten_vector(const CholWhitener& w, const TVectorD& y) {
    TVectorD vec_y_white(kSamples);
    for (int i_row = 0; i_row < kSamples; ++i_row) {
        double sum = y[i_row];
        for (int i_prev = 0; i_prev < i_row; ++i_prev)
            sum -= w.mat_u(i_prev, i_row) * vec_y_white[i_prev];
        vec_y_white[i_row] = sum / w.mat_u(i_row, i_row);
    }
    return vec_y_white;
}

inline TVectorD solve_gls_nnls(const CholWhitener& w, const TVectorD& y, double* out_chi2 = nullptr) {
    const TVectorD vec_y_white = whiten_vector(w, y);
    const auto solved = SimAnalysis::SolveNNLSLawHanson(vec_y_white, w.mat_a_white);
    if (!SimAnalysis::Finite(solved.first))
        throw std::runtime_error("5 层 GLSNNLS 返回非有限解");
    if (out_chi2) {
        const TVectorD res = vec_y_white - w.mat_a_white * solved.first;
        *out_chi2 = res * res;
    }
    return solved.first;
}

// 特征基缓存：用于逐事例免求逆求解 V(g, Q) = kAdcVar * I + Q^2 * V2(g)
struct EigenHetCache {
    TMatrixD mat_u_t = TMatrixD(kSamples, kSamples);
    TVectorD vec_eig = TVectorD(kSamples);
    TMatrixD mat_u_a = TMatrixD(kSamples, kLayers); // U^T * A

    EigenHetCache() = default;
    EigenHetCache(const EigenHetCache& o) : mat_u_t(o.mat_u_t), vec_eig(o.vec_eig), mat_u_a(o.mat_u_a) {}
    EigenHetCache& operator=(const EigenHetCache& o) {
        if (this != &o) {
            mat_u_t.ResizeTo(o.mat_u_t);
            mat_u_t = o.mat_u_t;
            vec_eig.ResizeTo(o.vec_eig);
            vec_eig = o.vec_eig;
            mat_u_a.ResizeTo(o.mat_u_a);
            mat_u_a = o.mat_u_a;
        }
        return *this;
    }
};

inline EigenHetCache build_eigen_het_cache(const TMatrixD& mat_a, const TMatrixD& mat_v2) {
    TMatrixDSym sym = SimAnalysis::Symmetric(mat_v2);
    TMatrixDSymEigen eig(sym);
    const TVectorD vals = eig.GetEigenValues();
    const TMatrixD vecs = eig.GetEigenVectors();
    EigenHetCache c;
    c.mat_u_t.ResizeTo(kSamples, kSamples);
    c.mat_u_t.Transpose(vecs);
    c.vec_eig.ResizeTo(kSamples);
    for (int i = 0; i < kSamples; ++i)
        c.vec_eig(i) = std::max(0., vals(i));
    c.mat_u_a.ResizeTo(kSamples, kLayers);
    c.mat_u_a = c.mat_u_t * mat_a;
    return c;
}

// 给定标量总电荷估计 qTot，在特征基下精确白化并求 5 层 GLSNNLS 与高斯负对数似然 ln|V| + chi2
inline TVectorD solve_het_gls_nnls(const EigenHetCache& c, const TVectorD& y, double q_tot, double* out_nll = nullptr) {
    const TVectorD z = c.mat_u_t * y;
    const double q2 = q_tot * q_tot;
    TVectorD vec_y_white(kSamples);
    TMatrixD mat_aw(kSamples, kLayers);
    double log_det = 0.;
    for (int i_row = 0; i_row < kSamples; ++i_row) {
        const double var = kAdcVar + q2 * c.vec_eig(i_row);
        const double inv_sqrt = 1.0 / std::sqrt(var);
        log_det += std::log(var);
        vec_y_white(i_row) = z(i_row) * inv_sqrt;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer)
            mat_aw(i_row, i_layer) = c.mat_u_a(i_row, i_layer) * inv_sqrt;
    }
    const auto solved = SimAnalysis::SolveNNLSLawHanson(vec_y_white, mat_aw);
    if (!SimAnalysis::Finite(solved.first))
        throw std::runtime_error("5 层异方差 GLSNNLS 返回非有限解");
    if (out_nll) {
        const TVectorD res = vec_y_white - mat_aw * solved.first;
        *out_nll = log_det + (res * res);
    }
    return solved.first;
}

inline void compute_stats(const std::vector<double>& i_row, double& bias, double& sd, double& rmse) {
    if (i_row.empty()) {
        bias = sd = rmse = 0.;
        return;
    }
    double sum = 0., sum2 = 0.;
    for (double v : i_row) {
        sum += v;
        sum2 += v * v;
    }
    bias = sum / i_row.size();
    rmse = std::sqrt(sum2 / i_row.size());
    if (i_row.size() > 1) {
        double var = 0.;
        for (double v : i_row)
            var += (v - bias) * (v - bias);
        sd = std::sqrt(var / (i_row.size() - 1));
    } else {
        sd = 0.;
    }
}

// 统一方法结果写出器（与 observed_y_phase/ 保持同字段风格）
struct MethodOutput {
    TFile* file = nullptr;
    TDirectory* data_dir = nullptr;
    TTree* tree = nullptr;
    int out_event = 0;
    int out_dir = 0;
    int out_bin = -1;
    double out_truth[kLayers]{};
    double out_charge[kLayers]{};
    double out_res[kLayers]{};
    double out_tot_truth = 0.;
    double out_tot_charge = 0.;
    double out_tot_res = 0.;

    void open(const char* output_file, const char* method_name, const char* prepared_file) {
        gSystem->mkdir(gSystem->DirName(output_file), true);
        file = new TFile(output_file, "CREATE");
        if (file->IsZombie())
            throw std::runtime_error(std::string("无法创建输出文件：") + output_file);
        data_dir = file->mkdir("data");
        data_dir->cd();
        TNamed("solve_status", "failed").Write();
        TNamed("method_name", method_name).Write();
        TNamed("prepared_file", prepared_file).Write();
        tree = new TTree("events", "track1 直入射分相位异方差五层与总电荷重建，单位电子");
        tree->Branch("event", &out_event);
        tree->Branch("direction", &out_dir);
        tree->Branch("selected_bin", &out_bin);
        tree->Branch("truth_ne", out_truth, "truth_ne[5]/D");
        tree->Branch("charge", out_charge, "charge[5]/D");
        tree->Branch("charge_residual", out_res, "charge_residual[5]/D");
        tree->Branch("total_truth", &out_tot_truth);
        tree->Branch("total_charge", &out_tot_charge);
        tree->Branch("total_residual", &out_tot_res);
    }

    void Fill(int ev, int dir, int bin, const std::array<double, kLayers>& truth, const TVectorD& q) {
        out_event = ev;
        out_dir = dir;
        out_bin = bin;
        out_tot_truth = 0.;
        out_tot_charge = 0.;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
            out_truth[i_layer] = truth[i_layer];
            out_charge[i_layer] = q(i_layer);
            out_res[i_layer] = q(i_layer) - truth[i_layer];
            out_tot_truth += truth[i_layer];
            out_tot_charge += q(i_layer);
        }
        out_tot_res = out_tot_charge - out_tot_truth;
        tree->Fill();
    }

    void finalize() {
        data_dir->cd();
        tree->Write();
        TNamed("solve_status", "success").Write("", TObject::kOverwrite);
        file->Close();
        delete file;
        file = nullptr;
        tree = nullptr;
    }
};

} // namespace Track1PhaseHet

#endif
