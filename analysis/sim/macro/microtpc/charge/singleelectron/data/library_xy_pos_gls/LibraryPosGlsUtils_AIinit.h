#ifndef LIBRARY_POS_GLS_UTILS_AIINIT_H
#define LIBRARY_POS_GLS_UTILS_AIINIT_H

#include "../../../../../../pubilc/MatrixUtils.h"

#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace LibraryPosGls {

constexpr int kModes = 3;
constexpr int kChannels = 8;
constexpr int kSamples = 28;
constexpr int kActiveSamples = 27; // 25..675 ns（排除恒零 t=0 点）
constexpr double kSampleDt = 25.0; // ns
constexpr double kTiny = 1e-12;

// 3 种模式对应的条通道与目标定位轴：
// mode 0: X_center  (ch 0,1,2 -> 81 active dims), target = x0_mm in [0.56, 0.64]
// mode 1: X_between (ch 3,4   -> 54 active dims), target = x0_mm in [0.56, 0.64]
// mode 2: Y_center  (ch 5,6,7 -> 81 active dims), target = y0_mm in [0.40, 0.80]
constexpr const char* kModeNames[kModes] = {"X_center", "X_between", "Y_center"};
constexpr int kModeFirstChan[kModes] = {0, 3, 5};
constexpr int kModeNStrips[kModes] = {3, 2, 3};
constexpr int kModeTargetAxis[kModes] = {0, 0, 1}; // 0=x0, 1=y0

inline int mode_active_dim(int mode) { return kModeNStrips[mode] * kActiveSamples; }

struct StripDataset {
    double xmin_mm = 0., xmax_mm = 0., ymin_mm = 0., ymax_mm = 0.;
    double waveform_scale = 1.0;
    double adc_sigma = 0.0;
    unsigned int noise_seed = 20261209u;

    struct Event {
        Long64_t source_entry = -1;
        int is_train = 0;
        int ne = 0;
        double x0 = 0.;
        double y0 = 0.;
        // 仅保存 25..675 ns 有效点（含缩放与可选噪声）
        double active_wave[kChannels][kActiveSamples]{};

        double target_coord(int mode) const { return (kModeTargetAxis[mode] == 0) ? x0 : y0; }
    };
    std::vector<Event> train;
    std::vector<Event> val;

    double target_min(int mode) const { return (kModeTargetAxis[mode] == 0) ? xmin_mm : ymin_mm; }
    double target_max(int mode) const { return (kModeTargetAxis[mode] == 0) ? xmax_mm : ymax_mm; }
};

inline StripDataset load_strip_dataset(const char* prepared_strip_file,
                                       double waveform_scale = 1.0,
                                       double adc_sigma = 0.0,
                                       unsigned int noise_seed = 20261209u,
                                       Long64_t max_val_events = 0) {
    TFile file_in(prepared_strip_file, "READ");
    if (file_in.IsZombie())
        throw std::runtime_error(std::string("无法打开准备文件：") + prepared_strip_file);
    const auto* named_status = file_in.Get<TNamed>("data/solve_status");
    auto* t_features = file_in.Get<TTree>("data/strip_features");
    const auto* p_xmin = file_in.Get<TParameter<double>>("data/xmin_mm");
    const auto* p_xmax = file_in.Get<TParameter<double>>("data/xmax_mm");
    const auto* p_ymin = file_in.Get<TParameter<double>>("data/ymin_mm");
    const auto* p_ymax = file_in.Get<TParameter<double>>("data/ymax_mm");
    if (!named_status || TString(named_status->GetTitle()) != "success" || !t_features ||
        !p_xmin || !p_xmax || !p_ymin || !p_ymax)
        throw std::runtime_error("准备文件缺少必要对象或 solve_status!=success");

    StripDataset ds;
    ds.xmin_mm = p_xmin->GetVal();
    ds.xmax_mm = p_xmax->GetVal();
    ds.ymin_mm = p_ymin->GetVal();
    ds.ymax_mm = p_ymax->GetVal();
    ds.waveform_scale = waveform_scale;
    ds.adc_sigma = adc_sigma;
    ds.noise_seed = noise_seed;

    Long64_t source_entry = -1;
    int is_train = 0, ne = 0;
    double x0 = 0., y0 = 0.;
    double wave_buf[kChannels][kSamples]{};

    t_features->SetBranchStatus("*", 0);
    for (const char* branch_name : {"source_entry", "is_train", "ne", "x0_mm", "y0_mm", "strip_wave"})
        t_features->SetBranchStatus(branch_name, 1);
    t_features->SetBranchAddress("source_entry", &source_entry);
    t_features->SetBranchAddress("is_train", &is_train);
    t_features->SetBranchAddress("ne", &ne);
    t_features->SetBranchAddress("x0_mm", &x0);
    t_features->SetBranchAddress("y0_mm", &y0);
    t_features->SetBranchAddress("strip_wave", wave_buf);

    std::mt19937_64 rng(noise_seed);
    std::normal_distribution<double> noise_dist(0.0, adc_sigma);

    const Long64_t n_entries = t_features->GetEntries();
    ds.train.reserve(n_entries / 2 + 16);
    ds.val.reserve(max_val_events > 0 ? max_val_events : (n_entries / 2 + 16));

    for (Long64_t i_entry = 0; i_entry < n_entries; ++i_entry) {
        if (t_features->GetEntry(i_entry) <= 0)
            throw std::runtime_error("读取单条特征树失败");
        StripDataset::Event event_row;
        event_row.source_entry = source_entry;
        event_row.is_train = is_train;
        event_row.ne = ne;
        event_row.x0 = x0;
        event_row.y0 = y0;
        // 固定按条目顺序消耗随机数，确保跨方法同一事例噪声完全一致
        for (int i_chan = 0; i_chan < kChannels; ++i_chan) {
            for (int i_sample = 0; i_sample < kActiveSamples; ++i_sample) {
                double value = wave_buf[i_chan][i_sample + 1] * waveform_scale;
                if (adc_sigma > 0.)
                    value += noise_dist(rng);
                event_row.active_wave[i_chan][i_sample] = value;
            }
        }
        if (is_train) {
            ds.train.push_back(event_row);
        } else if (max_val_events <= 0 || static_cast<Long64_t>(ds.val.size()) < max_val_events) {
            ds.val.push_back(event_row);
        }
    }
    file_in.Close();
    return ds;
}

inline void extract_mode_concat(const StripDataset::Event& event_row, int mode, TVectorD& out) {
    const int c0 = kModeFirstChan[mode];
    const int n_strips = kModeNStrips[mode];
    if (out.GetNrows() != n_strips * kActiveSamples)
        out.ResizeTo(n_strips * kActiveSamples);
    for (int i_strip = 0; i_strip < n_strips; ++i_strip)
        for (int i_sample = 0; i_sample < kActiveSamples; ++i_sample)
            out(i_strip * kActiveSamples + i_sample) = event_row.active_wave[c0 + i_strip][i_sample];
}

// 用特征分解构造半正定矩阵白化算子 W (r x d)，满足 W * V * W^T = I_r。
// 相对特征值截断阈值 rel_tol = 1e-10（仅剔除数值零特征值，保留全部有效自由度）。
struct SymWhitener {
    TMatrixD mat_W; // r x dim
    int dim = 0;
    int rank = 0;
    bool valid = false;

    SymWhitener() = default;
    SymWhitener(const SymWhitener& other)
        : mat_W(other.mat_W), dim(other.dim), rank(other.rank), valid(other.valid) {}
    SymWhitener& operator=(const SymWhitener& other) {
        if (this != &other) {
            dim = other.dim;
            rank = other.rank;
            valid = other.valid;
            mat_W.ResizeTo(other.mat_W);
            mat_W = other.mat_W;
        }
        return *this;
    }
};

inline SymWhitener build_sym_whitener(const TMatrixD& mat_cov, double rel_tol = 1e-10) {
    SymWhitener whitener;
    whitener.dim = mat_cov.GetNrows();
    TMatrixDSym mat_sym = SimAnalysis::Symmetric(mat_cov);
    TMatrixDSymEigen eig(mat_sym);
    const TVectorD vec_eigvals = eig.GetEigenValues();
    const TMatrixD mat_evecs = eig.GetEigenVectors();
    double max_eig = 0.;
    for (int i_dim = 0; i_dim < whitener.dim; ++i_dim)
        max_eig = std::max(max_eig, vec_eigvals(i_dim));
    if (!(max_eig > 0.))
        return whitener;
    const double cutoff = max_eig * rel_tol;
    std::vector<int> vec_kept;
    for (int i_dim = 0; i_dim < whitener.dim; ++i_dim)
        if (vec_eigvals(i_dim) > cutoff)
            vec_kept.push_back(i_dim);
    if (vec_kept.empty())
        return whitener;
    whitener.rank = static_cast<int>(vec_kept.size());
    whitener.mat_W.ResizeTo(whitener.rank, whitener.dim);
    for (int i_rank = 0; i_rank < whitener.rank; ++i_rank) {
        const int i_eig = vec_kept[i_rank];
        const double inv_sqrt = 1.0 / std::sqrt(vec_eigvals(i_eig));
        for (int i_col = 0; i_col < whitener.dim; ++i_col)
            whitener.mat_W(i_rank, i_col) = mat_evecs(i_col, i_eig) * inv_sqrt;
    }
    whitener.valid = true;
    return whitener;
}

// 统一写入逐事例输出树（所有方法格式相同，供 comparison 宏配对统计）
struct MethodOutputWriter {
    TFile* p_file = nullptr;
    TDirectory* p_data_dir = nullptr;
    TTree* p_tree = nullptr; // 由 TFile/p_data_dir 持有，Close() 时自动释放
    Long64_t source_entry = -1;
    int mode = 0;
    int ne_truth = 0;
    double coord_truth_mm = 0.;
    double coord_reco_mm = 0.;
    double coord_res_um = 0.;
    double charge_reco = 0.;
    double charge_res = 0.;
    int status = 0; // 0=success

    ~MethodOutputWriter() { delete p_file; }

    void open(const char* output_file, const char* method_name, const StripDataset& ds) {
        gSystem->mkdir(gSystem->DirName(output_file), true);
        delete p_file;
        p_file = new TFile(output_file, "CREATE");
        if (p_file->IsZombie())
            throw std::runtime_error(std::string("无法创建输出文件（可能已存在）：") + output_file);
        p_data_dir = p_file->mkdir("data");
        p_data_dir->cd();
        TNamed("solve_status", "failed").Write();
        TNamed("method_name", method_name).Write();
        TParameter<double>("waveform_scale", ds.waveform_scale).Write();
        TParameter<double>("adc_sigma", ds.adc_sigma).Write();
        TParameter<Long64_t>("noise_seed", static_cast<Long64_t>(ds.noise_seed)).Write();
        p_tree = new TTree("events", "雪崩库多条位置与电荷联合重建逐事例验证结果");
        p_tree->Branch("source_entry", &source_entry);
        p_tree->Branch("mode", &mode);
        p_tree->Branch("ne_truth", &ne_truth);
        p_tree->Branch("coord_truth_mm", &coord_truth_mm);
        p_tree->Branch("coord_reco_mm", &coord_reco_mm);
        p_tree->Branch("coord_res_um", &coord_res_um);
        p_tree->Branch("charge_reco", &charge_reco);
        p_tree->Branch("charge_res", &charge_res);
        p_tree->Branch("status", &status);
    }

    void fill(Long64_t entry_source, int i_mode, int ne, double coord_truth, double coord_reco,
              double charge_reco_value, int i_status) {
        source_entry = entry_source;
        mode = i_mode;
        ne_truth = ne;
        coord_truth_mm = coord_truth;
        coord_reco_mm = coord_reco;
        coord_res_um = (coord_reco - coord_truth) * 1000.0;
        charge_reco = charge_reco_value;
        charge_res = charge_reco_value - ne;
        status = i_status;
        p_tree->Fill();
    }

    void finalize() {
        p_data_dir->cd();
        p_tree->Write();
        TNamed("solve_status", "success").Write("", TObject::kOverwrite);
        p_file->Close();
        p_tree = nullptr;
    }
};

struct BasicStats {
    Long64_t n = 0;
    double bias = 0.;
    double sd = 0.;
    double rmse = 0.;
};

inline BasicStats compute_basic_stats(const std::vector<double>& vec_vals) {
    BasicStats stats;
    stats.n = static_cast<Long64_t>(vec_vals.size());
    if (stats.n == 0)
        return stats;
    double sum = 0., sum_sq = 0.;
    for (double value : vec_vals) {
        sum += value;
        sum_sq += value * value;
    }
    stats.bias = sum / stats.n;
    stats.rmse = std::sqrt(sum_sq / stats.n);
    if (stats.n > 1) {
        double var = 0.;
        for (double value : vec_vals)
            var += (value - stats.bias) * (value - stats.bias);
        stats.sd = std::sqrt(var / (stats.n - 1));
    }
    return stats;
}

} // namespace LibraryPosGls

#endif
