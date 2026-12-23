#ifndef TRACK1_DATA_DELTA_DIAGNOSTICS_AIINIT_H
#define TRACK1_DATA_DELTA_DIAGNOSTICS_AIINIT_H

#include <TFile.h>
#include <TMath.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace TrackDeltaDiagnostics {

// 原始 tree3 每事例电子相对真值 μ 径迹线的最大横向距离（mm）。
// 径迹线取自 tree 的 kx/bx/ky/by：x=kx*z+bx、y=ky*z+by；dr=sqrt(dx^2+dy^2)，取事例内最大。
struct MaxDrRecord {
    int event = 0;            // 事例号
    int n_electrons = 0;       // tree3 中该事例电子数
    double max_dr_mm = 0.;      // 最大横向距离（mm；电子数为 0 时记 0）
};

// 三档分层：0=<50 μm（无明显 δ）、1=50..200 μm（短程 δ）、2=>200 μm（长程大 δ）。
inline int tier_from_max_dr_mm(double max_dr_mm) {
    if (max_dr_mm < 0.05)
        return 0;
    if (max_dr_mm <= 0.20)
        return 1;
    return 2;
}

// 由原始径迹文件读取 tree 与 tree3，逐事例核对事件号并计算 max_dr（mm）。
inline bool load_max_dr(const char* raw_file, std::vector<MaxDrRecord>& records,
                      std::string& error) {
    records.clear();
    error.clear();
    TFile input(raw_file, "READ");
    auto* tree = input.Get<TTree>("tree");
    auto* tree3 = input.Get<TTree>("tree3");
    if (input.IsZombie() || !tree || !tree3) {
        error = std::string("无法读取径迹树或 tree3：") + raw_file;
        return false;
    }
    for (const char* name : {"event", "kx", "bx", "ky", "by"}) {
        if (!tree->GetBranch(name)) {
            error = std::string("tree 缺少分支 ") + name + "：" + raw_file;
            return false;
        }
    }
    for (const char* name : {"event", "xe0", "ye0", "ze0"}) {
        if (!tree3->GetBranch(name)) {
            error = std::string("tree3 缺少分支 ") + name + "：" + raw_file;
            return false;
        }
    }
    tree->SetBranchStatus("*", 0);
    for (const char* name : {"event", "kx", "bx", "ky", "by"})
        tree->SetBranchStatus(name, 1);
    tree3->SetBranchStatus("*", 0);
    for (const char* name : {"event", "xe0", "ye0", "ze0"})
        tree3->SetBranchStatus(name, 1);
    int event = 0, event3 = 0;
    double kx = 0., bx = 0., ky = 0., by = 0.;
    std::vector<double>* xe0 = nullptr;
    std::vector<double>* ye0 = nullptr;
    std::vector<double>* ze0 = nullptr;
    tree->SetBranchAddress("event", &event);
    tree->SetBranchAddress("kx", &kx);
    tree->SetBranchAddress("bx", &bx);
    tree->SetBranchAddress("ky", &ky);
    tree->SetBranchAddress("by", &by);
    tree3->SetBranchAddress("event", &event3);
    tree3->SetBranchAddress("xe0", &xe0);
    tree3->SetBranchAddress("ye0", &ye0);
    tree3->SetBranchAddress("ze0", &ze0);
    const Long64_t n_entries = tree->GetEntries();
    if (tree3->GetEntries() != n_entries) {
        error = std::string("tree 与 tree3 条目数不一致：") + raw_file;
        return false;
    }
    records.resize(static_cast<size_t>(n_entries));
    for (Long64_t entry = 0; entry < n_entries; ++entry) {
        if (tree->GetEntry(entry) <= 0 || tree3->GetEntry(entry) <= 0) {
            error = std::string("读取 tree/tree3 事例失败：") + raw_file;
            return false;
        }
        if (event3 != event) {
            error = std::string("tree 与 tree3 事例号不一致：") + raw_file;
            return false;
        }
        if (!xe0 || !ye0 || !ze0 || xe0->size() != ye0->size() ||
            xe0->size() != ze0->size()) {
            error = std::string("tree3 电子坐标向量缺失或长度不一致：") + raw_file;
            return false;
        }
        double max_dr_mm = 0.;
        for (size_t electron = 0; electron < xe0->size(); ++electron) {
            const double dx = (*xe0)[electron] - (kx * (*ze0)[electron] + bx);
            const double dy = (*ye0)[electron] - (ky * (*ze0)[electron] + by);
            const double dr = std::sqrt(dx * dx + dy * dy);
            if (dr > max_dr_mm)
                max_dr_mm = dr;
        }
        records[entry].event = event;
        records[entry].n_electrons = static_cast<int>(xe0->size());
        records[entry].max_dr_mm = max_dr_mm;
    }
    return true;
}

struct MaxDrSummary {
    Long64_t count = 0;
    double min_mm = 0., p50Mm = 0., p90Mm = 0., p95Mm = 0., p99Mm = 0., max_mm = 0.;
    Long64_t tier_count[3]{};
};

// max_dr 分位（50/90/95/99%）与三档计数；单位 mm。
inline MaxDrSummary summarize_max_dr(const std::vector<MaxDrRecord>& records) {
    MaxDrSummary summary;
    summary.count = static_cast<Long64_t>(records.size());
    if (records.empty())
        return summary;
    std::vector<double> values;
    values.reserve(records.size());
    for (const auto& record : records) {
        values.push_back(record.max_dr_mm);
        ++summary.tier_count[tier_from_max_dr_mm(record.max_dr_mm)];
    }
    double probabilities[4] = {0.5, 0.9, 0.95, 0.99};
    double quantiles[4] = {0., 0., 0., 0.};
    TMath::Quantiles(values.size(), 4, values.data(), quantiles, probabilities, false);
    summary.p50Mm = quantiles[0];
    summary.p90Mm = quantiles[1];
    summary.p95Mm = quantiles[2];
    summary.p99Mm = quantiles[3];
    const auto limits = std::minmax_element(values.begin(), values.end());
    summary.min_mm = *limits.first;
    summary.max_mm = *limits.second;
    return summary;
}

// 与既有比较宏一致的均值、样本标准差(n-1)与 RMS。
inline void fill_mean_std_rms(const std::vector<double>& values, double& mean, double& stddev,
                           double& rms) {
    mean = 0.;
    stddev = 0.;
    rms = 0.;
    const size_t n = values.size();
    if (n == 0)
        return;
    double sum = 0.;
    for (double value : values)
        sum += value;
    mean = sum / n;
    double squared = 0.;
    double centered = 0.;
    for (double value : values) {
        squared += value * value;
        centered += (value - mean) * (value - mean);
    }
    stddev = n > 1 ? std::sqrt(centered / (n - 1)) : 0.;
    rms = std::sqrt(squared / n);
}

struct ResidualStats {
    Long64_t count = 0;                 // 有效残差数
    double bias = 0.;                   // 均值
    double stddev = 0.;                 // 样本标准差(n-1)
    double rmse = 0.;                   // sqrt(mean(r^2))
    double median = 0.;                 // 残差中位数（signed）
    double p50 = 0., p68 = 0., p95 = 0.;// |residual| 的 50/68/95% 分位
    double tail_gt200_fraction = 0.;      // |residual|>200 占比（位置量 μm/mrad 口径使用）
    double core_q68 = 0.;                // |residual-median| 的 68% 分位
    Long64_t core_count = 0;             // 核心样本数
    double core_bias = 0., core_std = 0., core_rmse = 0.;
};

// 抗长尾统计：core 取 |residual-median| <= 2*coreQ68；coreQ68<=0 时核心为空。
inline ResidualStats compute_residual_stats(const std::vector<double>& residuals) {
    ResidualStats stats;
    stats.count = static_cast<Long64_t>(residuals.size());
    if (residuals.empty())
        return stats;
    fill_mean_std_rms(residuals, stats.bias, stats.stddev, stats.rmse);
    std::vector<double> sorted = residuals;
    std::sort(sorted.begin(), sorted.end());
    const size_t n = sorted.size();
    stats.median = (n % 2 == 1) ? sorted[n / 2]
                                : 0.5 * (sorted[n / 2 - 1] + sorted[n / 2]);
    std::vector<double> absolute_values(n);
    std::vector<double> centered_absolute_values(n);
    Long64_t tail_count = 0;
    for (size_t i = 0; i < n; ++i) {
        const double value = residuals[i];
        const double absolute_value = std::abs(value);
        absolute_values[i] = absolute_value;
        centered_absolute_values[i] = std::abs(value - stats.median);
        if (absolute_value > 200.)
            ++tail_count;
    }
    stats.tail_gt200_fraction = static_cast<double>(tail_count) / static_cast<double>(n);
    double probabilities[3] = {0.5, 0.68, 0.95};
    double quantiles[3] = {0., 0., 0.};
    TMath::Quantiles(n, 3, absolute_values.data(), quantiles, probabilities, false);
    stats.p50 = quantiles[0];
    stats.p68 = quantiles[1];
    stats.p95 = quantiles[2];
    double probability68 = 0.68;
    double core_q68 = 0.;
    TMath::Quantiles(n, 1, centered_absolute_values.data(), &core_q68, &probability68, false);
    stats.core_q68 = core_q68;
    if (core_q68 > 0.) {
        const double limit = 2. * core_q68;
        std::vector<double> core;
        core.reserve(n);
        for (double value : residuals) {
            if (std::abs(value - stats.median) <= limit)
                core.push_back(value);
        }
        stats.core_count = static_cast<Long64_t>(core.size());
        if (!core.empty())
            fill_mean_std_rms(core, stats.core_bias, stats.core_std, stats.core_rmse);
    }
    return stats;
}

struct ResidualBucket {
    std::vector<double> overall;
    std::vector<double> tier[3];

    void add(int tier_index, double value) {
        overall.push_back(value);
        tier[tier_index].push_back(value);
    }
};

}  // namespace TrackDeltaDiagnostics

#endif
