#include "../RegionFileSearch_AIinit.h"

#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

// 输入为同一全局样本的 ne_total.root 和由它生成的 scores.root，两个验证树按相同事例顺序保存。
// regions_directory 含所需格子的 validation.root，每格至少两条验证事例，事例号唯一、非负。
// K=0 从 waveform_residual 取 25–675 ns，K=3 直接用 scores.root 已保存的原单位 residual_after3。
void garfield_grid_global_pca_summary_AIinit(const char* residual_file, const char* scores_file,
                                             const char* regions_directory, const char* output_file) {
    // ===== 1. 从分格验证文件建立事例号到格号的对应 =====
    std::vector<TString> vec_cell_directories;
    RegionFiles::find_directories(regions_directory, "validation.root", vec_cell_directories);
    std::vector<std::string> vec_cells;
    for (const auto& directory : vec_cell_directories)
        vec_cells.push_back(RegionFiles::relative_path(regions_directory, directory).Data());
    if (vec_cells.empty()) {
        std::cerr << "没有找到分格验证文件：" << regions_directory << '\n';
        return;
    }
    std::sort(vec_cells.begin(), vec_cells.end());
    std::vector<int> vec_cell_by_event; // 下标为事例号，−1 表示不在本次汇总的格子内。
    std::vector<Long64_t> vec_expected_counts(vec_cells.size());
    int event_id = 0;
    for (std::size_t i_cell = 0; i_cell < vec_cells.size(); ++i_cell) {
        const TString validation_file = TString::Format("%s/%s/validation.root",
                                                       regions_directory, vec_cells[i_cell].c_str());
        TFile input(validation_file, "READ");
        if (input.IsZombie()) {
            std::cerr << "无法打开分格验证文件：" << validation_file.Data() << '\n';
            return;
        }
        auto* validation = input.Get<TTree>("modes/X_center/validation");
        validation->SetBranchStatus("*", 0);
        validation->SetBranchStatus("event", 1);
        validation->SetBranchAddress("event", &event_id);
        vec_expected_counts[i_cell] = validation->GetEntries();
        for (Long64_t i_evt = 0; i_evt < vec_expected_counts[i_cell]; ++i_evt) {
            if (validation->GetEntry(i_evt) <= 0) {
                std::cerr << "无法读取格内事例号：" << validation_file.Data() << '\n';
                return;
            }
            const auto required_size = static_cast<std::size_t>(event_id) + 1;
            if (vec_cell_by_event.size() < required_size)
                vec_cell_by_event.resize(required_size, -1);
            vec_cell_by_event[event_id] = i_cell;
        }
    }

    // ===== 2. 一次遍历全局残差和投影结果，累加每格的波形统计 =====
    TFile residual_input(residual_file, "READ");
    TFile scores_input(scores_file, "READ");
    auto* residual_events = residual_input.Get<TTree>("data/X_center/events");
    auto* score_events = scores_input.Get<TTree>("data/X_center/validation_scores");
    if (!residual_events || !score_events || residual_events->GetEntries() != score_events->GetEntries()) {
        std::cerr << "全局残差与投影树无法按事例配对：" << residual_file << "，" << scores_file << '\n';
        return;
    }
    constexpr int kSamples = 27;
    int projected_event_id = 0;
    double residual_before[28]{}, residual_after3[kSamples]{};
    residual_events->SetBranchStatus("*", 0);
    residual_events->SetBranchStatus("event", 1);
    residual_events->SetBranchStatus("waveform_residual", 1);
    residual_events->SetBranchAddress("event", &event_id);
    residual_events->SetBranchAddress("waveform_residual", residual_before);
    score_events->SetBranchStatus("*", 0);
    score_events->SetBranchStatus("event", 1);
    score_events->SetBranchStatus("residual_after3", 1);
    score_events->SetBranchAddress("event", &projected_event_id);
    score_events->SetBranchAddress("residual_after3", residual_after3);

    struct WaveformStats {
        Long64_t count = 0;
        double mat_mean[2][kSamples]{};
        double vec_centered_squares[2]{}, vec_squares[2]{}; // 对所有采样点求和，下标 0/1 对应 K=0/3。
    };
    std::vector<WaveformStats> vec_stats_by_cell(vec_cells.size());
    const Long64_t n_events = residual_events->GetEntries();
    for (Long64_t i_evt = 0; i_evt < n_events; ++i_evt) {
        if (residual_events->GetEntry(i_evt) <= 0 || score_events->GetEntry(i_evt) <= 0 || event_id != projected_event_id) {
            std::cerr << "无法配对全局验证事例，条目 " << i_evt << '\n';
            return;
        }
        if (static_cast<std::size_t>(event_id) >= vec_cell_by_event.size() || vec_cell_by_event[event_id] < 0)
            continue;
        auto& cell_stats = vec_stats_by_cell[vec_cell_by_event[event_id]];
        ++cell_stats.count;
        const double* vec_residual_ptrs[]{residual_before + 1, residual_after3};
        for (int i_stage = 0; i_stage < 2; ++i_stage) {
            // 逐事例更新各采样点均值和中心平方和，所有采样点的中心平方和给出协方差的迹乘 (N−1)。
            for (int i_t = 0; i_t < kSamples; ++i_t) {
                const double residual_value = vec_residual_ptrs[i_stage][i_t];
                const double delta = residual_value - cell_stats.mat_mean[i_stage][i_t];
                cell_stats.mat_mean[i_stage][i_t] += delta / cell_stats.count;
                cell_stats.vec_centered_squares[i_stage] += delta * (residual_value - cell_stats.mat_mean[i_stage][i_t]);
                cell_stats.vec_squares[i_stage] += residual_value * residual_value;
            }
        }
    }

    // ===== 3. 保存各格扣除前后的总方差与 RMSE =====
    std::string cell;
    int removed_components = 0;
    Long64_t count = 0;
    double total_variance = 0., remaining_fraction = 0., waveform_rmse = 0.;
    TTree t_summary("summary", "各格验证波形扣除全局训练主成分前后的统计");
    t_summary.SetDirectory(nullptr);
    t_summary.Branch("cell", &cell);
    t_summary.Branch("removed_components", &removed_components);
    t_summary.Branch("count", &count);
    t_summary.Branch("total_variance", &total_variance);
    t_summary.Branch("remaining_variance_fraction", &remaining_fraction);
    t_summary.Branch("waveform_rmse", &waveform_rmse);
    for (std::size_t i_cell = 0; i_cell < vec_cells.size(); ++i_cell) {
        cell = vec_cells[i_cell];
        const auto& cell_stats = vec_stats_by_cell[i_cell];
        count = cell_stats.count;
        if (count != vec_expected_counts[i_cell] || count < 2) {
            std::cerr << "格内事例数不符或不足两条：" << cell << "，全局匹配 " << count
                      << "，本格验证 " << vec_expected_counts[i_cell] << '\n';
            return;
        }
        const double variance_before = std::max(0., cell_stats.vec_centered_squares[0] / (count - 1));
        for (int i_stage = 0; i_stage < 2; ++i_stage) {
            removed_components = i_stage * 3;
            total_variance = std::max(0., cell_stats.vec_centered_squares[i_stage] / (count - 1));
            remaining_fraction = variance_before > 0. ? total_variance / variance_before : 0.;
            waveform_rmse = std::sqrt(cell_stats.vec_squares[i_stage] / (kSamples * double(count)));
            if (t_summary.Fill() < 0) {
                std::cerr << "无法写入全局 PCA 的格内统计：" << cell << '\n';
                return;
            }
        }
    }
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建全局 PCA 的分格汇总：" << output_file << '\n';
        return;
    }
    output.mkdir("data")->cd();
    TNamed("residual_file", residual_file).Write();
    TNamed("scores_file", scores_file).Write();
    TNamed("regions_directory", regions_directory).Write();
    TNamed("definition", "X_center 25–675 ns 的独立验证波形。使用全局训练响应和主成分。"
                         "每格以 K=0 的样本协方差迹为基准，基准为零时剩余比例记零。"
                         "总方差单位为模拟幅度的平方，RMSE 为原波形单位。").Write();
    if (t_summary.Write() <= 0 || output.TestBit(TFile::kWriteError))
        std::cerr << "无法保存全局 PCA 的分格汇总：" << output_file << '\n';
}
