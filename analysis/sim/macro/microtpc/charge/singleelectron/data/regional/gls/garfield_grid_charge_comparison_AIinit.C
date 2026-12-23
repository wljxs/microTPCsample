#include "../RegionFileSearch_AIinit.h"

#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

// 比较同一读出模式下全局与本格的 GLS 电荷残差 Q-ne（电子）。
// 输入是同一样本的全局 reconstruction.root 和包含本格 reconstruction.root 的 regions 目录。
// 每格用目录的相对路径标识。事例号在样本内唯一、非负，可作数组下标。本格事例应全部出现在全局结果中。
void garfield_grid_charge_comparison_AIinit(const char* global_gls_file, const char* regions_directory,
                                            const char* output_file, const char* mode_name = "X_center") {
    // ===== 1. 一次读取全局结果，按事例号保存电荷残差 =====
    const TString data_path = TString::Format("data/%s", mode_name);
    const TString event_tree_path = data_path + "/events";
    const TString status_path = data_path + "/solve_status";
    const double undefined_statistic = std::numeric_limits<double>::quiet_NaN();
    TFile global_input(global_gls_file, "READ");
    if (global_input.IsZombie()) {
        std::cerr << "无法打开全局重建文件：" << global_gls_file << '\n';
        return;
    }
    const auto* global_status = global_input.Get<TNamed>(status_path);
    if (!global_status || TString(global_status->GetTitle()) != "success") {
        std::cerr << "全局重建未完成：" << global_gls_file << '\n';
        return;
    }

    auto* global_events = global_input.Get<TTree>(event_tree_path);
    int event_id = 0;
    double charge_residual = 0.;
    global_events->SetBranchStatus("*", 0);
    global_events->SetBranchStatus("event", 1);
    global_events->SetBranchStatus("charge_residual", 1);
    global_events->SetBranchAddress("event", &event_id);
    global_events->SetBranchAddress("charge_residual", &charge_residual);
    std::vector<double> vec_global_residual_by_event;
    const Long64_t n_global_events = global_events->GetEntries();
    for (Long64_t i_evt = 0; i_evt < n_global_events; ++i_evt) {
        if (global_events->GetEntry(i_evt) <= 0 || !std::isfinite(charge_residual)) {
            std::cerr << "无法读取有效的全局电荷残差，条目 " << i_evt << '\n';
            return;
        }
        const std::size_t required_size = static_cast<std::size_t>(event_id) + 1;
        if (vec_global_residual_by_event.size() < required_size)
            vec_global_residual_by_event.resize(required_size, undefined_statistic);
        vec_global_residual_by_event[event_id] = charge_residual;
    }

    // ===== 2. 找到已完成本格重建的格子 =====
    std::vector<TString> vec_cell_directories;
    RegionFiles::find_directories(regions_directory, "reconstruction.root", vec_cell_directories);
    std::vector<std::string> vec_cells;
    for (const auto& region_directory : vec_cell_directories)
        vec_cells.push_back(RegionFiles::relative_path(regions_directory, region_directory).Data());
    if (vec_cells.empty()) {
        std::cerr << "没有找到本格重建文件：" << regions_directory << '\n';
        return;
    }
    std::sort(vec_cells.begin(), vec_cells.end());

    // ===== 3. 用本格事例号配对，计算同一批事例的统计 =====
    TTree t_comparison("comparison", "同批验证事例的全局与本格 GLS 电荷残差");
    t_comparison.SetDirectory(nullptr);
    std::string cell;
    Long64_t count = 0;
    double bias[2]{}, sd[2]{}, rmse[2]{}; // 下标 0 为全局 GLS，1 为本格 GLS。
    t_comparison.Branch("cell", &cell);
    t_comparison.Branch("count", &count);
    t_comparison.Branch("global_bias", &bias[0]);
    t_comparison.Branch("global_sd", &sd[0]);
    t_comparison.Branch("global_rmse", &rmse[0]);
    t_comparison.Branch("local_bias", &bias[1]);
    t_comparison.Branch("local_sd", &sd[1]);
    t_comparison.Branch("local_rmse", &rmse[1]);
    for (const auto& cell_path : vec_cells) {
        cell = cell_path;
        const TString local_file = TString::Format("%s/%s/reconstruction.root", regions_directory, cell.c_str());
        TFile local_input(local_file, "READ");
        if (local_input.IsZombie()) {
            std::cerr << "无法打开本格重建文件：" << local_file.Data() << '\n';
            return;
        }
        const auto* local_status = local_input.Get<TNamed>(status_path);
        if (!local_status || TString(local_status->GetTitle()) != "success") {
            std::cerr << "本格重建未完成：" << local_file.Data() << '\n';
            return;
        }

        auto* local_events = local_input.Get<TTree>(event_tree_path);
        local_events->SetBranchStatus("*", 0);
        local_events->SetBranchStatus("event", 1);
        local_events->SetBranchStatus("charge_residual", 1);
        local_events->SetBranchAddress("event", &event_id);
        local_events->SetBranchAddress("charge_residual", &charge_residual);
        count = local_events->GetEntries();
        std::vector<double> vec_residuals[2]; // 各保存全局、本格的同一批 Q-ne，顺序均为本格事例顺序。
        for (Long64_t i_evt = 0; i_evt < count; ++i_evt) {
            if (local_events->GetEntry(i_evt) <= 0 || !std::isfinite(charge_residual)) {
                std::cerr << "无法读取有效的本格电荷残差，格 " << cell << "，条目 " << i_evt << '\n';
                return;
            }
            if (static_cast<std::size_t>(event_id) >= vec_global_residual_by_event.size() ||
                !std::isfinite(vec_global_residual_by_event[event_id])) {
                std::cerr << "全局结果缺少本格事例，格 " << cell << "，事例 " << event_id << '\n';
                return;
            }
            vec_residuals[0].push_back(vec_global_residual_by_event[event_id]);
            vec_residuals[1].push_back(charge_residual);
        }

        for (int i_scope = 0; i_scope < 2; ++i_scope) {
            const auto& vec_values = vec_residuals[i_scope];
            bias[i_scope] = undefined_statistic;
            sd[i_scope] = undefined_statistic;
            rmse[i_scope] = undefined_statistic;
            if (count == 0)
                continue;
            bias[i_scope] = std::accumulate(vec_values.begin(), vec_values.end(), 0.) / count;
            double residual_square_sum = 0.;
            double centered_square_sum = 0.;
            for (double value : vec_values) {
                residual_square_sum += value * value;
                const double centered_residual = value - bias[i_scope];
                centered_square_sum += centered_residual * centered_residual;
            }
            rmse[i_scope] = std::sqrt(residual_square_sum / count);
            if (count > 1)
                sd[i_scope] = std::sqrt(centered_square_sum / (count - 1));
        }
        if (t_comparison.Fill() < 0) {
            std::cerr << "无法写入对照统计，格 " << cell << '\n';
            return;
        }
    }

    // ===== 4. 保存每格一行的电荷残差对照 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建对照文件：" << output_file << '\n';
        return;
    }
    output.mkdir("data")->cd();
    TNamed("global_reconstruction_file", global_gls_file).Write();
    TNamed("local_reconstruction_directory", regions_directory).Write();
    TNamed("readout_mode", mode_name).Write();
    TNamed("definition", "按本格验证事例号从全局结果取出同一批 Q-ne，每格一行，单位为电子。"
                         "SD 使用样本标准差，RMSE 为残差平方均值的平方根。"
                         "单事例格的 SD 未定义，空格只保留计数。").Write();
    if (t_comparison.Write() <= 0 || output.TestBit(TFile::kWriteError))
        std::cerr << "无法保存电荷对照：" << output_file << '\n';
}
