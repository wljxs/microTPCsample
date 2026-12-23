#include "../RegionFileSearch_AIinit.h"

#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

// 输入为 singleelectron 同一读出模式的全局 GLS 结果和分格验证文件。
// 每格 validation.root 读取 modes/<mode>/validation 的 event（int）。
// 全局结果读取 data/<mode>/events 的 event（int）和 charge_residual（double）。
// regions_directory 下至少有一个 y/x 或 z/y/x 格目录，格目录的相对路径用作格号。
// 两边事例集合相同。事例号为样本内唯一的非负整数，可直接作为数组下标，允许有空号。
// 直接汇总已保存的 Q-ne，单位为电子。结果文件用 CREATE 写入。
void garfield_grid_charge_summary_AIinit(const char* global_gls_file, const char* regions_directory,
                                         const char* summary_file, const char* mode_name = "X_center") {
    // ===== 1. 从分格验证文件读取事例到格号的对应关系 =====
    std::vector<TString> vec_cell_directories;
    // 递归找出 validation.root，用所在目录的相对路径作为格号。
    RegionFiles::find_directories(regions_directory, "validation.root", vec_cell_directories);
    std::vector<TString> vec_cell_paths;
    for (const auto& region_directory : vec_cell_directories)
        vec_cell_paths.push_back(RegionFiles::relative_path(regions_directory, region_directory));
    std::sort(vec_cell_paths.begin(), vec_cell_paths.end());
    std::vector<std::size_t> vec_cell_index_by_event; // 下标是事例号，存的是该事例在 vec_cell_paths 中的格子下标。
    const TString validation_tree_name = TString::Format("modes/%s/validation", mode_name);
    for (std::size_t i_cell = 0; i_cell < vec_cell_paths.size(); ++i_cell) {
        const TString validation_file = TString::Format("%s/%s/validation.root", regions_directory, vec_cell_paths[i_cell].Data());
        TFile input(validation_file, "READ");
        if (input.IsZombie())
            throw std::runtime_error(Form("无法打开分格验证文件：%s", validation_file.Data()));

        auto* validation = input.Get<TTree>(validation_tree_name);
        int event_id = 0;
        // 分格只需事例号，关闭波形等其他分支。
        validation->SetBranchStatus("*", 0);
        validation->SetBranchStatus("event", 1);
        validation->SetBranchAddress("event", &event_id);
        const Long64_t n_cell_events = validation->GetEntries();
        for (Long64_t i_evt = 0; i_evt < n_cell_events; ++i_evt) {
            if (validation->GetEntry(i_evt) <= 0)
                throw std::runtime_error(Form("无法读取分格验证事例：%s", validation_file.Data()));
            const std::size_t required_size = static_cast<std::size_t>(event_id) + 1;
            if (vec_cell_index_by_event.size() < required_size)
                vec_cell_index_by_event.resize(required_size);
            vec_cell_index_by_event[event_id] = i_cell;
        }
        validation->ResetBranchAddresses();
    }

    // ===== 2. 一次遍历全局结果，将已有电荷残差记入对应格 =====
    TFile global_input(global_gls_file, "READ");
    if (global_input.IsZombie())
        throw std::runtime_error("无法打开全局重建文件：" + std::string(global_gls_file));

    auto* global_events = global_input.Get<TTree>(Form("data/%s/events", mode_name));
    int event_id = 0;
    double charge_residual = 0.;
    // 【定义】vec_charge_residuals_by_cell 每格保存匹配事例的 Q-ne，单位为电子，格子顺序与 vec_cell_paths 相同。
    std::vector<std::vector<double>> vec_charge_residuals_by_cell(vec_cell_paths.size());
    global_events->SetBranchStatus("*", 0);
    global_events->SetBranchStatus("event", 1);
    global_events->SetBranchStatus("charge_residual", 1);
    global_events->SetBranchAddress("event", &event_id);
    global_events->SetBranchAddress("charge_residual", &charge_residual);
    const Long64_t n_global_events = global_events->GetEntries();
    for (Long64_t i_evt = 0; i_evt < n_global_events; ++i_evt) {
        if (global_events->GetEntry(i_evt) <= 0)
            throw std::runtime_error("无法读取全局重建事例：" + std::to_string(i_evt));
        if (!std::isfinite(charge_residual))
            throw std::runtime_error("全局电荷残差无效：" + std::to_string(event_id));

        const std::size_t i_cell = vec_cell_index_by_event[event_id];
        vec_charge_residuals_by_cell[i_cell].push_back(charge_residual);
    }
    global_events->ResetBranchAddresses();

    // ===== 3. 保存格内样本数和电荷残差统计 =====
    gSystem->mkdir(gSystem->DirName(summary_file), true);
    TFile output(summary_file, "CREATE");
    if (output.IsZombie())
        throw std::runtime_error("无法创建汇总文件：" + std::string(summary_file));

    output.mkdir("data")->cd();
    TTree t_summary("summary", "Global GLS charge residual by cell; charge in electrons");
    std::string cell_path;
    Long64_t n_events = 0;
    double charge_bias = 0., charge_sd = 0., charge_rmse = 0.;
    t_summary.Branch("cell", &cell_path);
    t_summary.Branch("count", &n_events);
    t_summary.Branch("bias", &charge_bias);
    t_summary.Branch("sd", &charge_sd);
    t_summary.Branch("rmse", &charge_rmse);
    const double undefined_statistic = std::numeric_limits<double>::quiet_NaN();
    for (std::size_t i_cell = 0; i_cell < vec_cell_paths.size(); ++i_cell) {
        cell_path = vec_cell_paths[i_cell].Data();
        const auto& vec_residuals = vec_charge_residuals_by_cell[i_cell];
        n_events = vec_residuals.size();
        charge_bias = undefined_statistic;
        charge_sd = undefined_statistic;
        charge_rmse = undefined_statistic;
        if (n_events > 0) {
            charge_bias = std::accumulate(vec_residuals.begin(), vec_residuals.end(), 0.) / n_events;
            double residual_square_sum = 0.;
            double centered_square_sum = 0.;
            for (double value : vec_residuals) {
                residual_square_sum += value * value;
                const double centered_residual = value - charge_bias;
                centered_square_sum += centered_residual * centered_residual;
            }
            charge_rmse = std::sqrt(residual_square_sum / n_events);
            if (n_events > 1)
                charge_sd = std::sqrt(centered_square_sum / (n_events - 1));
        }
        if (t_summary.Fill() < 0)
            throw std::runtime_error("写入分格汇总失败：" + cell_path);
    }
    t_summary.Write();
    TNamed("reconstruction_file", global_gls_file).Write();
    TNamed("regions_directory", regions_directory).Write();
    TNamed("readout_mode", mode_name).Write();
    TNamed("definition", "按格汇总已有全局 GLS 的 Q-ne。SD 为样本标准差，RMSE 为残差平方均值的平方根。"
                         "单位为电子。空格只保留计数，单事例格的 SD 未定义。").Write();
}
