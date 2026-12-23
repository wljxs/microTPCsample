#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

// fixed_file 为 10×10 雪崩库的 grid_waveform_charge.root，含全部同方差验证事例及库格。
// study_directory 下 global/ 和 regions/yN/xN/ 保存异方差模型及验证。失败的文件保留其状态。
void garfield_library_gls_heteroscedastic_summary_AIinit(const char* fixed_file, const char* study_directory,
                                                         const char* output_file) {
    // ===== 1. 读取各格名单和同方差逐事例结果 =====
    TFile fixed_input(fixed_file, "READ");
    auto* fixed_cells = fixed_input.Get<TTree>("data/cells");
    auto* fixed_events = fixed_input.Get<TTree>("data/charge_events");
    if (!fixed_cells || !fixed_events) {
        std::cerr << "无法读取同方差 GLS 逐格结果：" << fixed_file << '\n';
        return;
    }
    struct Cell {
        int x = 0, y = 0, fitted_bins = 0, failed_event = -1;
        Long64_t count = 0, global_count = 0, local_count = 0;
        std::string status, reason;
    };
    struct ResidualStats {
        Long64_t count = 0;
        double sum = 0., squares = 0.;
        void add(double residual_value) {
            ++count;
            sum += residual_value;
            squares += residual_value * residual_value;
        }
    };
    struct Event {
        int cell_index = -1;
        double fixed_global = 0., fixed_local = 0.;
        double hetero_global = std::numeric_limits<double>::quiet_NaN();
        double hetero_local = std::numeric_limits<double>::quiet_NaN();
    };
    Cell cell;
    fixed_cells->SetBranchAddress("x", &cell.x);
    fixed_cells->SetBranchAddress("y", &cell.y);
    std::vector<Cell> vec_cells;
    for (Long64_t i_evt = 0; i_evt < fixed_cells->GetEntries(); ++i_evt) {
        if (fixed_cells->GetEntry(i_evt) <= 0)
            return;
        vec_cells.push_back(cell);
    }
    fixed_cells->ResetBranchAddresses();

    int event_id = 0;
    Event event_row;
    std::vector<Event> vec_events;
    fixed_events->SetBranchAddress("event", &event_id);
    fixed_events->SetBranchAddress("cell_index", &event_row.cell_index);
    fixed_events->SetBranchAddress("global_charge_residual", &event_row.fixed_global);
    fixed_events->SetBranchAddress("local_charge_residual", &event_row.fixed_local);
    for (Long64_t i_evt = 0; i_evt < fixed_events->GetEntries(); ++i_evt) {
        if (fixed_events->GetEntry(i_evt) <= 0)
            return;
        if (static_cast<std::size_t>(event_id) >= vec_events.size())
            vec_events.resize(static_cast<std::size_t>(event_id) + 1);
        vec_events[event_id] = event_row;
        ++vec_cells[event_row.cell_index].count;
    }
    fixed_events->ResetBranchAddresses();

    // ===== 2. 逐范围读取已保存的重建电荷残差和实际求解状态 =====
    const TString study(study_directory);
    Cell global_cell;
    for (int i_cell = -1; i_cell < static_cast<int>(vec_cells.size()); ++i_cell) {
        const bool is_global = i_cell == -1;
        Cell& result = is_global ? global_cell : vec_cells[i_cell];
        const TString directory = is_global
            ? TString::Format("%s/global", study.Data())
            : TString::Format("%s/regions/y%d/x%d", study.Data(), result.y, result.x);
        TFile model(TString::Format("%s/model.root", directory.Data()), "READ");
        const auto* fit_status = model.Get<TNamed>("data/X_center/solve_status");
        if (!fit_status) {
            result.status = "missing_model";
            continue;
        }
        if (auto* bins_tree = model.Get<TTree>("data/X_center/charge_bins"))
            result.fitted_bins = bins_tree->GetEntries();
        if (TString(fit_status->GetTitle()) != "success") {
            result.status = "training_failed";
            if (const auto* reason_named = model.Get<TNamed>("data/X_center/failure_reason"))
                result.reason = reason_named->GetTitle();
            continue;
        }
        TFile validation(TString::Format("%s/reconstruction.root", directory.Data()), "READ");
        const auto* status = validation.Get<TNamed>("data/X_center/solve_status");
        if (!status) {
            result.status = "missing_validation";
            continue;
        }
        result.status = TString(status->GetTitle()) == "success" ? "success" : "validation_failed";
        if (const auto* reason_named = validation.Get<TNamed>("data/X_center/failure_reason"))
            result.reason = reason_named->GetTitle();
        if (const auto* failed_event = validation.Get<TParameter<int>>("data/X_center/failed_event"))
            result.failed_event = failed_event->GetVal();
        // 验证达到更新上限时，宏会保存之前已经收敛的事例。保留这些事例及本范围的失败状态。
        auto* events_tree = validation.Get<TTree>("data/X_center/events");
        if (!events_tree)
            continue;
        double residual_value = 0.;
        events_tree->SetBranchAddress("event", &event_id);
        events_tree->SetBranchAddress("charge_residual", &residual_value);
        for (Long64_t i_evt = 0; i_evt < events_tree->GetEntries(); ++i_evt) {
            if (events_tree->GetEntry(i_evt) <= 0 || !std::isfinite(residual_value) ||
                static_cast<std::size_t>(event_id) >= vec_events.size() || vec_events[event_id].cell_index < 0 ||
                (!is_global && vec_events[event_id].cell_index != i_cell)) {
                std::cerr << "重建事例与同方差数据不一致：" << directory.Data() << "，事例 " << event_id << '\n';
                return;
            }
            Event& match = vec_events[event_id];
            if (is_global) {
                match.hetero_global = residual_value;
                ++vec_cells[match.cell_index].global_count;
                ++global_cell.global_count;
            } else {
                match.hetero_local = residual_value;
                ++result.local_count;
            }
        }
        events_tree->ResetBranchAddresses();
    }

    // ===== 3. 集中保存配对残差和每格覆盖情况 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建异方差 GLS 汇总文件：" << output_file << '\n';
        return;
    }
    output.mkdir("data")->cd();
    constexpr int kGlobalFixed = 0, kGlobalHetero = 1, kLocalFixed = 2, kLocalHetero = 3;
    // 每组固定和异方差使用相同事例。四种方法共同的交集另计。
    using ScopeStats = std::array<ResidualStats, 4>;
    std::vector<ScopeStats> vec_by_cell(vec_cells.size());
    ScopeStats stats_totals{}, stats_common{};
    for (const auto& match : vec_events) {
        if (match.cell_index < 0)
            continue;
        auto& cell_stats = vec_by_cell[match.cell_index];
        if (std::isfinite(match.hetero_global)) {
            cell_stats[kGlobalFixed].add(match.fixed_global);
            cell_stats[kGlobalHetero].add(match.hetero_global);
            stats_totals[kGlobalFixed].add(match.fixed_global);
            stats_totals[kGlobalHetero].add(match.hetero_global);
        }
        if (std::isfinite(match.hetero_local)) {
            cell_stats[kLocalFixed].add(match.fixed_local);
            cell_stats[kLocalHetero].add(match.hetero_local);
            stats_totals[kLocalFixed].add(match.fixed_local);
            stats_totals[kLocalHetero].add(match.hetero_local);
        }
        if (std::isfinite(match.hetero_global) && std::isfinite(match.hetero_local)) {
            stats_common[kGlobalFixed].add(match.fixed_global);
            stats_common[kGlobalHetero].add(match.hetero_global);
            stats_common[kLocalFixed].add(match.fixed_local);
            stats_common[kLocalHetero].add(match.hetero_local);
        }
    }
    constexpr const char* kMethods[] = {"global_fixed", "global_heteroscedastic", "local_fixed", "local_heteroscedastic"};
    std::string method_name;
    int stat_x = 0, stat_y = 0;
    Long64_t count = 0;
    double bias = 0., sd = 0., rmse = 0.;
    TTree t_statistics("statistics", "x/y=-1 各方法配对，x/y=-2 四种方法的共同事例；单位为电子");
    t_statistics.Branch("x", &stat_x);
    t_statistics.Branch("y", &stat_y);
    t_statistics.Branch("method", &method_name);
    t_statistics.Branch("count", &count);
    t_statistics.Branch("bias", &bias);
    t_statistics.Branch("sd", &sd);
    t_statistics.Branch("rmse", &rmse);
    for (int i_cell = -2; i_cell < static_cast<int>(vec_cells.size()); ++i_cell) {
        const auto& cell_stats = i_cell >= 0 ? vec_by_cell[i_cell] : (i_cell == -1 ? stats_totals : stats_common);
        stat_x = i_cell >= 0 ? vec_cells[i_cell].x : i_cell;
        stat_y = i_cell >= 0 ? vec_cells[i_cell].y : i_cell;
        for (int i_method = 0; i_method < 4; ++i_method) {
            method_name = kMethods[i_method];
            const auto& values = cell_stats[i_method];
            count = values.count;
            const double missing_value = std::numeric_limits<double>::quiet_NaN();
            bias = count > 0 ? values.sum / count : missing_value;
            sd = count > 1 ? std::sqrt(std::max(0., (values.squares - count * bias * bias) / (count - 1))) : missing_value;
            rmse = count > 0 ? std::sqrt(values.squares / count) : missing_value;
            t_statistics.Fill();
        }
    }
    TTree t_cells("cells", "库格的训练档数和验证覆盖情况");
    t_cells.Branch("x", &cell.x);
    t_cells.Branch("y", &cell.y);
    t_cells.Branch("count", &cell.count);
    t_cells.Branch("fitted_bins", &cell.fitted_bins);
    t_cells.Branch("global_count", &cell.global_count);
    t_cells.Branch("local_count", &cell.local_count);
    t_cells.Branch("local_status", &cell.status);
    t_cells.Branch("local_failure_reason", &cell.reason);
    t_cells.Branch("local_failed_event", &cell.failed_event);
    for (const auto& value : vec_cells) {
        cell = value;
        t_cells.Fill();
    }
    TTree t_events("events", "固定和异方差 GLS 的逐事例 Q−ne，单位为电子");
    t_events.Branch("event", &event_id);
    t_events.Branch("cell_index", &event_row.cell_index);
    t_events.Branch("fixed_global_residual", &event_row.fixed_global);
    t_events.Branch("fixed_local_residual", &event_row.fixed_local);
    t_events.Branch("heteroscedastic_global_residual", &event_row.hetero_global);
    t_events.Branch("heteroscedastic_local_residual", &event_row.hetero_local);
    for (std::size_t id = 0; id < vec_events.size(); ++id) {
        event_row = vec_events[id];
        if (event_row.cell_index < 0)
            continue;
        event_id = id;
        t_events.Fill();
    }
    TNamed("fixed_results_file", fixed_file).Write();
    TNamed("study_directory", study_directory).Write();
    TNamed("global_status", global_cell.status.c_str()).Write();
    TNamed("global_failure_reason", global_cell.reason.c_str()).Write();
    TParameter<int>("global_failed_event", global_cell.failed_event).Write();
    TParameter<int>("global_fitted_bins", global_cell.fitted_bins).Write();
    TParameter<Long64_t>("global_converged_events", global_cell.global_count).Write();
    TNamed("definition", "异方差和同方差按 event 配对。缺少异方差重建的事例用 NaN。"
                         "保留已收敛事例和每格的求解状态，比较时每组使用同一批事例。"
                         "训练、验证沿用新版单层异方差 GLS 的方法和数值条件。").Write();
    if (t_cells.Write() <= 0 || t_events.Write() <= 0 || t_statistics.Write() <= 0 || output.TestBit(TFile::kWriteError))
        std::cerr << "无法保存异方差 GLS 汇总：" << output_file << '\n';
}
