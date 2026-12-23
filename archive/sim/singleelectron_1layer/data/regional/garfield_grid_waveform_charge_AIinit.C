#include "RegionFileSearch_AIinit.h"

#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

// 分格目录含同批事例的 ne_total.root 与 reconstruction.root。全局文件含这些事例，
// event 在样本内唯一且非负。source_regions 记录可重算的训练、验证输入。
void garfield_grid_waveform_charge_AIinit(const char* analyzed_regions, const char* global_residual_file,
                                         const char* global_gls_file, const char* source_regions,
                                         const char* output_file) {
    // ===== 1. 读取各格的波形统计和本格 GLS 残差 =====
    constexpr int kSamples = 28;
    struct Cell {
        std::string name;
        int z = 0, y = 0, x = 0;
        Long64_t count = 0;
        double vec_observed[kSamples]{}, vec_local_prediction[kSamples]{}, vec_local_residual[kSamples]{};
        double vec_global_residual[kSamples]{}, vec_local_sd[kSamples]{}, mat_vwave_after_gls[kSamples][kSamples]{};
        double observed_peak = 0., observed_integral = 0., response_integral = 0.;
        double residual_integral = 0., bias_rms = 0., residual_sd = 0., waveform_rmse = 0.;
        double mean_ne = 0., ne_sd = 0.;
        double global_relative_bias = 0., local_relative_bias = 0.;
    };
    struct Event {
        int cell = -1;
        bool is_matched_global = false;
        double local_charge_residual = 0., global_charge_residual = 0.;
    };
    std::vector<TString> vec_directories;
    RegionFiles::find_directories(analyzed_regions, "ne_total.root", vec_directories);
    std::sort(vec_directories.begin(), vec_directories.end());
    if (vec_directories.empty()) {
        std::cerr << "没有找到逐格总波形结果：" << analyzed_regions << '\n';
        return;
    }

    std::vector<Cell> vec_cells;
    std::vector<Event> vec_events_by_id;
    int event_id = 0, ne_value = 0;
    double local_charge_residual = 0.;
    for (const auto& cell_directory : vec_directories) {
        Cell cell;
        cell.name = RegionFiles::relative_path(analyzed_regions, cell_directory).Data();
        if (std::sscanf(cell.name.c_str(), "z%d/y%d/x%d", &cell.z, &cell.y, &cell.x) != 3 &&
            std::sscanf(cell.name.c_str(), "y%d/x%d", &cell.y, &cell.x) != 2) {
            std::cerr << "无法识别格号：" << cell.name << '\n';
            return;
        }
        TFile ne(TString::Format("%s/ne_total.root", cell_directory.Data()), "READ");
        TFile gls(TString::Format("%s/reconstruction.root", cell_directory.Data()), "READ");
        TFile calibration(TString::Format("%s/calibration.root", cell_directory.Data()), "READ");
        const auto* vec_observed = ne.Get<TVectorD>("data/X_center/mean_observed");
        const auto* prediction = ne.Get<TVectorD>("data/X_center/mean_predicted");
        const auto* residual = ne.Get<TVectorD>("data/X_center/mean_residual");
        const auto* Vwave = ne.Get<TMatrixD>("data/X_center/Vwave_validation");
        const auto* mat_vwave_after_gls = gls.Get<TMatrixD>("data/X_center/Vwave_after_fit");
        const auto* response = calibration.Get<TVectorD>("data/X_center/unit_ne_response");
        const auto* rmse = ne.Get<TParameter<double>>("data/X_center/waveform_rmse");
        auto* events = gls.Get<TTree>("data/X_center/events");
        auto* residual_events = ne.Get<TTree>("data/X_center/events");
        if (!vec_observed || !prediction || !residual || !Vwave || !mat_vwave_after_gls || !response || !rmse || !events ||
            !residual_events || events->GetEntries() != residual_events->GetEntries() || events->GetEntries() < 2) {
            std::cerr << "无法读取完整分格诊断数据：" << cell.name << '\n';
            return;
        }
        for (int i_t = 0; i_t < kSamples; ++i_t) {
            cell.vec_observed[i_t] = (*vec_observed)[i_t];
            cell.vec_local_prediction[i_t] = (*prediction)[i_t];
            cell.vec_local_residual[i_t] = (*residual)[i_t];
            cell.vec_local_sd[i_t] = std::sqrt((*Vwave)(i_t, i_t));
            for (int i_t2 = 0; i_t2 < kSamples; ++i_t2)
                cell.mat_vwave_after_gls[i_t][i_t2] = (*mat_vwave_after_gls)(i_t, i_t2);
        }
        cell.observed_peak = std::max(std::abs(vec_observed->Min()), std::abs(vec_observed->Max()));
        cell.observed_integral = 25. * vec_observed->Sum();
        cell.response_integral = 25. * response->Sum();
        cell.residual_integral = 25. * residual->Sum();
        cell.bias_rms = std::sqrt(residual->GetSub(1, 27).Norm2Sqr() / 27.);
        cell.residual_sd = std::sqrt(TVectorD(TMatrixDDiag_const(*Vwave)).GetSub(1, 27).Sum() / 27.);
        cell.waveform_rmse = rmse->GetVal();
        events->SetBranchStatus("*", 0);
        events->SetBranchStatus("event", 1);
        events->SetBranchStatus("ne", 1);
        events->SetBranchStatus("charge_residual", 1);
        events->SetBranchAddress("event", &event_id);
        events->SetBranchAddress("ne", &ne_value);
        events->SetBranchAddress("charge_residual", &local_charge_residual);
        cell.count = events->GetEntries();
        const int new_cell_index = vec_cells.size();
        double sum_ne = 0., sum_ne2 = 0.;
        for (Long64_t i_evt = 0; i_evt < cell.count; ++i_evt) {
            if (events->GetEntry(i_evt) <= 0 || event_id < 0) {
                std::cerr << "无法读取本格 GLS 事例：" << cell.name << '\n';
                return;
            }
            if (static_cast<std::size_t>(event_id) >= vec_events_by_id.size())
                vec_events_by_id.resize(static_cast<std::size_t>(event_id) + 1);
            auto& event = vec_events_by_id[event_id];
            if (event.cell >= 0) {
                std::cerr << "分格事例重复：" << event_id << '\n';
                return;
            }
            event.cell = new_cell_index;
            event.local_charge_residual = local_charge_residual;
            sum_ne += ne_value;
            sum_ne2 += double(ne_value) * ne_value;
        }
        cell.mean_ne = sum_ne / cell.count;
        cell.ne_sd = std::sqrt((sum_ne2 - cell.mean_ne * sum_ne) / (cell.count - 1));
        vec_cells.push_back(cell);
    }

    // ===== 2. 一次读取全局结果，按事例号回填同一格 =====
    TFile global_residual_input(global_residual_file, "READ"), global_gls_input(global_gls_file, "READ");
    auto* residuals = global_residual_input.Get<TTree>("data/X_center/events");
    auto* charges = global_gls_input.Get<TTree>("data/X_center/events");
    if (!residuals || !charges || residuals->GetEntries() != charges->GetEntries()) {
        std::cerr << "无法配对全局残差和电荷结果。\n";
        return;
    }
    int gls_event = 0;
    double waveform_residual[kSamples]{}, global_charge_residual = 0.;
    residuals->SetBranchStatus("*", 0);
    residuals->SetBranchStatus("event", 1);
    residuals->SetBranchStatus("waveform_residual", 1);
    residuals->SetBranchAddress("event", &event_id);
    residuals->SetBranchAddress("waveform_residual", waveform_residual);
    charges->SetBranchStatus("*", 0);
    charges->SetBranchStatus("event", 1);
    charges->SetBranchStatus("charge_residual", 1);
    charges->SetBranchAddress("event", &gls_event);
    charges->SetBranchAddress("charge_residual", &global_charge_residual);
    for (Long64_t i_evt = 0; i_evt < charges->GetEntries(); ++i_evt) {
        if (residuals->GetEntry(i_evt) <= 0 || charges->GetEntry(i_evt) <= 0 || event_id != gls_event) {
            std::cerr << "全局事例无法一一配对，条目 " << i_evt << '\n';
            return;
        }
        if (event_id < 0 || static_cast<std::size_t>(event_id) >= vec_events_by_id.size() || vec_events_by_id[event_id].cell < 0)
            continue;
        auto& event = vec_events_by_id[event_id];
        if (event.is_matched_global) {
            std::cerr << "全局事例重复：" << event_id << '\n';
            return;
        }
        event.is_matched_global = true;
        event.global_charge_residual = global_charge_residual;
        auto& cell = vec_cells[event.cell];
        for (int i_t = 0; i_t < kSamples; ++i_t)
            cell.vec_global_residual[i_t] += waveform_residual[i_t];
    }
    for (std::size_t i_evt = 0; i_evt < vec_events_by_id.size(); ++i_evt) {
        if (vec_events_by_id[i_evt].cell >= 0 && !vec_events_by_id[i_evt].is_matched_global) {
            std::cerr << "全局结果缺少事例：" << i_evt << '\n';
            return;
        }
    }

    // ===== 3. 保存逐格波形与每条事例的电荷残差 =====
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建逐格波形和电荷汇总：" << output_file << '\n';
        return;
    }
    output.mkdir("data")->cd();
    TTree cell_tree("cells", "逐格验证波形统计和本格 GLS 回代协方差");
    Cell cell;
    cell_tree.Branch("cell", &cell.name);
    cell_tree.Branch("z", &cell.z);
    cell_tree.Branch("y", &cell.y);
    cell_tree.Branch("x", &cell.x);
    cell_tree.Branch("count", &cell.count);
    cell_tree.Branch("mean_observed", cell.vec_observed, "mean_observed[28]/D");
    cell_tree.Branch("local_prediction", cell.vec_local_prediction, "local_prediction[28]/D");
    cell_tree.Branch("local_residual", cell.vec_local_residual, "local_residual[28]/D");
    cell_tree.Branch("global_residual", cell.vec_global_residual, "global_residual[28]/D");
    cell_tree.Branch("local_sd", cell.vec_local_sd, "local_sd[28]/D");
    cell_tree.Branch("Vwave_after_gls", cell.mat_vwave_after_gls[0], "Vwave_after_gls[28][28]/D");
    cell_tree.Branch("observed_peak", &cell.observed_peak);
    cell_tree.Branch("observed_integral", &cell.observed_integral);
    cell_tree.Branch("response_integral", &cell.response_integral);
    cell_tree.Branch("residual_integral", &cell.residual_integral);
    cell_tree.Branch("bias_rms", &cell.bias_rms);
    cell_tree.Branch("residual_sd", &cell.residual_sd);
    cell_tree.Branch("waveform_rmse", &cell.waveform_rmse);
    cell_tree.Branch("mean_ne", &cell.mean_ne);
    cell_tree.Branch("ne_sd", &cell.ne_sd);
    cell_tree.Branch("global_relative_bias", &cell.global_relative_bias);
    cell_tree.Branch("local_relative_bias", &cell.local_relative_bias);
    for (const auto& cell_row : vec_cells) {
        cell = cell_row;
        for (double& value : cell.vec_global_residual)
            value /= cell.count;
        // 【定义】相对偏差以 25–675 ns 的平均残差 RMS 除以完整观察均值波形的绝对峰值。
        const TVectorD vec_global_bias(kSamples - 1, cell.vec_global_residual + 1);
        const double invalid_ratio = std::numeric_limits<double>::quiet_NaN();
        cell.global_relative_bias = cell.observed_peak > 0. ? std::sqrt(vec_global_bias.Norm2Sqr() / 27.) / cell.observed_peak : invalid_ratio;
        cell.local_relative_bias = cell.observed_peak > 0. ? cell.bias_rms / cell.observed_peak : invalid_ratio;
        cell_tree.Fill();
    }
    TTree events("charge_events", "按验证事例号配对的全局和本格 Q-ne，单位为电子");
    int cell_index = 0;
    events.Branch("cell_index", &cell_index);
    events.Branch("event", &event_id);
    events.Branch("local_charge_residual", &local_charge_residual);
    events.Branch("global_charge_residual", &global_charge_residual);
    for (std::size_t i_evt = 0; i_evt < vec_events_by_id.size(); ++i_evt) {
        const auto& event = vec_events_by_id[i_evt];
        if (event.cell < 0)
            continue;
        cell_index = event.cell;
        event_id = i_evt;
        local_charge_residual = event.local_charge_residual;
        global_charge_residual = event.global_charge_residual;
        events.Fill();
    }
    if (cell_tree.Write() <= 0 || events.Write() <= 0)
        std::cerr << "无法完整保存逐格波形和电荷汇总：" << output_file << '\n';
    TNamed("source_regions", source_regions).Write();
    TNamed("global_residual_file", global_residual_file).Write();
    TNamed("global_gls_file", global_gls_file).Write();
    TNamed("definition", "同批验证事例以 event 配对。波形残差为观测减真值预测；电荷残差为 Q-ne。").Write();
}
