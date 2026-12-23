#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>
#include <TVectorD.h>
#include <iostream>
#include <string>
#include <vector>

// 输入约定：result_files 为同一批验证事例的两个或更多独立方法结果（各自含 data/solve_status、
// data/method_name、data/prepared_file、data/events、data/summary 向量与 data/fallback_count）；
// 按 prepared_file 与 event 序列核对各方法一致，汇总写出 data/compare_status、data/method_%d 方法名与
// data/summary 总表（每方法 1 行：emission/crosstalk/total 的 bias、sd、rmse 与 fallback_count）。
void garfield_five_layer_xy_ols_comparison_AIinit(const std::vector<std::string>& result_files,
                                                  const char* output_file) {
    const int n_methods = static_cast<int>(result_files.size());
    if (n_methods < 2) {
        std::cerr << "至少需要两个独立方法结果。\n";
        return;
    }
    // ===== 1. 读取各方法结果状态、方法名并按 prepared_file 与 event 核对一致性 =====
    std::vector<std::string> vec_method_names(n_methods);
    std::string prepared_file;
    std::vector<int> vec_reference_events;
    Long64_t event_count = 0;
    std::vector<Long64_t> vec_fallback_counts;
    const char* kMetricNames[] = {"emit_bias", "emit_sd", "emit_rmse", "crosstalk_bias", "crosstalk_sd",
                                 "crosstalk_rmse", "total_bias", "total_sd", "total_rmse"};
    std::vector<double> vec_metric_values[9];
    for (int method_index = 0; method_index < n_methods; ++method_index) {
        TFile result_input(result_files[method_index].c_str(), "READ");
        const auto* status_named = result_input.Get<TNamed>("data/solve_status");
        const auto* method_named = result_input.Get<TNamed>("data/method_name");
        const auto* prepared_named = result_input.Get<TNamed>("data/prepared_file");
        auto* events_tree = result_input.Get<TTree>("data/events");
        const auto* fallback_param = result_input.Get<TParameter<Long64_t>>("data/fallback_count");
        if (result_input.IsZombie() || !status_named || !method_named || !prepared_named || !events_tree || !fallback_param ||
            std::string(status_named->GetTitle()) != "success") {
            std::cerr << "无法读取方法结果：" << result_files[method_index] << '\n';
            return;
        }
        if (method_index == 0)
            prepared_file = prepared_named->GetTitle();
        else if (prepared_file != prepared_named->GetTitle()) {
            std::cerr << "方法结果对应的 prepared_file 不一致：" << result_files[method_index] << '\n';
            return;
        }
        vec_method_names[method_index] = method_named->GetTitle();
        int event = 0;
        events_tree->SetBranchAddress("event", &event);
        const Long64_t entry_count = events_tree->GetEntries();
        std::vector<int> vec_event_ids(entry_count);
        for (Long64_t i_evt = 0; i_evt < entry_count; ++i_evt) {
            events_tree->GetEntry(i_evt);
            vec_event_ids[i_evt] = event;
        }
        if (method_index == 0) {
            vec_reference_events = vec_event_ids;
            event_count = entry_count;
        } else if (vec_event_ids != vec_reference_events) {
            std::cerr << "方法结果事例序列不一致：" << result_files[method_index] << '\n';
            return;
        }
        for (int i_metric = 0; i_metric < 9; ++i_metric) {
            const auto* vec_values = result_input.Get<TVectorD>(TString::Format("data/%s", kMetricNames[i_metric]));
            if (!vec_values || vec_values->GetNoElements() < 1) {
                std::cerr << "缺少方法统计向量 " << kMetricNames[i_metric] << "：" << result_files[method_index]
                          << '\n';
                return;
            }
            vec_metric_values[i_metric].push_back((*vec_values)(0));
        }
        vec_fallback_counts.push_back(fallback_param->GetVal());
    }
    // ===== 2. 创建比较输出文件并汇总各方法 summary 总表 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建五层方法比较输出：" << output_file << '\n';
        return;
    }
    auto* data_directory = output.mkdir("data");
    data_directory->cd();
    TNamed("compare_status", "failed").Write();
    TNamed("prepared_file", prepared_file.c_str()).Write();
    TNamed("definition",
        "按 prepared_file 与 event 序列核对各独立方法结果一致；汇总各方法单电子验证的 "
        "Emit、Crosstalk、Total Bias/SD/RMSE（单位 e）与 fallback_count；method 为输入文件顺序编号，"
        "方法名见 data/method_%d。").Write();
    TTree t_summary("summary", "独立方法汇总对比；Emit/Crosstalk/Total 单位 e");
    int method_index = 0;
    int count = 0;
    Long64_t fallback_count = 0;
    double out_emit_bias = 0.;
    double out_emit_sd = 0.;
    double out_emit_rmse = 0.;
    double out_crosstalk_bias = 0.;
    double out_crosstalk_sd = 0.;
    double out_crosstalk_rmse = 0.;
    double out_total_bias = 0.;
    double out_total_sd = 0.;
    double out_total_rmse = 0.;
    t_summary.Branch("method", &method_index);
    t_summary.Branch("count", &count);
    t_summary.Branch("emit_bias", &out_emit_bias);
    t_summary.Branch("emit_sd", &out_emit_sd);
    t_summary.Branch("emit_rmse", &out_emit_rmse);
    t_summary.Branch("crosstalk_bias", &out_crosstalk_bias);
    t_summary.Branch("crosstalk_sd", &out_crosstalk_sd);
    t_summary.Branch("crosstalk_rmse", &out_crosstalk_rmse);
    t_summary.Branch("total_bias", &out_total_bias);
    t_summary.Branch("total_sd", &out_total_sd);
    t_summary.Branch("total_rmse", &out_total_rmse);
    t_summary.Branch("fallback_count", &fallback_count);
    for (int i_method = 0; i_method < n_methods; ++i_method) {
        method_index = i_method;
        count = static_cast<int>(event_count);
        out_emit_bias = vec_metric_values[0][i_method];
        out_emit_sd = vec_metric_values[1][i_method];
        out_emit_rmse = vec_metric_values[2][i_method];
        out_crosstalk_bias = vec_metric_values[3][i_method];
        out_crosstalk_sd = vec_metric_values[4][i_method];
        out_crosstalk_rmse = vec_metric_values[5][i_method];
        out_total_bias = vec_metric_values[6][i_method];
        out_total_sd = vec_metric_values[7][i_method];
        out_total_rmse = vec_metric_values[8][i_method];
        fallback_count = vec_fallback_counts[i_method];
        t_summary.Fill();
    }
    data_directory->cd();
    for (int i_method = 0; i_method < n_methods; ++i_method)
        TNamed(TString::Format("method_%d", i_method).Data(), vec_method_names[i_method].c_str()).Write();
    TParameter<int>("method_count", n_methods).Write();
    t_summary.Write();
    data_directory->cd();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存五层方法比较输出：" << output_file << '\n';
        return;
    }
    TNamed("compare_status", "success").Write("", TObject::kOverwrite);
}
