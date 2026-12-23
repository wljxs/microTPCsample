#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>
#include <iostream>
#include <string>
#include <vector>
#include <TSystem.h>

// 输入约定：resultFiles 为同一批事例的两个或更多独立方法结果（各自含 data/solve_status、
// data/method_name、data/prepared_file、data/charges、data/summary）；按 prepared_file 与 event
// 校验各方法事例序列一致，汇总写出 data/compare_status、data/method_%d 方法名与 data/summary 总表（每方法 6 行）。
void garfield_track_xy_ols_comparison_AIinit(const std::vector<std::string>& result_files,
                                              const char* output_file) {
    const int n_methods = static_cast<int>(result_files.size());
    if (n_methods < 2) {
        std::cerr << "至少需要两个独立方法结果。\n";
        return;
    }
    // ===== 1. 读取各方法结果状态、方法名并按 prepared_file 与 event 核对一致性 =====
    std::vector<std::string> method_names(n_methods);
    std::vector<std::vector<int>> event_lists(n_methods);
    std::string prepared_file;
    for (int i_method = 0; i_method < n_methods; ++i_method) {
        TFile result(result_files[i_method].c_str(), "READ");
        const auto* status = result.Get<TNamed>("data/solve_status");
        const auto* method_key = result.Get<TNamed>("data/method_name");
        const auto* prepared_key = result.Get<TNamed>("data/prepared_file");
        auto* charges = result.Get<TTree>("data/charges");
        auto* summary = result.Get<TTree>("data/summary");
        if (result.IsZombie() || !status || !method_key || !prepared_key || !charges || !summary ||
            std::string(status->GetTitle()) != "success") {
            std::cerr << "无法读取方法结果：" << result_files[i_method] << '\n';
            return;
        }
        method_names[i_method] = method_key->GetTitle();
        if (i_method == 0)
            prepared_file = prepared_key->GetTitle();
        else if (prepared_file != prepared_key->GetTitle()) {
            std::cerr << "方法结果对应的 prepared_file 不一致：" << result_files[i_method] << '\n';
            return;
        }
        int event = 0;
        charges->SetBranchAddress("event", &event);
        const Long64_t entries = charges->GetEntries();
        event_lists[i_method].resize(entries);
        for (Long64_t entry = 0; entry < entries; ++entry) {
            charges->GetEntry(entry);
            event_lists[i_method][entry] = event;
        }
    }
    for (int i_method = 1; i_method < n_methods; ++i_method) {
        if (event_lists[i_method] != event_lists[0]) {
            std::cerr << "方法结果事例序列不一致：" << result_files[i_method] << '\n';
            return;
        }
    }
    // ===== 2. 创建比较输出文件并汇总各方法 summary 总表 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建径迹方法比较输出：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("compare_status", "failed").Write();
    TNamed("prepared_file", prepared_file.c_str()).Write();
    TNamed("definition",
        "按 event 核对各独立方法结果事例序列一致；汇总各方法 data/summary 的 6 行统计"
        "（L0..L4 与 layer=-1 总电荷）；method 为输入文件顺序编号，方法名见 data/method_%d。").Write();
    TTree summary("summary", "独立方法汇总对比；layer=-1 为总电荷");
    int i_method = 0;
    int layer = 0;
    int count = 0;
    int fallback_count = 0;
    double bias = 0.;
    double standard_deviation = 0.;
    double rmse = 0.;
    summary.Branch("method", &i_method);
    summary.Branch("layer", &layer);
    summary.Branch("count", &count);
    summary.Branch("bias", &bias);
    summary.Branch("std", &standard_deviation);
    summary.Branch("rmse", &rmse);
    summary.Branch("fallback_count", &fallback_count);
    for (int input = 0; input < n_methods; ++input) {
        TFile result(result_files[input].c_str(), "READ");
        auto* method_summary = result.Get<TTree>("data/summary");
        int input_method = 0;
        int input_layer = 0;
        int input_count = 0;
        int input_fallback = 0;
        double input_bias = 0.;
        double input_std = 0.;
        double input_rmse = 0.;
        method_summary->SetBranchAddress("method", &input_method);
        method_summary->SetBranchAddress("layer", &input_layer);
        method_summary->SetBranchAddress("count", &input_count);
        method_summary->SetBranchAddress("bias", &input_bias);
        method_summary->SetBranchAddress("std", &input_std);
        method_summary->SetBranchAddress("rmse", &input_rmse);
        method_summary->SetBranchAddress("fallback_count", &input_fallback);
        for (Long64_t row = 0; row < method_summary->GetEntries(); ++row) {
            method_summary->GetEntry(row);
            i_method = input;
            layer = input_layer;
            count = input_count;
            bias = input_bias;
            standard_deviation = input_std;
            rmse = input_rmse;
            fallback_count = input_fallback;
            summary.Fill();
        }
    }
    data->cd();
    for (int input = 0; input < n_methods; ++input)
        TNamed(Form("method_%d", input), method_names[input].c_str()).Write();
    TParameter<int>("method_count", n_methods).Write();
    summary.Write();
    data->cd();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存径迹方法比较输出：" << output_file << '\n';
        return;
    }
    TNamed("compare_status", "success").Write("", TObject::kOverwrite);
}
