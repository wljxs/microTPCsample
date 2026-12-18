#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>
#include <TVectorD.h>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

// 输入约定：resultFiles 为同一批验证事例的两个或更多独立方法结果（各自含 data/solve_status、
// data/method_name、data/prepared_file、data/events、data/summary 向量与 data/fallback_count）；
// 按 prepared_file 与 event 序列核对各方法一致，汇总写出 data/compare_status、data/method_%d 方法名与
// data/summary 总表（每方法 1 行：emission/crosstalk/total 的 bias、sd、rmse 与 fallback_count）。
void garfield_five_layer_xy_ols_comparison_AIinit(const std::vector<std::string>& resultFiles,
                                                  const char* outputFile) {
    const int nMethods = static_cast<int>(resultFiles.size());
    if (nMethods < 2) {
        std::cerr << "至少需要两个独立方法结果。\n";
        return;
    }
    // ===== 1. 读取各方法结果状态、方法名并按 prepared_file 与 event 核对一致性 =====
    std::vector<std::string> methodNames(nMethods);
    std::string preparedFile;
    std::vector<int> referenceEvents;
    Long64_t eventCount = 0;
    std::vector<Long64_t> fallbackCounts;
    const char* metricNames[] = {"emit_bias", "emit_sd", "emit_rmse", "crosstalk_bias", "crosstalk_sd",
                                 "crosstalk_rmse", "total_bias", "total_sd", "total_rmse"};
    std::vector<double> metricValues[9];
    for (int method = 0; method < nMethods; ++method) {
        TFile result(resultFiles[method].c_str(), "READ");
        const auto* status = result.Get<TNamed>("data/solve_status");
        const auto* methodKey = result.Get<TNamed>("data/method_name");
        const auto* preparedKey = result.Get<TNamed>("data/prepared_file");
        auto* events = result.Get<TTree>("data/events");
        const auto* fallbackParam = result.Get<TParameter<Long64_t>>("data/fallback_count");
        if (result.IsZombie() || !status || !methodKey || !preparedKey || !events || !fallbackParam ||
            std::string(status->GetTitle()) != "success") {
            std::cerr << "无法读取方法结果：" << resultFiles[method] << '\n';
            return;
        }
        if (method == 0)
            preparedFile = preparedKey->GetTitle();
        else if (preparedFile != preparedKey->GetTitle()) {
            std::cerr << "方法结果对应的 prepared_file 不一致：" << resultFiles[method] << '\n';
            return;
        }
        methodNames[method] = methodKey->GetTitle();
        int event = 0;
        events->SetBranchAddress("event", &event);
        const Long64_t entries = events->GetEntries();
        std::vector<int> eventList(entries);
        for (Long64_t entry = 0; entry < entries; ++entry) {
            events->GetEntry(entry);
            eventList[entry] = event;
        }
        if (method == 0) {
            referenceEvents = eventList;
            eventCount = entries;
        } else if (eventList != referenceEvents) {
            std::cerr << "方法结果事例序列不一致：" << resultFiles[method] << '\n';
            return;
        }
        for (int metric = 0; metric < 9; ++metric) {
            const auto* values = result.Get<TVectorD>(TString::Format("data/%s", metricNames[metric]));
            if (!values || values->GetNoElements() < 1) {
                std::cerr << "缺少方法统计向量 " << metricNames[metric] << "：" << resultFiles[method]
                          << '\n';
                return;
            }
            metricValues[metric].push_back((*values)(0));
        }
        fallbackCounts.push_back(fallbackParam->GetVal());
    }
    // ===== 2. 创建比较输出文件并汇总各方法 summary 总表 =====
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建五层方法比较输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("compare_status", "failed").Write();
    TNamed("prepared_file", preparedFile.c_str()).Write();
    TNamed("definition",
        "按 prepared_file 与 event 序列核对各独立方法结果一致；汇总各方法单电子验证的 "
        "Emit、Crosstalk、Total Bias/SD/RMSE（单位 e）与 fallback_count；method 为输入文件顺序编号，"
        "方法名见 data/method_%d。").Write();
    TTree summary("summary", "独立方法汇总对比；Emit/Crosstalk/Total 单位 e");
    int method = 0;
    int count = 0;
    Long64_t fallbackCount = 0;
    double outEmitBias = 0.;
    double outEmitSd = 0.;
    double outEmitRmse = 0.;
    double outCrosstalkBias = 0.;
    double outCrosstalkSd = 0.;
    double outCrosstalkRmse = 0.;
    double outTotalBias = 0.;
    double outTotalSd = 0.;
    double outTotalRmse = 0.;
    summary.Branch("method", &method);
    summary.Branch("count", &count);
    summary.Branch("emit_bias", &outEmitBias);
    summary.Branch("emit_sd", &outEmitSd);
    summary.Branch("emit_rmse", &outEmitRmse);
    summary.Branch("crosstalk_bias", &outCrosstalkBias);
    summary.Branch("crosstalk_sd", &outCrosstalkSd);
    summary.Branch("crosstalk_rmse", &outCrosstalkRmse);
    summary.Branch("total_bias", &outTotalBias);
    summary.Branch("total_sd", &outTotalSd);
    summary.Branch("total_rmse", &outTotalRmse);
    summary.Branch("fallback_count", &fallbackCount);
    for (int input = 0; input < nMethods; ++input) {
        method = input;
        count = static_cast<int>(eventCount);
        outEmitBias = metricValues[0][input];
        outEmitSd = metricValues[1][input];
        outEmitRmse = metricValues[2][input];
        outCrosstalkBias = metricValues[3][input];
        outCrosstalkSd = metricValues[4][input];
        outCrosstalkRmse = metricValues[5][input];
        outTotalBias = metricValues[6][input];
        outTotalSd = metricValues[7][input];
        outTotalRmse = metricValues[8][input];
        fallbackCount = fallbackCounts[input];
        summary.Fill();
    }
    data->cd();
    for (int input = 0; input < nMethods; ++input)
        TNamed(TString::Format("method_%d", input).Data(), methodNames[input].c_str()).Write();
    TParameter<int>("method_count", nMethods).Write();
    summary.Write();
    data->cd();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存五层方法比较输出：" << outputFile << '\n';
        return;
    }
    TNamed("compare_status", "success").Write("", TObject::kOverwrite);
}
