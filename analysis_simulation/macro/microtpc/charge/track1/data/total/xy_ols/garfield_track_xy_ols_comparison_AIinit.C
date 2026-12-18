#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

// 输入约定：resultFiles 为同一批事例的两个或更多独立方法结果（各自含 data/solve_status、
// data/method_name、data/prepared_file、data/charges、data/summary）；按 prepared_file 与 event
// 校验各方法事例序列一致，汇总写出 data/compare_status、data/method_%d 方法名与 data/summary 总表（每方法 6 行）。
void garfield_track_xy_ols_comparison_AIinit(const std::vector<std::string>& resultFiles,
                                              const char* outputFile) {
    const int nMethods = static_cast<int>(resultFiles.size());
    if (nMethods < 2) {
        std::cerr << "至少需要两个独立方法结果。\n";
        return;
    }
    // ===== 1. 读取各方法结果状态、方法名并按 prepared_file 与 event 核对一致性 =====
    std::vector<std::string> methodNames(nMethods);
    std::vector<std::vector<int>> eventLists(nMethods);
    std::string preparedFile;
    for (int method = 0; method < nMethods; ++method) {
        TFile result(resultFiles[method].c_str(), "READ");
        const auto* status = result.Get<TNamed>("data/solve_status");
        const auto* methodKey = result.Get<TNamed>("data/method_name");
        const auto* preparedKey = result.Get<TNamed>("data/prepared_file");
        auto* charges = result.Get<TTree>("data/charges");
        auto* summary = result.Get<TTree>("data/summary");
        if (result.IsZombie() || !status || !methodKey || !preparedKey || !charges || !summary ||
            std::string(status->GetTitle()) != "success") {
            std::cerr << "无法读取方法结果：" << resultFiles[method] << '\n';
            return;
        }
        methodNames[method] = methodKey->GetTitle();
        if (method == 0)
            preparedFile = preparedKey->GetTitle();
        else if (preparedFile != preparedKey->GetTitle()) {
            std::cerr << "方法结果对应的 prepared_file 不一致：" << resultFiles[method] << '\n';
            return;
        }
        int event = 0;
        charges->SetBranchAddress("event", &event);
        const Long64_t entries = charges->GetEntries();
        eventLists[method].resize(entries);
        for (Long64_t entry = 0; entry < entries; ++entry) {
            charges->GetEntry(entry);
            eventLists[method][entry] = event;
        }
    }
    for (int method = 1; method < nMethods; ++method) {
        if (eventLists[method] != eventLists[0]) {
            std::cerr << "方法结果事例序列不一致：" << resultFiles[method] << '\n';
            return;
        }
    }
    // ===== 2. 创建比较输出文件并汇总各方法 summary 总表 =====
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建径迹方法比较输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("compare_status", "failed").Write();
    TNamed("prepared_file", preparedFile.c_str()).Write();
    TNamed("definition",
        "按 event 核对各独立方法结果事例序列一致；汇总各方法 data/summary 的 6 行统计"
        "（L0..L4 与 layer=-1 总电荷）；method 为输入文件顺序编号，方法名见 data/method_%d。").Write();
    TTree summary("summary", "独立方法汇总对比；layer=-1 为总电荷");
    int method = 0;
    int layer = 0;
    int count = 0;
    int fallbackCount = 0;
    double bias = 0.;
    double standardDeviation = 0.;
    double rmse = 0.;
    summary.Branch("method", &method);
    summary.Branch("layer", &layer);
    summary.Branch("count", &count);
    summary.Branch("bias", &bias);
    summary.Branch("std", &standardDeviation);
    summary.Branch("rmse", &rmse);
    summary.Branch("fallback_count", &fallbackCount);
    for (int input = 0; input < nMethods; ++input) {
        TFile result(resultFiles[input].c_str(), "READ");
        auto* methodSummary = result.Get<TTree>("data/summary");
        int inputMethod = 0;
        int inputLayer = 0;
        int inputCount = 0;
        int inputFallback = 0;
        double inputBias = 0.;
        double inputStd = 0.;
        double inputRmse = 0.;
        methodSummary->SetBranchAddress("method", &inputMethod);
        methodSummary->SetBranchAddress("layer", &inputLayer);
        methodSummary->SetBranchAddress("count", &inputCount);
        methodSummary->SetBranchAddress("bias", &inputBias);
        methodSummary->SetBranchAddress("std", &inputStd);
        methodSummary->SetBranchAddress("rmse", &inputRmse);
        methodSummary->SetBranchAddress("fallback_count", &inputFallback);
        for (Long64_t row = 0; row < methodSummary->GetEntries(); ++row) {
            methodSummary->GetEntry(row);
            method = input;
            layer = inputLayer;
            count = inputCount;
            bias = inputBias;
            standardDeviation = inputStd;
            rmse = inputRmse;
            fallbackCount = inputFallback;
            summary.Fill();
        }
    }
    data->cd();
    for (int input = 0; input < nMethods; ++input)
        TNamed(Form("method_%d", input), methodNames[input].c_str()).Write();
    TParameter<int>("method_count", nMethods).Write();
    summary.Write();
    data->cd();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存径迹方法比较输出：" << outputFile << '\n';
        return;
    }
    TNamed("compare_status", "success").Write("", TObject::kOverwrite);
}
