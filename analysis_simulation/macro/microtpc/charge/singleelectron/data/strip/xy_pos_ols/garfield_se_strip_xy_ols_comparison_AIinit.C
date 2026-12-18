#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>

#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

// 输入：同一批验证事例的 2 个以上独立方法结果；各含 data/solve_status、data/method_name、
// data/prepared_file、data/events、data/summary（位置）、data/has_charge；有电荷的方法另含
// data/charge_summary 与 data/fit_summary。本宏按 prepared_file 与 event 序列核对一致，
// 汇总 data/summary（位置）、data/charge_summary（五层电荷，仅 has_charge=1 方法）和
// data/fit_summary（波形残差），并写 data/method_%d、data/method_count。
void garfield_se_strip_xy_ols_comparison_AIinit(const std::vector<std::string>& resultFiles,
                                                const char* outputFile) {
    const int nMethods = static_cast<int>(resultFiles.size());
    if (nMethods < 2) {
        std::cerr << "至少需要两个独立方法结果。\n";
        return;
    }
    struct PositionRow {
        int method;
        int direction;
        int weightMode;
        int truthKind;
        int layer;
        int count;
        int validCount;
        double bias;
        double stddev;
        double rmse;
    };
    struct ChargeRow {
        int method;
        int direction;
        int metric;
        int count;
        double bias;
        double stddev;
        double rmse;
    };
    struct FitRow {
        int method;
        int direction;
        long long stripCount;
        double relativeResidual;
    };
    std::vector<std::string> methodNames(nMethods);
    std::vector<PositionRow> positionRows;
    std::vector<ChargeRow> chargeRows;
    std::vector<FitRow> fitRows;
    std::string preparedFile;
    std::vector<int> referenceEvents;
    for (int method = 0; method < nMethods; ++method) {
        TFile result(resultFiles[method].c_str(), "READ");
        const auto* status = result.Get<TNamed>("data/solve_status");
        const auto* methodKey = result.Get<TNamed>("data/method_name");
        const auto* preparedKey = result.Get<TNamed>("data/prepared_file");
        auto* events = result.Get<TTree>("data/events");
        auto* summary = result.Get<TTree>("data/summary");
        const auto* hasChargeParam = result.Get<TParameter<int>>("data/has_charge");
        if (result.IsZombie() || !status || !methodKey || !preparedKey || !events || !summary ||
            !hasChargeParam || std::string(status->GetTitle()) != "success") {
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
        } else if (eventList != referenceEvents) {
            std::cerr << "方法结果事例序列不一致：" << resultFiles[method] << '\n';
            return;
        }
        int direction = 0;
        int weightMode = 0;
        int truthKind = 0;
        int layer = 0;
        int rowCount = 0;
        int validCount = 0;
        double bias = 0.;
        double stddev = 0.;
        double rmse = 0.;
        summary->SetBranchAddress("direction", &direction);
        summary->SetBranchAddress("weight_mode", &weightMode);
        summary->SetBranchAddress("truth_kind", &truthKind);
        summary->SetBranchAddress("layer", &layer);
        summary->SetBranchAddress("count", &rowCount);
        summary->SetBranchAddress("valid_count", &validCount);
        summary->SetBranchAddress("bias_um", &bias);
        summary->SetBranchAddress("std_um", &stddev);
        summary->SetBranchAddress("rmse_um", &rmse);
        const Long64_t summaryEntries = summary->GetEntries();
        if (summaryEntries <= 0) {
            std::cerr << "方法位置 summary 为空：" << resultFiles[method] << '\n';
            return;
        }
        for (Long64_t entry = 0; entry < summaryEntries; ++entry) {
            summary->GetEntry(entry);
            positionRows.push_back(PositionRow{method, direction, weightMode, truthKind, layer,
                                               rowCount, validCount, bias, stddev, rmse});
        }
        if (hasChargeParam->GetVal() != 0) {
            auto* chargeSummary = result.Get<TTree>("data/charge_summary");
            auto* fitSummary = result.Get<TTree>("data/fit_summary");
            if (!chargeSummary || !fitSummary) {
                std::cerr << "缺少方法电荷或波形残差汇总：" << resultFiles[method] << '\n';
                return;
            }
            int chargeDirection = 0;
            int metric = 0;
            int chargeCount = 0;
            double chargeBias = 0.;
            double chargeStd = 0.;
            double chargeRmse = 0.;
            chargeSummary->SetBranchAddress("direction", &chargeDirection);
            chargeSummary->SetBranchAddress("metric", &metric);
            chargeSummary->SetBranchAddress("count", &chargeCount);
            chargeSummary->SetBranchAddress("bias_e", &chargeBias);
            chargeSummary->SetBranchAddress("std_e", &chargeStd);
            chargeSummary->SetBranchAddress("rmse_e", &chargeRmse);
            const Long64_t chargeEntries = chargeSummary->GetEntries();
            if (chargeEntries <= 0) {
                std::cerr << "方法电荷 summary 为空：" << resultFiles[method] << '\n';
                return;
            }
            for (Long64_t entry = 0; entry < chargeEntries; ++entry) {
                chargeSummary->GetEntry(entry);
                chargeRows.push_back(ChargeRow{method, chargeDirection, metric, chargeCount,
                                               chargeBias, chargeStd, chargeRmse});
            }
            int fitDirection = 0;
            long long stripCount = 0;
            double relativeResidual = 0.;
            fitSummary->SetBranchAddress("direction", &fitDirection);
            fitSummary->SetBranchAddress("strip_count", &stripCount);
            fitSummary->SetBranchAddress("relative_residual_rms", &relativeResidual);
            const Long64_t fitEntries = fitSummary->GetEntries();
            if (fitEntries <= 0) {
                std::cerr << "方法波形残差 summary 为空：" << resultFiles[method] << '\n';
                return;
            }
            for (Long64_t entry = 0; entry < fitEntries; ++entry) {
                fitSummary->GetEntry(entry);
                fitRows.push_back(FitRow{method, fitDirection, stripCount, relativeResidual});
            }
        }
    }
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建单读出条方法比较输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("compare_status", "failed").Write();
    TNamed("prepared_file", preparedFile.c_str()).Write();
    TNamed("definition",
           "按 prepared_file 与 event 序列核对各独立方法结果一致；summary 汇总 X/Y、signed/clipped、"
           "逐层 L0–L4 与 layer=-1 总计的位置 Bias/SD/RMSE（μm，truth_kind=0 对 x0/y0，1 对 xe1/ye1）；"
           "charge_summary 汇总 has_charge=1 方法的 Emit/Crosstalk/Total（e，metric 0/1/2）；"
           "fit_summary 汇总相对波形残差 RMS；method 为输入文件顺序编号，方法名见 data/method_%d。")
        .Write();
    TTree summary("summary", "四方法位置汇总；单位 μm");
    int outMethod = 0;
    int outDirection = 0;
    int outWeightMode = 0;
    int outTruthKind = 0;
    int outLayer = 0;
    int outCount = 0;
    int outValidCount = 0;
    double outBias = 0.;
    double outStd = 0.;
    double outRmse = 0.;
    summary.Branch("method", &outMethod);
    summary.Branch("direction", &outDirection);
    summary.Branch("weight_mode", &outWeightMode);
    summary.Branch("truth_kind", &outTruthKind);
    summary.Branch("layer", &outLayer);
    summary.Branch("count", &outCount);
    summary.Branch("valid_count", &outValidCount);
    summary.Branch("bias_um", &outBias);
    summary.Branch("std_um", &outStd);
    summary.Branch("rmse_um", &outRmse);
    for (const auto& row : positionRows) {
        outMethod = row.method;
        outDirection = row.direction;
        outWeightMode = row.weightMode;
        outTruthKind = row.truthKind;
        outLayer = row.layer;
        outCount = row.count;
        outValidCount = row.validCount;
        outBias = row.bias;
        outStd = row.stddev;
        outRmse = row.rmse;
        summary.Fill();
    }
    summary.Write();
    data->cd();
    TTree chargeSummary("charge_summary", "解电荷方法汇总；单位 e；metric 0=Emit,1=Crosstalk,2=Total");
    int chargeMethod = 0;
    int chargeDirection = 0;
    int chargeMetric = 0;
    int chargeCount = 0;
    double chargeBias = 0.;
    double chargeStd = 0.;
    double chargeRmse = 0.;
    chargeSummary.Branch("method", &chargeMethod);
    chargeSummary.Branch("direction", &chargeDirection);
    chargeSummary.Branch("metric", &chargeMetric);
    chargeSummary.Branch("count", &chargeCount);
    chargeSummary.Branch("bias_e", &chargeBias);
    chargeSummary.Branch("std_e", &chargeStd);
    chargeSummary.Branch("rmse_e", &chargeRmse);
    for (const auto& row : chargeRows) {
        chargeMethod = row.method;
        chargeDirection = row.direction;
        chargeMetric = row.metric;
        chargeCount = row.count;
        chargeBias = row.bias;
        chargeStd = row.stddev;
        chargeRmse = row.rmse;
        chargeSummary.Fill();
    }
    chargeSummary.Write();
    data->cd();
    TTree fitSummary("fit_summary", "解电荷方法相对波形残差 RMS 汇总");
    int fitMethod = 0;
    int fitDirection = 0;
    long long fitStripCount = 0;
    double fitRelative = 0.;
    fitSummary.Branch("method", &fitMethod);
    fitSummary.Branch("direction", &fitDirection);
    fitSummary.Branch("strip_count", &fitStripCount);
    fitSummary.Branch("relative_residual_rms", &fitRelative);
    for (const auto& row : fitRows) {
        fitMethod = row.method;
        fitDirection = row.direction;
        fitStripCount = row.stripCount;
        fitRelative = row.relativeResidual;
        fitSummary.Fill();
    }
    fitSummary.Write();
    data->cd();
    for (int method = 0; method < nMethods; ++method)
        TNamed(TString::Format("method_%d", method).Data(), methodNames[method].c_str()).Write();
    TParameter<int>("method_count", nMethods).Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存单读出条方法比较输出：" << outputFile << '\n';
        return;
    }
    data->cd();
    TNamed("compare_status", "success").Write("", TObject::kOverwrite);
}
