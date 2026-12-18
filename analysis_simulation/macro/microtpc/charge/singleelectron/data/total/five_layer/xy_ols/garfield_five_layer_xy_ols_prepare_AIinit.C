#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <vector>

// 输入约定：tierDir/tier0..4.root 为 templates_uniform 无噪模拟，tree 含 5 根 X 条 sigx0..4_conv
// （140 点 5 ns 网格）；tree 与 tree2、tree3 逐条对齐，tree3 含 x0、y0、z0，tree2 含 te1，
// simulation_metadata 含 tierLower、tierUpper、tierCenter；x0、y0 为电离层单周期初始坐标
// （mm，x0∈[0.80,1.20]，y0∈[0.80,1.20]）。本宏按此约定读取。
// 输出 data/training 与 data/validation：event、layer、ne、x0、y0、z0、te1、total_signal(28 点)、
// total_signal_5ns(140 点)；data/{tier_lower,tier_upper,tier_center} 为 5 层 z 边界与中心。
void garfield_five_layer_xy_ols_prepare_AIinit(const char* tierDir, const char* outputFile,
                                               Long64_t maxEntriesPerLayer = 0) {
    const int nLayers = 5;
    const int nSamples = 28;
    const int nSamples5ns = 140;
    const int nStrips = 5;
    // ===== 1. 打开输出并写元数据 =====
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建五层预处理文件：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("prepare_status", "failed").Write();
    TNamed("tier_dir", tierDir).Write();
    TNamed("definition",
           "templates_uniform tier0–4 的 ne>0 事例按 event%2 拆分：偶数训练、奇数验证。"
           "total_signal[j]=sum_{s=0..4} sigx{s}_conv[5j]"
           "（j=0..27，X 保持原极性，单位电子）；"
           "total_signal_5ns[m]=sum_{s=0..4} sigx{s}_conv[m]"
           "（m=0..139，5 ns 网格）。x0、y0、z0 为 tree3 初始坐标（mm），"
           "te1 为 tree2 漂移时间（ns）；tier_lower/upper/center 为 5 层 z 边界与中心（mm）。")
        .Write();
    // 【定义】sample_time_ns 为 28 维采样时刻（ns），sample_time_ns[j]=25*j，j=0..27。
    TVectorD sampleTime(nSamples);
    for (int sample = 0; sample < nSamples; ++sample)
        sampleTime(sample) = 25. * sample;
    sampleTime.Write("sample_time_ns");
    // ===== 2. 建立训练与验证事例树 =====
    TTree training("training", "五层纯 OLS 训练事例");
    TTree validation("validation", "五层纯 OLS 验证事例");
    int event = 0;
    int layer = 0;
    int ne = 0;
    double x0 = 0.;
    double y0 = 0.;
    double z0 = 0.;
    double te1 = 0.;
    // 【定义】total_signal 为 28 维 TVectorD：total_signal[j]=Σ_{s=0..4} sigx{s}_conv[5j]，单位电子。
    TVectorD totalSignal(nSamples);
    // 【定义】total_signal_5ns 为 140 维 TVectorD：total_signal_5ns[m]=Σ_{s=0..4} sigx{s}_conv[m]。
    TVectorD totalSignal5ns(nSamples5ns);
    training.Branch("event", &event);
    training.Branch("layer", &layer);
    training.Branch("ne", &ne);
    training.Branch("x0", &x0);
    training.Branch("y0", &y0);
    training.Branch("z0", &z0);
    training.Branch("te1", &te1);
    training.Branch("total_signal", &totalSignal, 32000, 0);
    training.Branch("total_signal_5ns", &totalSignal5ns, 32000, 0);
    validation.Branch("event", &event);
    validation.Branch("layer", &layer);
    validation.Branch("ne", &ne);
    validation.Branch("x0", &x0);
    validation.Branch("y0", &y0);
    validation.Branch("z0", &z0);
    validation.Branch("te1", &te1);
    validation.Branch("total_signal", &totalSignal, 32000, 0);
    validation.Branch("total_signal_5ns", &totalSignal5ns, 32000, 0);
    TVectorD tierLower(nLayers);
    TVectorD tierUpper(nLayers);
    TVectorD tierCenter(nLayers);
    // ===== 3. 逐层读取 tier 并按 event%2 拆分 =====
    Long64_t trainingCount = 0;
    Long64_t validationCount = 0;
    for (int tier = 0; tier < nLayers; ++tier) {
        TFile input(TString::Format("%s/tier%d.root", tierDir, tier).Data(), "READ");
        auto* waves = input.Get<TTree>("tree");
        auto* endpoints = input.Get<TTree>("tree2");
        auto* initial = input.Get<TTree>("tree3");
        if (input.IsZombie() || !waves || !endpoints || !initial) {
            std::cerr << "无法打开 tier 文件或事例树：tier" << tier << '\n';
            return;
        }
        if (tier == 0) {
            auto* metadata = input.Get<TTree>("simulation_metadata");
            std::vector<double>* tierLowerIn = nullptr;
            std::vector<double>* tierUpperIn = nullptr;
            std::vector<double>* tierCenterIn = nullptr;
            if (!metadata) {
                std::cerr << "缺少 simulation_metadata 树：tier0\n";
                return;
            }
            metadata->SetBranchAddress("tierLower", &tierLowerIn);
            metadata->SetBranchAddress("tierUpper", &tierUpperIn);
            metadata->SetBranchAddress("tierCenter", &tierCenterIn);
            if (metadata->GetEntry(0) <= 0 || !tierLowerIn || !tierUpperIn || !tierCenterIn ||
                static_cast<int>(tierLowerIn->size()) != nLayers ||
                static_cast<int>(tierUpperIn->size()) != nLayers ||
                static_cast<int>(tierCenterIn->size()) != nLayers) {
                std::cerr << "无法读取有效的 tierLower/tierUpper/tierCenter 元数据。\n";
                return;
            }
            for (int readout = 0; readout < nLayers; ++readout) {
                tierLower(readout) = (*tierLowerIn)[readout];
                tierUpper(readout) = (*tierUpperIn)[readout];
                tierCenter(readout) = (*tierCenterIn)[readout];
            }
        }
        std::vector<double>* stripX[nStrips]{};
        waves->SetBranchAddress("event", &event);
        waves->SetBranchAddress("layer", &layer);
        waves->SetBranchAddress("ne", &ne);
        for (int strip = 0; strip < nStrips; ++strip)
            waves->SetBranchAddress(TString::Format("sigx%d_conv", strip), &stripX[strip]);
        endpoints->SetBranchAddress("te1", &te1);
        initial->SetBranchAddress("x0", &x0);
        initial->SetBranchAddress("y0", &y0);
        initial->SetBranchAddress("z0", &z0);
        const Long64_t allEntries = waves->GetEntries();
        const Long64_t entries =
            maxEntriesPerLayer > 0 ? std::min(maxEntriesPerLayer, allEntries) : allEntries;
        for (Long64_t entry = 0; entry < entries; ++entry) {
            waves->GetEntry(entry);
            endpoints->GetEntry(entry);
            initial->GetEntry(entry);
            if (ne <= 0)
                continue;
            for (int sample = 0; sample < nSamples5ns; ++sample) {
                double sum = 0.;
                for (int strip = 0; strip < nStrips; ++strip)
                    sum += (*stripX[strip])[sample];
                totalSignal5ns(sample) = sum;
            }
            for (int sample = 0; sample < nSamples; ++sample)
                totalSignal(sample) = totalSignal5ns(5 * sample);
            if (event % 2 == 0) {
                training.Fill();
                ++trainingCount;
            } else {
                validation.Fill();
                ++validationCount;
            }
        }
    }
    // ===== 4. 保存事例树、元数据与计数并写成功状态 =====
    data->cd();
    tierLower.Write("tier_lower");
    tierUpper.Write("tier_upper");
    tierCenter.Write("tier_center");
    TParameter<Long64_t>("training_count", trainingCount).Write();
    TParameter<Long64_t>("validation_count", validationCount).Write();
    if (training.Write() <= 0 || validation.Write() <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存五层预处理文件：" << outputFile << '\n';
        return;
    }
    data->cd();
    TNamed("prepare_status", "success").Write("", TObject::kOverwrite);
}
