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

// 输入约定：tierDir/tier0..4.root 的 tree 含 sigx1..3_conv、sigy1..3_conv（140 点 5 ns 网格）与
// x_strip、y_strip；tree2 含 xe1、ye1、te1；tree3 含 x0、y0、z0。tree/tree2/tree3 逐条对齐。
// X 局部条映射：sigx1_conv→x_strip-1，sigx2_conv→x_strip，sigx3_conv→x_strip+1；
// Y 局部条映射：sigy1_conv→y_strip-1，sigy2_conv→y_strip，sigy3_conv→y_strip+1 并取负号。
// 输出 data/training 与 data/validation：event、layer、ne、x0、y0、z0、xe1、ye1、te1、
// x_strip、y_strip、x_wave[5][28]、y_wave[5][28]（25 ns 采样，28 点）、
// x_wave_5ns[5][140]、y_wave_5ns[5][140]（5 ns 采样，140 点，单位电子，Y 已翻正）。
void garfield_se_strip_xy_ols_prepare_AIinit(const char* tierDir, const char* outputFile,
                                             Long64_t maxEntriesPerLayer = 0) {
    const int nLayers = 5;
    const int nStrips = 5;
    const int nSamples = 28;
    const int nSamples5ns = 140;
    const int nLocalStrips = 3;
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建单电子单读出条预处理文件：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("prepare_status", "failed").Write();
    TNamed("tier_dir", tierDir).Write();
    TNamed("definition",
           "templates_uniform tier0–4 的 ne>0 事例按 event%2 拆分：偶数训练、奇数验证；"
           "五根物理读出条中心 (s+0.5)*0.40 mm；X 局部 sigx1..3_conv 映射到 x_strip-1..x_strip+1；"
           "Y 局部 sigy1..3_conv 映射到 y_strip-1..y_strip+1 并乘 -1；"
           "x_wave[s][j]、y_wave[s][j] 为物理条 s 在 25j ns 的 28 点波形（单位电子）；"
           "x_wave_5ns[s][m]、y_wave_5ns[s][m] 为物理条 s 在 5m ns 的 140 点波形（同极性）；"
           "z0 取自 tree3，te1 取自 tree2。")
        .Write();
    TTree training("training", "单电子单读出条训练事例");
    TTree validation("validation", "单电子单读出条验证事例");
    int event = 0;
    int layer = 0;
    int ne = 0;
    int xStrip = 0;
    int yStrip = 0;
    double x0 = 0.;
    double y0 = 0.;
    double z0 = 0.;
    double xe1 = 0.;
    double ye1 = 0.;
    double te1 = 0.;
    // 【定义】x_wave/y_wave 的第 0 维为物理读出条 s=0..4，第 1 维为 25 ns 采样点 j=0..27；
    // x_wave_5ns/y_wave_5ns 第 1 维为 5 ns 采样点 m=0..139，与 25 ns 采样点满足 m=5*j。
    double xWave[nStrips][nSamples]{};
    double yWave[nStrips][nSamples]{};
    double xWave5ns[nStrips][nSamples5ns]{};
    double yWave5ns[nStrips][nSamples5ns]{};
    for (TTree* tree : {&training, &validation}) {
        tree->Branch("event", &event);
        tree->Branch("layer", &layer);
        tree->Branch("ne", &ne);
        tree->Branch("x0", &x0);
        tree->Branch("y0", &y0);
        tree->Branch("z0", &z0);
        tree->Branch("xe1", &xe1);
        tree->Branch("ye1", &ye1);
        tree->Branch("te1", &te1);
        tree->Branch("x_strip", &xStrip);
        tree->Branch("y_strip", &yStrip);
        tree->Branch("x_wave", &xWave[0][0], "x_wave[5][28]/D");
        tree->Branch("y_wave", &yWave[0][0], "y_wave[5][28]/D");
        tree->Branch("x_wave_5ns", &xWave5ns[0][0], "x_wave_5ns[5][140]/D");
        tree->Branch("y_wave_5ns", &yWave5ns[0][0], "y_wave_5ns[5][140]/D");
    }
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
        std::vector<double>* localX[nLocalStrips]{};
        std::vector<double>* localY[nLocalStrips]{};
        waves->SetBranchAddress("event", &event);
        waves->SetBranchAddress("layer", &layer);
        waves->SetBranchAddress("ne", &ne);
        waves->SetBranchAddress("x_strip", &xStrip);
        waves->SetBranchAddress("y_strip", &yStrip);
        for (int local = 0; local < nLocalStrips; ++local) {
            waves->SetBranchAddress(TString::Format("sigx%d_conv", local + 1), &localX[local]);
            waves->SetBranchAddress(TString::Format("sigy%d_conv", local + 1), &localY[local]);
        }
        endpoints->SetBranchAddress("xe1", &xe1);
        endpoints->SetBranchAddress("ye1", &ye1);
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
            for (int strip = 0; strip < nStrips; ++strip) {
                for (int sample = 0; sample < nSamples; ++sample) {
                    xWave[strip][sample] = 0.;
                    yWave[strip][sample] = 0.;
                }
                for (int sample = 0; sample < nSamples5ns; ++sample) {
                    xWave5ns[strip][sample] = 0.;
                    yWave5ns[strip][sample] = 0.;
                }
            }
            bool validWave = true;
            for (int local = 0; local < nLocalStrips; ++local) {
                if (!localX[local] || !localY[local] ||
                    localX[local]->size() < static_cast<size_t>(nSamples5ns) ||
                    localY[local]->size() < static_cast<size_t>(nSamples5ns)) {
                    validWave = false;
                    break;
                }
                const int physicalX = xStrip - 1 + local;
                const int physicalY = yStrip - 1 + local;
                if (physicalX >= 0 && physicalX < nStrips) {
                    for (int sample = 0; sample < nSamples; ++sample)
                        xWave[physicalX][sample] = localX[local]->at(5 * sample);
                    for (int sample = 0; sample < nSamples5ns; ++sample)
                        xWave5ns[physicalX][sample] = localX[local]->at(sample);
                }
                if (physicalY >= 0 && physicalY < nStrips) {
                    for (int sample = 0; sample < nSamples; ++sample)
                        yWave[physicalY][sample] = -localY[local]->at(5 * sample);
                    for (int sample = 0; sample < nSamples5ns; ++sample)
                        yWave5ns[physicalY][sample] = -localY[local]->at(sample);
                }
            }
            if (!validWave) {
                std::cerr << "tier" << tier << " entry " << entry << " 波形长度无效。\n";
                return;
            }
            if (event % 2 == 0) {
                training.Fill();
                ++trainingCount;
            } else {
                validation.Fill();
                ++validationCount;
            }
        }
    }
    data->cd();
    TParameter<Long64_t>("training_count", trainingCount).Write();
    TParameter<Long64_t>("validation_count", validationCount).Write();
    if (training.Write() <= 0 || validation.Write() <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存单电子单读出条预处理文件：" << outputFile << '\n';
        return;
    }
    data->cd();
    TNamed("prepare_status", "success").Write("", TObject::kOverwrite);
}
