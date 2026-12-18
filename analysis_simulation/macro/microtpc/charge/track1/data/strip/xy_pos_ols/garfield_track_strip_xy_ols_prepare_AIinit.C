#include <TDirectory.h>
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

// 输入约定：trackFile 的 tree 含 event、types、stripIDs、waveforms_conv（140 点 5 ns 网格）、
// tier_avalanche_ne[5]、kx、bx、ky、by、track_x0、track_y0、track_mid_x、track_mid_y；
// simulation_metadata 含 tierLower、tierUpper、tierCenter（5 层，mm）、pitch（条距 mm）与 nStrips。
// 输出 prepared.root data/events：逐事例 event、tier_avalanche_ne[5]、kx、bx、ky、by、
// track_x0、track_y0、track_mid_x、track_mid_y、x_wave[nStrips][28]、y_wave[nStrips][28]。
// 波形由 waveforms_conv[s][5*j] 取 25 ns 采样 28 点（j=0..27）；types==0（X）乘 +1、types==1（Y）
// 乘 -1，与单电子模板极性一致；条中心 (stripID+0.5)*pitch mm，未读出条置零。
// data 另存 tierLower/tierUpper/tierCenter/pitch/n_strips/count 与 prepare_status。
void garfield_track_strip_xy_ols_prepare_AIinit(const char* trackFile, const char* outputFile,
                                                 Long64_t maxEntries = 0) {
    const int nLayers = 5;
    const int nSamples = 28;
    const int nSamples5ns = 140;
    const int maxStrips = 32;
    // ===== 1. 读取层边界、条距与条数元数据 =====
    TFile input(trackFile, "READ");
    auto* tree = input.Get<TTree>("tree");
    auto* metadata = input.Get<TTree>("simulation_metadata");
    if (input.IsZombie() || !tree || !metadata) {
        std::cerr << "无法读取径迹事例或模拟元数据：" << trackFile << '\n';
        return;
    }
    for (const char* name : {"tierLower", "tierUpper", "tierCenter", "pitch"}) {
        if (!metadata->GetBranch(name)) {
            std::cerr << "模拟元数据缺少分支：" << name << '\n';
            return;
        }
    }
    std::vector<double>* tierLower = nullptr;
    std::vector<double>* tierUpper = nullptr;
    std::vector<double>* tierCenter = nullptr;
    double pitch = 0.;
    int nStrips = 0;
    metadata->SetBranchAddress("tierLower", &tierLower);
    metadata->SetBranchAddress("tierUpper", &tierUpper);
    metadata->SetBranchAddress("tierCenter", &tierCenter);
    metadata->SetBranchAddress("pitch", &pitch);
    const bool hasStripCount = metadata->GetBranch("nStrips") != nullptr;
    if (hasStripCount)
        metadata->SetBranchAddress("nStrips", &nStrips);
    if (metadata->GetEntry(0) <= 0) {
        std::cerr << "无法读取模拟元数据条目：" << trackFile << '\n';
        return;
    }
    if (!tierLower || !tierUpper || !tierCenter ||
        static_cast<int>(tierLower->size()) < nLayers ||
        static_cast<int>(tierUpper->size()) < nLayers ||
        static_cast<int>(tierCenter->size()) < nLayers || !(pitch > 0.)) {
        std::cerr << "层边界或条距元数据无效：" << trackFile << '\n';
        return;
    }
    TVectorD lowerEdges(nLayers);
    TVectorD upperEdges(nLayers);
    TVectorD centers(nLayers);
    for (int layer = 0; layer < nLayers; ++layer) {
        lowerEdges(layer) = (*tierLower)[layer];
        upperEdges(layer) = (*tierUpper)[layer];
        centers(layer) = (*tierCenter)[layer];
    }
    const Long64_t totalEntries = tree->GetEntries();
    const Long64_t count = maxEntries > 0 ? std::min(maxEntries, totalEntries) : totalEntries;
    if (!hasStripCount) {
        tree->SetBranchStatus("*", 0);
        tree->SetBranchStatus("stripIDs", 1);
        std::vector<int>* scanIds = nullptr;
        tree->SetBranchAddress("stripIDs", &scanIds);
        int maxId = -1;
        for (Long64_t entry = 0; entry < count; ++entry) {
            if (tree->GetEntry(entry) <= 0 || !scanIds) {
                std::cerr << "扫描 stripIDs 失败：" << entry << '\n';
                return;
            }
            for (int id : *scanIds)
                maxId = std::max(maxId, id);
        }
        tree->ResetBranchAddresses();
        nStrips = maxId + 1;
    }
    if (nStrips <= 0 || nStrips > maxStrips) {
        std::cerr << "条数无效：" << nStrips << '\n';
        return;
    }
    // ===== 2. 设置径迹树所需分支 =====
    for (const char* name : {"event", "types", "stripIDs", "waveforms_conv", "tier_avalanche_ne",
                             "kx", "bx", "ky", "by", "track_x0", "track_y0", "track_mid_x",
                             "track_mid_y"}) {
        if (!tree->GetBranch(name)) {
            std::cerr << "径迹树缺少分支：" << name << '\n';
            return;
        }
    }
    tree->SetBranchStatus("*", 0);
    for (const char* name : {"event", "types", "stripIDs", "waveforms_conv", "tier_avalanche_ne",
                             "kx", "bx", "ky", "by", "track_x0", "track_y0", "track_mid_x",
                             "track_mid_y"})
        tree->SetBranchStatus(name, 1);
    int event = 0;
    std::vector<int>* types = nullptr;
    std::vector<int>* stripIds = nullptr;
    std::vector<std::vector<double>>* waveforms = nullptr;
    std::vector<Long64_t>* avalanche = nullptr;
    double kx = 0.;
    double bx = 0.;
    double ky = 0.;
    double by = 0.;
    double trackX0 = 0.;
    double trackY0 = 0.;
    double trackMidX = 0.;
    double trackMidY = 0.;
    tree->SetBranchAddress("event", &event);
    tree->SetBranchAddress("types", &types);
    tree->SetBranchAddress("stripIDs", &stripIds);
    tree->SetBranchAddress("waveforms_conv", &waveforms);
    tree->SetBranchAddress("tier_avalanche_ne", &avalanche);
    tree->SetBranchAddress("kx", &kx);
    tree->SetBranchAddress("bx", &bx);
    tree->SetBranchAddress("ky", &ky);
    tree->SetBranchAddress("by", &by);
    tree->SetBranchAddress("track_x0", &trackX0);
    tree->SetBranchAddress("track_y0", &trackY0);
    tree->SetBranchAddress("track_mid_x", &trackMidX);
    tree->SetBranchAddress("track_mid_y", &trackMidY);
    // ===== 3. 创建准备输出并写入元数据与状态 =====
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建径迹单读出条准备输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("prepare_status", "failed").Write();
    TNamed("track_file", trackFile).Write();
    TNamed("definition",
           "tree 逐事例采样 waveforms_conv[s][5*j]（j=0..27，25 ns）；"
           "types==0（X）极性 +1、types==1（Y）极性 -1；条中心 (stripID+0.5)*pitch mm；"
           "x_wave/y_wave 第 0 维为物理条号 0..n_strips-1，第 1 维为 25 ns 采样点；"
           "tierLower/tierUpper/tierCenter 为 5 层 z 边界与中心（mm）。")
        .Write();
    lowerEdges.Write("tierLower");
    upperEdges.Write("tierUpper");
    centers.Write("tierCenter");
    TParameter<double>("pitch", pitch).Write();
    TParameter<int>("n_strips", nStrips).Write();
    TParameter<Long64_t>("count", count).Write();
    TTree events("events", "径迹逐事例单读出条波形与真值");
    double xWave[maxStrips][nSamples]{};
    double yWave[maxStrips][nSamples]{};
    Long64_t truth[nLayers]{};
    events.Branch("event", &event);
    events.Branch("tier_avalanche_ne", truth, "tier_avalanche_ne[5]/L");
    events.Branch("kx", &kx);
    events.Branch("bx", &bx);
    events.Branch("ky", &ky);
    events.Branch("by", &by);
    events.Branch("track_x0", &trackX0);
    events.Branch("track_y0", &trackY0);
    events.Branch("track_mid_x", &trackMidX);
    events.Branch("track_mid_y", &trackMidY);
    const TString xLeaf = TString::Format("x_wave[%d][%d]/D", nStrips, nSamples);
    const TString yLeaf = TString::Format("y_wave[%d][%d]/D", nStrips, nSamples);
    events.Branch("x_wave", &xWave[0][0], xLeaf.Data());
    events.Branch("y_wave", &yWave[0][0], yLeaf.Data());
    // ===== 4. 逐事例采样 28 点波形、翻正 Y 极性并写入 events =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        if (tree->GetEntry(entry) <= 0) {
            std::cerr << "无法读取径迹事例：" << entry << '\n';
            return;
        }
        if (!types || !stripIds || !waveforms || !avalanche ||
            types->size() != stripIds->size() || types->size() != waveforms->size() ||
            avalanche->size() != static_cast<size_t>(nLayers)) {
            std::cerr << "事例 " << entry << " 向量长度无效。\n";
            return;
        }
        for (int strip = 0; strip < nStrips; ++strip) {
            for (int sample = 0; sample < nSamples; ++sample) {
                xWave[strip][sample] = 0.;
                yWave[strip][sample] = 0.;
            }
        }
        for (size_t s = 0; s < types->size(); ++s) {
            const int type = (*types)[s];
            const int strip = (*stripIds)[s];
            if ((type != 0 && type != 1) || strip < 0 || strip >= nStrips ||
                (*waveforms)[s].size() < static_cast<size_t>(nSamples5ns)) {
                std::cerr << "事例 " << entry << " 第 " << s << " 条类型、编号或波形长度无效。\n";
                return;
            }
            for (int sample = 0; sample < nSamples; ++sample) {
                if (type == 0) {
                    xWave[strip][sample] = (*waveforms)[s][5 * sample];
                } else {
                    yWave[strip][sample] = -(*waveforms)[s][5 * sample];
                }
            }
        }
        for (int layer = 0; layer < nLayers; ++layer)
            truth[layer] = (*avalanche)[layer];
        events.Fill();
    }
    events.Write();
    data->cd();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存径迹单读出条准备输出：" << outputFile << '\n';
        return;
    }
    data->cd();
    TNamed("prepare_status", "success").Write("", TObject::kOverwrite);
}
