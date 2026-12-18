#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TVectorD.h>
#include <algorithm>
#include <filesystem>
#include <iostream>
#include <vector>

// 输入约定：trackFile 的 tree 含 event、types、waveforms_conv、tier_avalanche_ne、kx、bx、ky、by、
// track_mid_x、track_mid_y；simulation_metadata 含 tierLower、tierUpper、tierCenter（5 层，mm）。
// 输出 prepared.root：data/observations 保存 event、tier_avalanche_ne[5]、kx、bx、ky、by、
// track_mid_x、track_mid_y、observed（28 点无噪声 X 总波形）；data/{tierLower,tierUpper,tierCenter}
// 保存层边界元数据，data/prepare_status 记录成功状态。
void garfield_track_xy_ols_prepare_AIinit(const char* trackFile, const char* outputFile,
                                          Long64_t maxEntries = 0) {
    const int nSamples = 28;
    const int nLayers = 5;
    // ===== 1. 读取径迹树、层边界元数据并设置输入分支 =====
    TFile input(trackFile, "READ");
    auto* tree = input.Get<TTree>("tree");
    auto* metadata = input.Get<TTree>("simulation_metadata");
    if (input.IsZombie() || !tree || !metadata) {
        std::cerr << "无法读取径迹事例或层边界元数据。\n";
        return;
    }
    if (!metadata->GetBranch("tierLower") || !metadata->GetBranch("tierUpper") ||
        !metadata->GetBranch("tierCenter")) {
        std::cerr << "缺少 tierLower/tierUpper/tierCenter 元数据。\n";
        return;
    }
    std::vector<double>* tierLower = nullptr;
    std::vector<double>* tierUpper = nullptr;
    std::vector<double>* tierCenter = nullptr;
    metadata->SetBranchAddress("tierLower", &tierLower);
    metadata->SetBranchAddress("tierUpper", &tierUpper);
    metadata->SetBranchAddress("tierCenter", &tierCenter);
    if (metadata->GetEntry(0) <= 0) {
        std::cerr << "无法读取层边界元数据。\n";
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
    tree->SetBranchStatus("*", 0);
    for (const char* name : {"event", "types", "waveforms_conv", "tier_avalanche_ne", "kx", "bx",
                             "ky", "by", "track_mid_x", "track_mid_y"})
        tree->SetBranchStatus(name, 1);
    int event = 0;
    std::vector<int>* types = nullptr;
    std::vector<std::vector<double>>* waveforms = nullptr;
    std::vector<Long64_t>* avalanche = nullptr;
    double kx = 0.;
    double bx = 0.;
    double ky = 0.;
    double by = 0.;
    double trackMidX = 0.;
    double trackMidY = 0.;
    tree->SetBranchAddress("event", &event);
    tree->SetBranchAddress("types", &types);
    tree->SetBranchAddress("waveforms_conv", &waveforms);
    tree->SetBranchAddress("tier_avalanche_ne", &avalanche);
    tree->SetBranchAddress("kx", &kx);
    tree->SetBranchAddress("bx", &bx);
    tree->SetBranchAddress("ky", &ky);
    tree->SetBranchAddress("by", &by);
    tree->SetBranchAddress("track_mid_x", &trackMidX);
    tree->SetBranchAddress("track_mid_y", &trackMidY);
    const Long64_t count = maxEntries > 0
        ? std::min(maxEntries, tree->GetEntries())
        : tree->GetEntries();
    // ===== 2. 创建准备文件并写入观测树与层边界元数据 =====
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建径迹准备输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("prepare_status", "failed").Write();
    TNamed("track_file", trackFile).Write();
    TNamed("definition",
        "观测为无噪声 28 点 X 总波形 y[j]=sum_{types[s]==0} waveforms_conv[s][5j]（j=0..27，25 ns）；"
        "真值为 tier_avalanche_ne[5]；直线参数 kx、bx、ky、by 描述 x=kx*z+bx、y=ky*z+by；"
        "tierLower、tierUpper、tierCenter 为 5 层 z 边界与中心（mm）。").Write();
    lowerEdges.Write("tierLower");
    upperEdges.Write("tierUpper");
    centers.Write("tierCenter");
    TParameter<Long64_t>("count", count).Write();
    TTree observations("observations", "逐径迹无噪声 X 总波形、真值与直线参数");
    Long64_t truth[nLayers]{};
    std::vector<double> observed(nSamples);
    observations.Branch("event", &event);
    observations.Branch("tier_avalanche_ne", truth, "tier_avalanche_ne[5]/L");
    observations.Branch("kx", &kx);
    observations.Branch("bx", &bx);
    observations.Branch("ky", &ky);
    observations.Branch("by", &by);
    observations.Branch("track_mid_x", &trackMidX);
    observations.Branch("track_mid_y", &trackMidY);
    observations.Branch("observed", &observed);
    // ===== 3. 逐径迹提取观测波形与真值写入 observations =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        tree->GetEntry(entry);
        // 【定义】y[j] 为所有 types==0 的 X 条波形在 5*j 索引处求和，覆盖 0–675 ns。
        for (int sample = 0; sample < nSamples; ++sample) {
            double sum = 0.;
            for (size_t strip = 0; strip < types->size(); ++strip) {
                if ((*types)[strip] == 0)
                    sum += (*waveforms)[strip][5 * sample];
            }
            observed[sample] = sum;
        }
        for (int layer = 0; layer < nLayers; ++layer)
            truth[layer] = (*avalanche)[layer];
        observations.Fill();
    }
    observations.Write();
    data->cd();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存径迹准备输出：" << outputFile << '\n';
        return;
    }
    TNamed("prepare_status", "success").Write("", TObject::kOverwrite);
}
