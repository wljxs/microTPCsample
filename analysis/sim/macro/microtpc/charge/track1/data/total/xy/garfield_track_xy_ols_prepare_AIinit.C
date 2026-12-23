#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TVectorD.h>
#include <algorithm>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include <TSystem.h>

// 输入约定：trackFile 的 tree 含 event、types、waveforms_conv、tier_avalanche_ne、kx、bx、ky、by、
// track_mid_x、track_mid_y；simulation_metadata 含 tierLower、tierUpper、tierCenter（5 层，mm）。
// 输出 prepared.root：data/observations 保存 event、tier_avalanche_ne[5]、kx、bx、ky、by、
// track_mid_x、track_mid_y、observed（28 点 X 总波形）；data/{tierLower,tierUpper,tierCenter}
// 保存层边界元数据，data/prepare_status 记录成功状态。
// 加噪条件：adcSigma > 0 时原始标准差 adcSigma/waveformScale；noiseMode="sum_active_strips"
// 按活跃 X 条逐条逐点加噪后累加（与 strip prepare 同一遍历顺序和 seedX 严格一致），
// noiseMode="total_once" 在求和后对总波形逐点加噪一次；adcSigma <= 0 时保持无噪。
// data 另存 adc_sigma/waveform_scale/noise_seed_x/noise_mode。
void garfield_track_xy_ols_prepare_AIinit(const char* track_file, const char* output_file,
                                          Long64_t max_entries = 0, double adc_sigma = 0.0,
                                          double waveformScale = 4200.0,
                                          unsigned long long seed_x = 20261019ULL,
                                          const char* noise_mode = "sum_active_strips") {
    const int n_samples = 28;
    const int nLayers = 5;
    // ===== 1. 读取径迹树、层边界元数据并设置输入分支 =====
    TFile input(track_file, "READ");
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
    std::vector<double>* vec_tier_lower = nullptr;
    std::vector<double>* vec_tier_upper = nullptr;
    std::vector<double>* vec_tier_center = nullptr;
    metadata->SetBranchAddress("tierLower", &vec_tier_lower);
    metadata->SetBranchAddress("tierUpper", &vec_tier_upper);
    metadata->SetBranchAddress("tierCenter", &vec_tier_center);
    if (metadata->GetEntry(0) <= 0) {
        std::cerr << "无法读取层边界元数据。\n";
        return;
    }
    TVectorD lower_edges(nLayers);
    TVectorD upper_edges(nLayers);
    TVectorD centers(nLayers);
    for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
        lower_edges(i_layer) = (*vec_tier_lower)[i_layer];
        upper_edges(i_layer) = (*vec_tier_upper)[i_layer];
        centers(i_layer) = (*vec_tier_center)[i_layer];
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
    double track_mid_x = 0.;
    double track_mid_y = 0.;
    tree->SetBranchAddress("event", &event);
    tree->SetBranchAddress("types", &types);
    tree->SetBranchAddress("waveforms_conv", &waveforms);
    tree->SetBranchAddress("tier_avalanche_ne", &avalanche);
    tree->SetBranchAddress("kx", &kx);
    tree->SetBranchAddress("bx", &bx);
    tree->SetBranchAddress("ky", &ky);
    tree->SetBranchAddress("by", &by);
    tree->SetBranchAddress("track_mid_x", &track_mid_x);
    tree->SetBranchAddress("track_mid_y", &track_mid_y);
    const Long64_t count = max_entries > 0
        ? std::min(max_entries, tree->GetEntries())
        : tree->GetEntries();
    // ===== 2. 创建准备文件并写入观测树与层边界元数据 =====
    const bool use_add_noise = adc_sigma > 0.0;
    const double sigma_raw = use_add_noise ? adc_sigma / waveformScale : 0.0;
    const std::string noise_mode_name(noise_mode);
    const bool use_sum_active_strips = noise_mode_name == "sum_active_strips";
    if (use_add_noise && !use_sum_active_strips && noise_mode_name != "total_once") {
        std::cerr << "未知的 noiseMode：" << noise_mode << '\n';
        return;
    }
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建径迹准备输出：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("prepare_status", "failed").Write();
    TNamed("track_file", track_file).Write();
    TNamed("definition",
        "观测为 28 点 X 总波形 y[j]=sum_{types[s]==0} waveforms_conv[s][5j]（j=0..27，25 ns）；"
        "真值为 tier_avalanche_ne[5]；直线参数 kx、bx、ky、by 描述 x=kx*z+bx、y=ky*z+by；"
        "tierLower、tierUpper、tierCenter 为 5 层 z 边界与中心（mm）；"
        "noise_mode=sum_active_strips 时各活跃 X 条先加 std=adc_sigma/waveform_scale 的"
        "独立高斯噪声再求和（与 strip 同序同种子），total_once 为求和后逐点加噪一次，"
        "adc_sigma<=0 时为无噪。").Write();
    lower_edges.Write("tierLower");
    upper_edges.Write("tierUpper");
    centers.Write("tierCenter");
    TParameter<Long64_t>("count", count).Write();
    TParameter<double>("adc_sigma", adc_sigma).Write();
    TParameter<double>("waveform_scale", waveformScale).Write();
    TParameter<Long64_t>("noise_seed_x", static_cast<Long64_t>(seed_x)).Write();
    TNamed("noise_mode", use_add_noise ? noise_mode : "noiseless").Write();
    TTree observations("observations", "逐径迹无噪声 X 总波形、真值与直线参数");
    Long64_t truth[nLayers]{};
    std::vector<double> observed(n_samples);
    observations.Branch("event", &event);
    observations.Branch("tier_avalanche_ne", truth, "tier_avalanche_ne[5]/L");
    observations.Branch("kx", &kx);
    observations.Branch("bx", &bx);
    observations.Branch("ky", &ky);
    observations.Branch("by", &by);
    observations.Branch("track_mid_x", &track_mid_x);
    observations.Branch("track_mid_y", &track_mid_y);
    observations.Branch("observed", &observed);
    std::mt19937_64 rng_x(seed_x);
    std::normal_distribution<double> normal_x(0.0, 1.0);
    // ===== 3. 逐径迹提取观测波形与真值写入 observations =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        tree->GetEntry(entry);
        // 【定义】y[j] 为所有 types==0 的 X 条波形在 5*j 索引处求和，覆盖 0–675 ns。
        if (use_add_noise && use_sum_active_strips) {
            // 与 strip prepare 相同的活跃 X 条顺序和随机数序列：每条逐点先加噪声再累加。
            std::fill(observed.begin(), observed.end(), 0.);
            for (size_t i_strip = 0; i_strip < types->size(); ++i_strip) {
                if ((*types)[i_strip] != 0)
                    continue;
                for (int i_sample = 0; i_sample < n_samples; ++i_sample)
                    observed[i_sample] +=
                        (*waveforms)[i_strip][5 * i_sample] + sigma_raw * normal_x(rng_x);
            }
        } else {
            for (int i_sample = 0; i_sample < n_samples; ++i_sample) {
                double sum = 0.;
                for (size_t i_strip = 0; i_strip < types->size(); ++i_strip) {
                    if ((*types)[i_strip] == 0)
                        sum += (*waveforms)[i_strip][5 * i_sample];
                }
                observed[i_sample] = sum;
            }
            if (use_add_noise)
                for (int i_sample = 0; i_sample < n_samples; ++i_sample)
                    observed[i_sample] += sigma_raw * normal_x(rng_x);
        }
        for (int i_layer = 0; i_layer < nLayers; ++i_layer)
            truth[i_layer] = (*avalanche)[i_layer];
        observations.Fill();
    }
    observations.Write();
    data->cd();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存径迹准备输出：" << output_file << '\n';
        return;
    }
    TNamed("prepare_status", "success").Write("", TObject::kOverwrite);
}
