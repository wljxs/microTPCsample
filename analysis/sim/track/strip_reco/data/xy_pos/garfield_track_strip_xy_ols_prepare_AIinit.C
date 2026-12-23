#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <iostream>
#include <random>
#include <vector>
#include <TSystem.h>

// 输入约定：trackFile 的 tree 含 event、types、stripIDs、waveforms_conv（140 点 5 ns 网格）、
// tier_avalanche_ne[5]、kx、bx、ky、by、track_x0、track_y0、track_mid_x、track_mid_y；
// simulation_metadata 含 tierLower、tierUpper、tierCenter（5 层，mm）、pitch（条距 mm）与 nStrips。
// 输出 prepared.root data/events：逐事例 event、tier_avalanche_ne[5]、kx、bx、ky、by、
// track_x0、track_y0、track_mid_x、track_mid_y、x_wave[nStrips][28]、y_wave[nStrips][28]。
// 波形由 waveforms_conv[s][5*j] 取 25 ns 采样 28 点（j=0..27）；types==0（X）乘 +1、types==1（Y）
// 乘 -1，与单电子模板极性一致；条中心 (stripID+0.5)*pitch mm，未读出条置零。
// 加噪条件：adcSigma > 0 时仅对活跃条逐点叠加独立高斯噪声，原始标准差 adcSigma/waveformScale，
// X/Y 分别使用 seedX/seedY 的 mt19937_64 与独立 normal_distribution(0,1)，空条保持 0。
// data 另存 tierLower/tierUpper/tierCenter/pitch/n_strips/count、adc_sigma/waveform_scale/
// noise_seed_x/noise_seed_y/noise_mode 与 prepare_status。
void garfield_track_strip_xy_ols_prepare_AIinit(const char* track_file, const char* output_file,
                                                 Long64_t max_entries = 0, double adc_sigma = 0.0,
                                                 double waveformScale = 4200.0,
                                                 unsigned long long seed_x = 20261019ULL,
                                                 unsigned long long seed_y = 20261020ULL) {
    const int nLayers = 5;
    const int n_samples = 28;
    const int n_samples5ns = 140;
    const int max_strips = 32;
    // ===== 1. 读取层边界、条距与条数元数据 =====
    TFile input(track_file, "READ");
    auto* tree = input.Get<TTree>("tree");
    auto* metadata = input.Get<TTree>("simulation_metadata");
    if (input.IsZombie() || !tree || !metadata) {
        std::cerr << "无法读取径迹事例或模拟元数据：" << track_file << '\n';
        return;
    }
    for (const char* name : {"tierLower", "tierUpper", "tierCenter", "pitch"}) {
        if (!metadata->GetBranch(name)) {
            std::cerr << "模拟元数据缺少分支：" << name << '\n';
            return;
        }
    }
    std::vector<double>* vec_tier_lower = nullptr;
    std::vector<double>* vec_tier_upper = nullptr;
    std::vector<double>* vec_tier_center = nullptr;
    double pitch = 0.;
    int n_strips = 0;
    metadata->SetBranchAddress("tierLower", &vec_tier_lower);
    metadata->SetBranchAddress("tierUpper", &vec_tier_upper);
    metadata->SetBranchAddress("tierCenter", &vec_tier_center);
    metadata->SetBranchAddress("pitch", &pitch);
    const bool has_strip_count = metadata->GetBranch("nStrips") != nullptr;
    if (has_strip_count)
        metadata->SetBranchAddress("nStrips", &n_strips);
    if (metadata->GetEntry(0) <= 0) {
        std::cerr << "无法读取模拟元数据条目：" << track_file << '\n';
        return;
    }
    if (!vec_tier_lower || !vec_tier_upper || !vec_tier_center ||
        static_cast<int>(vec_tier_lower->size()) < nLayers ||
        static_cast<int>(vec_tier_upper->size()) < nLayers ||
        static_cast<int>(vec_tier_center->size()) < nLayers || !(pitch > 0.)) {
        std::cerr << "层边界或条距元数据无效：" << track_file << '\n';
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
    const Long64_t total_entries = tree->GetEntries();
    const Long64_t count = max_entries > 0 ? std::min(max_entries, total_entries) : total_entries;
    if (!has_strip_count) {
        tree->SetBranchStatus("*", 0);
        tree->SetBranchStatus("stripIDs", 1);
        std::vector<int>* scan_ids = nullptr;
        tree->SetBranchAddress("stripIDs", &scan_ids);
        int max_id = -1;
        for (Long64_t entry = 0; entry < count; ++entry) {
            if (tree->GetEntry(entry) <= 0 || !scan_ids) {
                std::cerr << "扫描 stripIDs 失败：" << entry << '\n';
                return;
            }
            for (int i_event : *scan_ids)
                max_id = std::max(max_id, i_event);
        }
        tree->ResetBranchAddresses();
        n_strips = max_id + 1;
    }
    if (n_strips <= 0 || n_strips > max_strips) {
        std::cerr << "条数无效：" << n_strips << '\n';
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
    std::vector<int>* strip_ids = nullptr;
    std::vector<std::vector<double>>* waveforms = nullptr;
    std::vector<Long64_t>* avalanche = nullptr;
    double kx = 0.;
    double bx = 0.;
    double ky = 0.;
    double by = 0.;
    double track_x0 = 0.;
    double track_y0 = 0.;
    double track_mid_x = 0.;
    double track_mid_y = 0.;
    tree->SetBranchAddress("event", &event);
    tree->SetBranchAddress("types", &types);
    tree->SetBranchAddress("stripIDs", &strip_ids);
    tree->SetBranchAddress("waveforms_conv", &waveforms);
    tree->SetBranchAddress("tier_avalanche_ne", &avalanche);
    tree->SetBranchAddress("kx", &kx);
    tree->SetBranchAddress("bx", &bx);
    tree->SetBranchAddress("ky", &ky);
    tree->SetBranchAddress("by", &by);
    tree->SetBranchAddress("track_x0", &track_x0);
    tree->SetBranchAddress("track_y0", &track_y0);
    tree->SetBranchAddress("track_mid_x", &track_mid_x);
    tree->SetBranchAddress("track_mid_y", &track_mid_y);
    // ===== 3. 创建准备输出并写入元数据与状态 =====
    const bool use_add_noise = adc_sigma > 0.0;
    const double sigma_raw = use_add_noise ? adc_sigma / waveformScale : 0.0;
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建径迹单读出条准备输出：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("prepare_status", "failed").Write();
    TNamed("track_file", track_file).Write();
    TString definition =
        "tree 逐事例采样 waveforms_conv[s][5*j]（j=0..27，25 ns）；"
        "types==0（X）极性 +1、types==1（Y）极性 -1；条中心 (stripID+0.5)*pitch mm；"
        "x_wave/y_wave 第 0 维为物理条号 0..n_strips-1，第 1 维为 25 ns 采样点；"
        "tierLower/tierUpper/tierCenter 为 5 层 z 边界与中心（mm）；";
    if (use_add_noise)
        definition += "noise_mode=active_strips：仅活跃条按方向逐点叠加 std=adc_sigma/waveform_scale "
                      "的独立高斯噪声，X/Y 种子为 noise_seed_x/noise_seed_y，空条保持 0。";
    else
        definition += "noise_mode=noiseless：不叠加噪声，空条保持 0。";
    TNamed("definition", definition.Data()).Write();
    lower_edges.Write("tierLower");
    upper_edges.Write("tierUpper");
    centers.Write("tierCenter");
    TParameter<double>("pitch", pitch).Write();
    TParameter<int>("n_strips", n_strips).Write();
    TParameter<Long64_t>("count", count).Write();
    TParameter<double>("adc_sigma", adc_sigma).Write();
    TParameter<double>("waveform_scale", waveformScale).Write();
    TParameter<Long64_t>("noise_seed_x", static_cast<Long64_t>(seed_x)).Write();
    TParameter<Long64_t>("noise_seed_y", static_cast<Long64_t>(seed_y)).Write();
    TNamed("noise_mode", use_add_noise ? "active_strips" : "noiseless").Write();
    TTree events("events", "径迹逐事例单读出条波形与真值");
    double x_wave[max_strips][n_samples]{};
    double y_wave[max_strips][n_samples]{};
    Long64_t truth[nLayers]{};
    events.Branch("event", &event);
    events.Branch("tier_avalanche_ne", truth, "tier_avalanche_ne[5]/L");
    events.Branch("kx", &kx);
    events.Branch("bx", &bx);
    events.Branch("ky", &ky);
    events.Branch("by", &by);
    events.Branch("track_x0", &track_x0);
    events.Branch("track_y0", &track_y0);
    events.Branch("track_mid_x", &track_mid_x);
    events.Branch("track_mid_y", &track_mid_y);
    const TString x_leaf = TString::Format("x_wave[%d][%d]/D", n_strips, n_samples);
    const TString y_leaf = TString::Format("y_wave[%d][%d]/D", n_strips, n_samples);
    events.Branch("x_wave", &x_wave[0][0], x_leaf.Data());
    events.Branch("y_wave", &y_wave[0][0], y_leaf.Data());
    // 每个方向独立分布对象，避免 normal_distribution 缓存值跨方向干扰随机数序列。
    std::mt19937_64 rng_x(seed_x);
    std::mt19937_64 rng_y(seed_y);
    std::normal_distribution<double> normal_x(0.0, 1.0);
    std::normal_distribution<double> normal_y(0.0, 1.0);
    // ===== 4. 逐事例采样 28 点波形、翻正 Y 极性并写入 events =====
    for (Long64_t entry = 0; entry < count; ++entry) {
        if (tree->GetEntry(entry) <= 0) {
            std::cerr << "无法读取径迹事例：" << entry << '\n';
            return;
        }
        if (!types || !strip_ids || !waveforms || !avalanche ||
            types->size() != strip_ids->size() || types->size() != waveforms->size() ||
            avalanche->size() != static_cast<size_t>(nLayers)) {
            std::cerr << "事例 " << entry << " 向量长度无效。\n";
            return;
        }
        for (int i_strip = 0; i_strip < n_strips; ++i_strip) {
            for (int i_sample = 0; i_sample < n_samples; ++i_sample) {
                x_wave[i_strip][i_sample] = 0.;
                y_wave[i_strip][i_sample] = 0.;
            }
        }
        for (size_t i_entry = 0; i_entry < types->size(); ++i_entry) {
            const int type = (*types)[i_entry];
            const int i_strip = (*strip_ids)[i_entry];
            if ((type != 0 && type != 1) || i_strip < 0 || i_strip >= n_strips ||
                (*waveforms)[i_entry].size() < static_cast<size_t>(n_samples5ns)) {
                std::cerr << "事例 " << entry << " 第 " << i_entry << " 条类型、编号或波形长度无效。\n";
                return;
            }
            for (int i_sample = 0; i_sample < n_samples; ++i_sample) {
                if (type == 0) {
                    x_wave[i_strip][i_sample] = (*waveforms)[i_entry][5 * i_sample];
                    if (use_add_noise)
                        x_wave[i_strip][i_sample] += sigma_raw * normal_x(rng_x);
                } else {
                    y_wave[i_strip][i_sample] = -(*waveforms)[i_entry][5 * i_sample];
                    if (use_add_noise)
                        y_wave[i_strip][i_sample] += sigma_raw * normal_y(rng_y);
                }
            }
        }
        for (int i_layer = 0; i_layer < nLayers; ++i_layer)
            truth[i_layer] = (*avalanche)[i_layer];
        events.Fill();
    }
    events.Write();
    data->cd();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存径迹单读出条准备输出：" << output_file << '\n';
        return;
    }
    data->cd();
    TNamed("prepare_status", "success").Write("", TObject::kOverwrite);
}
