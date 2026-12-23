#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <iostream>
#include <vector>

// 输入约定：tier_dir/tier0..4.root 为 templates_uniform 无噪模拟，tree 含 5 根 X 条 sigx0..4_conv
// （140 点 5 ns 网格）；tree 与 tree2、tree3 逐条对齐，tree3 含 x0、y0、z0，tree2 含 te1，
// simulation_metadata 含 tierLower、tierUpper、tierCenter；x0、y0 为电离层单周期初始坐标
// （mm，x0∈[0.80,1.20]，y0∈[0.80,1.20]）。本宏按此约定读取。
// 输出 data/training 与 data/validation：event、layer、ne、x0、y0、z0、te1、total_signal(28 点)、
// total_signal_5ns(140 点)；data/{tier_lower,tier_upper,tier_center} 为 5 层 z 边界与中心。
void garfield_five_layer_xy_ols_prepare_AIinit(const char* tier_dir, const char* output_file,
                                               Long64_t max_entries_per_layer = 0) {
    constexpr int kLayers = 5;
    constexpr int kSamples = 28;
    constexpr int kSamples5ns = 140;
    constexpr int kStrips = 5;
    // ===== 1. 打开输出并写元数据 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建五层预处理文件：" << output_file << '\n';
        return;
    }
    auto* data_directory = output.mkdir("data");
    data_directory->cd();
    TNamed("prepare_status", "failed").Write();
    TNamed("tier_dir", tier_dir).Write();
    TNamed("definition",
           "templates_uniform tier0–4 的 ne>0 事例按 event%2 拆分：偶数训练、奇数验证。"
           "total_signal[j]=sum_{s=0..4} sigx{s}_conv[5j]"
           "（j=0..27，X 保持原极性，单位电子）；"
           "total_signal_5ns[m]=sum_{s=0..4} sigx{s}_conv[m]"
           "（m=0..139，5 ns 网格）。x0、y0、z0 为 tree3 初始坐标（mm），"
           "te1 为 tree2 漂移时间（ns）；tier_lower/upper/center 为 5 层 z 边界与中心（mm）。")
        .Write();
    // 【定义】sample_time_ns 为 28 维采样时刻（ns），sample_time_ns[j]=25*j，j=0..27。
    TVectorD vec_sample_time(kSamples);
    for (int i_t = 0; i_t < kSamples; ++i_t)
        vec_sample_time(i_t) = 25. * i_t;
    vec_sample_time.Write("sample_time_ns");
    // ===== 2. 建立训练与验证事例树 =====
    TTree t_training("training", "五层纯 OLS 训练事例");
    TTree t_validation("validation", "五层纯 OLS 验证事例");
    int event = 0;
    int layer = 0;
    int ne = 0;
    double x0 = 0.;
    double y0 = 0.;
    double z0 = 0.;
    double te1 = 0.;
    // 【定义】total_signal 为 28 维 TVectorD：total_signal[j]=Σ_{s=0..4} sigx{s}_conv[5j]，单位电子。
    TVectorD vec_total_signal(kSamples);
    // 【定义】total_signal_5ns 为 140 维 TVectorD：total_signal_5ns[m]=Σ_{s=0..4} sigx{s}_conv[m]。
    TVectorD vec_total_signal_5ns(kSamples5ns);
    t_training.Branch("event", &event);
    t_training.Branch("layer", &layer);
    t_training.Branch("ne", &ne);
    t_training.Branch("x0", &x0);
    t_training.Branch("y0", &y0);
    t_training.Branch("z0", &z0);
    t_training.Branch("te1", &te1);
    t_training.Branch("total_signal", &vec_total_signal, 32000, 0);
    t_training.Branch("total_signal_5ns", &vec_total_signal_5ns, 32000, 0);
    t_validation.Branch("event", &event);
    t_validation.Branch("layer", &layer);
    t_validation.Branch("ne", &ne);
    t_validation.Branch("x0", &x0);
    t_validation.Branch("y0", &y0);
    t_validation.Branch("z0", &z0);
    t_validation.Branch("te1", &te1);
    t_validation.Branch("total_signal", &vec_total_signal, 32000, 0);
    t_validation.Branch("total_signal_5ns", &vec_total_signal_5ns, 32000, 0);
    TVectorD vec_tier_lower(kLayers);
    TVectorD vec_tier_upper(kLayers);
    TVectorD vec_tier_center(kLayers);
    // ===== 3. 逐层读取 tier 并按 event%2 拆分 =====
    Long64_t training_count = 0;
    Long64_t validation_count = 0;
    for (int i_tier = 0; i_tier < kLayers; ++i_tier) {
        TFile tier_input(TString::Format("%s/tier%d.root", tier_dir, i_tier).Data(), "READ");
        auto* waves_tree = tier_input.Get<TTree>("tree");
        auto* endpoints_tree = tier_input.Get<TTree>("tree2");
        auto* initial_tree = tier_input.Get<TTree>("tree3");
        if (tier_input.IsZombie() || !waves_tree || !endpoints_tree || !initial_tree) {
            std::cerr << "无法打开 tier 文件或事例树：tier" << i_tier << '\n';
            return;
        }
        if (i_tier == 0) {
            auto* metadata_tree = tier_input.Get<TTree>("simulation_metadata");
            std::vector<double>* tier_lower_ptr = nullptr;
            std::vector<double>* tier_upper_ptr = nullptr;
            std::vector<double>* tier_center_ptr = nullptr;
            if (!metadata_tree) {
                std::cerr << "缺少 simulation_metadata 树：tier0\n";
                return;
            }
            metadata_tree->SetBranchAddress("tierLower", &tier_lower_ptr);
            metadata_tree->SetBranchAddress("tierUpper", &tier_upper_ptr);
            metadata_tree->SetBranchAddress("tierCenter", &tier_center_ptr);
            if (metadata_tree->GetEntry(0) <= 0 || !tier_lower_ptr || !tier_upper_ptr || !tier_center_ptr ||
                static_cast<int>(tier_lower_ptr->size()) != kLayers ||
                static_cast<int>(tier_upper_ptr->size()) != kLayers ||
                static_cast<int>(tier_center_ptr->size()) != kLayers) {
                std::cerr << "无法读取有效的 tierLower/tierUpper/tierCenter 元数据。\n";
                return;
            }
            for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                vec_tier_lower(i_layer) = (*tier_lower_ptr)[i_layer];
                vec_tier_upper(i_layer) = (*tier_upper_ptr)[i_layer];
                vec_tier_center(i_layer) = (*tier_center_ptr)[i_layer];
            }
        }
        std::vector<double>* vec_strip_x[kStrips]{};
        waves_tree->SetBranchAddress("event", &event);
        waves_tree->SetBranchAddress("layer", &layer);
        waves_tree->SetBranchAddress("ne", &ne);
        for (int i_strip = 0; i_strip < kStrips; ++i_strip)
            waves_tree->SetBranchAddress(TString::Format("sigx%d_conv", i_strip), &vec_strip_x[i_strip]);
        endpoints_tree->SetBranchAddress("te1", &te1);
        initial_tree->SetBranchAddress("x0", &x0);
        initial_tree->SetBranchAddress("y0", &y0);
        initial_tree->SetBranchAddress("z0", &z0);
        const Long64_t all_entries = waves_tree->GetEntries();
        const Long64_t entry_count =
            max_entries_per_layer > 0 ? std::min(max_entries_per_layer, all_entries) : all_entries;
        for (Long64_t i_evt = 0; i_evt < entry_count; ++i_evt) {
            waves_tree->GetEntry(i_evt);
            endpoints_tree->GetEntry(i_evt);
            initial_tree->GetEntry(i_evt);
            if (ne <= 0)
                continue;
            for (int i_t = 0; i_t < kSamples5ns; ++i_t) {
                double sample_sum = 0.;
                for (int i_strip = 0; i_strip < kStrips; ++i_strip)
                    sample_sum += (*vec_strip_x[i_strip])[i_t];
                vec_total_signal_5ns(i_t) = sample_sum;
            }
            for (int i_t = 0; i_t < kSamples; ++i_t)
                vec_total_signal(i_t) = vec_total_signal_5ns(5 * i_t);
            if (event % 2 == 0) {
                t_training.Fill();
                ++training_count;
            } else {
                t_validation.Fill();
                ++validation_count;
            }
        }
    }
    // ===== 4. 保存事例树、元数据与计数并写成功状态 =====
    data_directory->cd();
    vec_tier_lower.Write("tier_lower");
    vec_tier_upper.Write("tier_upper");
    vec_tier_center.Write("tier_center");
    TParameter<Long64_t>("training_count", training_count).Write();
    TParameter<Long64_t>("validation_count", validation_count).Write();
    if (t_training.Write() <= 0 || t_validation.Write() <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存五层预处理文件：" << output_file << '\n';
        return;
    }
    data_directory->cd();
    TNamed("prepare_status", "success").Write("", TObject::kOverwrite);
}
