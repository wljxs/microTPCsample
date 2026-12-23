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

// 输入约定：tier_dir/tier0..4.root 的 tree 含 sigx1..3_conv、sigy1..3_conv（140 点 5 ns 网格）与
// x_strip、y_strip；tree2 含 xe1、ye1、te1；tree3 含 x0、y0、z0。tree/tree2/tree3 逐条对齐。
// X 局部条映射：sigx1_conv→x_strip-1，sigx2_conv→x_strip，sigx3_conv→x_strip+1；
// Y 局部条映射：sigy1_conv→y_strip-1，sigy2_conv→y_strip，sigy3_conv→y_strip+1 并取负号。
// 输出 data/training 与 data/validation：event、layer、ne、x0、y0、z0、xe1、ye1、te1、
// x_strip、y_strip、x_wave[5][28]、y_wave[5][28]（25 ns 采样，28 点）、
// x_wave_5ns[5][140]、y_wave_5ns[5][140]（5 ns 采样，140 点，单位电子，Y 已翻正）。
void garfield_se_strip_xy_ols_prepare_AIinit(const char* tier_dir, const char* output_file,
                                             Long64_t max_entries_per_layer = 0) {
    constexpr int kLayers = 5;
    constexpr int kStrips = 5;
    constexpr int kSamples = 28;
    constexpr int kSamples5ns = 140;
    constexpr int kLocalStrips = 3;
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建单电子单读出条预处理文件：" << output_file << '\n';
        return;
    }
    auto* dir_data = file_out.mkdir("data");
    dir_data->cd();
    TNamed("prepare_status", "failed").Write();
    TNamed("tier_dir", tier_dir).Write();
    TNamed("definition",
           "templates_uniform tier0–4 的 ne>0 事例按 event%2 拆分：偶数训练、奇数验证；"
           "五根物理读出条中心 (s+0.5)*0.40 mm；X 局部 sigx1..3_conv 映射到 x_strip-1..x_strip+1；"
           "Y 局部 sigy1..3_conv 映射到 y_strip-1..y_strip+1 并乘 -1；"
           "x_wave[s][j]、y_wave[s][j] 为物理条 s 在 25j ns 的 28 点波形（单位电子）；"
           "x_wave_5ns[s][m]、y_wave_5ns[s][m] 为物理条 s 在 5m ns 的 140 点波形（同极性）；"
           "z0 取自 tree3，te1 取自 tree2。")
        .Write();
    TTree t_training("training", "单电子单读出条训练事例");
    TTree t_validation("validation", "单电子单读出条验证事例");
    int event = 0;
    int layer = 0;
    int ne = 0;
    int x_strip = 0;
    int y_strip = 0;
    double x0 = 0.;
    double y0 = 0.;
    double z0 = 0.;
    double xe1 = 0.;
    double ye1 = 0.;
    double te1 = 0.;
    // 【定义】x_wave/y_wave 的第 0 维为物理读出条 s=0..4，第 1 维为 25 ns 采样点 j=0..27；
    // x_wave_5ns/y_wave_5ns 第 1 维为 5 ns 采样点 m=0..139，与 25 ns 采样点满足 m=5*j。
    double arr_x_wave[kStrips][kSamples]{};
    double arr_y_wave[kStrips][kSamples]{};
    double arr_x_wave_5ns[kStrips][kSamples5ns]{};
    double arr_y_wave_5ns[kStrips][kSamples5ns]{};
    for (TTree* p_tree : {&t_training, &t_validation}) {
        p_tree->Branch("event", &event);
        p_tree->Branch("layer", &layer);
        p_tree->Branch("ne", &ne);
        p_tree->Branch("x0", &x0);
        p_tree->Branch("y0", &y0);
        p_tree->Branch("z0", &z0);
        p_tree->Branch("xe1", &xe1);
        p_tree->Branch("ye1", &ye1);
        p_tree->Branch("te1", &te1);
        p_tree->Branch("x_strip", &x_strip);
        p_tree->Branch("y_strip", &y_strip);
        p_tree->Branch("x_wave", &arr_x_wave[0][0], "x_wave[5][28]/D");
        p_tree->Branch("y_wave", &arr_y_wave[0][0], "y_wave[5][28]/D");
        p_tree->Branch("x_wave_5ns", &arr_x_wave_5ns[0][0], "x_wave_5ns[5][140]/D");
        p_tree->Branch("y_wave_5ns", &arr_y_wave_5ns[0][0], "y_wave_5ns[5][140]/D");
    }
    Long64_t training_count = 0;
    Long64_t validation_count = 0;
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        TFile file_in(TString::Format("%s/tier%d.root", tier_dir, i_layer).Data(), "READ");
        auto* t_waves = file_in.Get<TTree>("tree");
        auto* t_endpoints = file_in.Get<TTree>("tree2");
        auto* t_initial = file_in.Get<TTree>("tree3");
        if (file_in.IsZombie() || !t_waves || !t_endpoints || !t_initial) {
            std::cerr << "无法打开 tier 文件或事例树：tier" << i_layer << '\n';
            return;
        }
        std::vector<double>* arr_local_x[kLocalStrips]{};
        std::vector<double>* arr_local_y[kLocalStrips]{};
        t_waves->SetBranchAddress("event", &event);
        t_waves->SetBranchAddress("layer", &layer);
        t_waves->SetBranchAddress("ne", &ne);
        t_waves->SetBranchAddress("x_strip", &x_strip);
        t_waves->SetBranchAddress("y_strip", &y_strip);
        for (int i_local = 0; i_local < kLocalStrips; ++i_local) {
            t_waves->SetBranchAddress(TString::Format("sigx%d_conv", i_local + 1), &arr_local_x[i_local]);
            t_waves->SetBranchAddress(TString::Format("sigy%d_conv", i_local + 1), &arr_local_y[i_local]);
        }
        t_endpoints->SetBranchAddress("xe1", &xe1);
        t_endpoints->SetBranchAddress("ye1", &ye1);
        t_endpoints->SetBranchAddress("te1", &te1);
        t_initial->SetBranchAddress("x0", &x0);
        t_initial->SetBranchAddress("y0", &y0);
        t_initial->SetBranchAddress("z0", &z0);
        const Long64_t all_entries = t_waves->GetEntries();
        const Long64_t entries =
            max_entries_per_layer > 0 ? std::min(max_entries_per_layer, all_entries) : all_entries;
        for (Long64_t i_entry = 0; i_entry < entries; ++i_entry) {
            t_waves->GetEntry(i_entry);
            t_endpoints->GetEntry(i_entry);
            t_initial->GetEntry(i_entry);
            if (ne <= 0)
                continue;
            for (int i_strip = 0; i_strip < kStrips; ++i_strip) {
                for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
                    arr_x_wave[i_strip][i_sample] = 0.;
                    arr_y_wave[i_strip][i_sample] = 0.;
                }
                for (int i_sample = 0; i_sample < kSamples5ns; ++i_sample) {
                    arr_x_wave_5ns[i_strip][i_sample] = 0.;
                    arr_y_wave_5ns[i_strip][i_sample] = 0.;
                }
            }
            bool is_valid_wave = true;
            for (int i_local = 0; i_local < kLocalStrips; ++i_local) {
                if (!arr_local_x[i_local] || !arr_local_y[i_local] ||
                    arr_local_x[i_local]->size() < static_cast<size_t>(kSamples5ns) ||
                    arr_local_y[i_local]->size() < static_cast<size_t>(kSamples5ns)) {
                    is_valid_wave = false;
                    break;
                }
                const int physical_x = x_strip - 1 + i_local;
                const int physical_y = y_strip - 1 + i_local;
                if (physical_x >= 0 && physical_x < kStrips) {
                    for (int i_sample = 0; i_sample < kSamples; ++i_sample)
                        arr_x_wave[physical_x][i_sample] = arr_local_x[i_local]->at(5 * i_sample);
                    for (int i_sample = 0; i_sample < kSamples5ns; ++i_sample)
                        arr_x_wave_5ns[physical_x][i_sample] = arr_local_x[i_local]->at(i_sample);
                }
                if (physical_y >= 0 && physical_y < kStrips) {
                    for (int i_sample = 0; i_sample < kSamples; ++i_sample)
                        arr_y_wave[physical_y][i_sample] = -arr_local_y[i_local]->at(5 * i_sample);
                    for (int i_sample = 0; i_sample < kSamples5ns; ++i_sample)
                        arr_y_wave_5ns[physical_y][i_sample] = -arr_local_y[i_local]->at(i_sample);
                }
            }
            if (!is_valid_wave) {
                std::cerr << "tier" << i_layer << " entry " << i_entry << " 波形长度无效。\n";
                return;
            }
            if (event % 2 == 0) {
                t_training.Fill();
                ++training_count;
            } else {
                t_validation.Fill();
                ++validation_count;
            }
        }
    }
    dir_data->cd();
    TParameter<Long64_t>("training_count", training_count).Write();
    TParameter<Long64_t>("validation_count", validation_count).Write();
    if (t_training.Write() <= 0 || t_validation.Write() <= 0 || file_out.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存单电子单读出条预处理文件：" << output_file << '\n';
        return;
    }
    dir_data->cd();
    TNamed("prepare_status", "success").Write("", TObject::kOverwrite);
}
