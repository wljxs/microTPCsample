#include <TFile.h>
#include <TMatrixD.h>
#include <TMatrixDUtils.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

// 输入为 tau=50 ns、5 ns 间隔的 140 点整形波形。
// 直接模拟从 tree_after_conv 读八路波形；抽样从 tree 读 source_entry，从同条目的 tree2/te1 读漂移时延（ns）。
// 抽样库须记录 source_file；合并抽样的 batches 按 batch_index 排列，同批 source_entry 对应同一源库。
// 输出每种模式的 0–675 ns 共 28 点。X 保留极性，Y 取反。正 ne 按 event 的奇偶拆分。
// 邻条筛选只用于直接模拟，且只影响逐条观测；总信号先在模式内求和。maxEntries=0 读取全部。
void garfield_prepare_AIinit(const char* input_file, const char* training_file, const char* validation_file,
                            Long64_t max_entries = 0, bool use_neighbor_cut = true) {
    // ===== 1. 读取模拟输入，抽样事例回读源库波形 =====
    TFile file_in(input_file, "READ");
    const auto* named_coords = file_in.Get<TNamed>("signalCoordinates");
    const bool is_sampled = named_coords && std::string(named_coords->GetTitle()) == "physical_strip";
    auto* t_events = file_in.Get<TTree>(is_sampled ? "tree" : "tree_after_conv");
    if (is_sampled)
        use_neighbor_cut = false;
    if (file_in.IsZombie() || !t_events) {
        std::cerr << "无法读取模拟整形波形：" << input_file << '\n';
        return;
    }
    const char* k_branches[8] = {"sigzero", "sigxtestminus2_after_conv", "sigxtest2_after_conv",
                               "sigxtestminus1_after_conv", "sigxtest1_after_conv", "sigy",
                               "sigytestminus1_after_conv", "sigytest1_after_conv"};
    const char* kModeNames[3] = {"X_center", "X_between", "Y_center"};
    const int kModeSizes[3] = {3, 2, 3};
    const int kModeChannels[3][3] = {{1, 0, 2}, {3, 4, -1}, {6, 5, 7}};
    int event = 0;
    Long64_t source_entry = -1;
    int ne = 0;
    std::vector<double> arr_direct_waveforms[8];
    std::vector<double>* arr_input_waveform[8]{};
    for (int i_chan = 0; i_chan < 8; ++i_chan)
        arr_input_waveform[i_chan] = &arr_direct_waveforms[i_chan];
    auto* t_batches = is_sampled ? file_in.Get<TTree>("batches") : nullptr;
    int batch_index = 0;
    TTree* t_endpoints = nullptr;
    double arrival = 0.; // 漂移到读出面的时间，ns。
    struct LibraryBatch {
        std::string library_file;
        std::string source_file;
        std::vector<Long64_t> vec_source_entries;
        std::vector<std::array<std::array<double, 140>, 8>> arr_shaped_signals;
    };
    std::vector<LibraryBatch> vec_libraries(is_sampled ? (t_batches ? t_batches->GetEntries() : 1) : 0);
    t_events->SetBranchStatus("*", 0);
    t_events->SetBranchStatus("event", 1);
    t_events->SetBranchStatus("ne", 1);
    t_events->SetBranchAddress("event", &event);
    t_events->SetBranchAddress("ne", &ne);
    const Long64_t n_entries = max_entries > 0 ? std::min(max_entries, t_events->GetEntries()) : t_events->GetEntries();
    if (is_sampled) {
        t_events->SetBranchStatus("source_entry", 1);
        t_events->SetBranchAddress("source_entry", &source_entry);
        if (t_batches) {
            t_events->SetBranchStatus("batch_index", 1);
            t_events->SetBranchAddress("batch_index", &batch_index);
            std::string recorded_path;
            std::string* library_file = &recorded_path;
            int recorded_batch = -1;
            t_batches->SetBranchAddress("batch_index", &recorded_batch);
            t_batches->SetBranchAddress("library_file", &library_file);
            for (Long64_t i_entry = 0; i_entry < t_batches->GetEntries(); ++i_entry) {
                if (t_batches->GetEntry(i_entry) <= 0 || recorded_batch != i_entry) {
                    std::cerr << "无法读取合并数据的批次来源。\n";
                    return;
                }
                vec_libraries[i_entry].library_file = *library_file;
            }
            t_batches->ResetBranchAddresses();
        } else {
            const auto* named_library_path = file_in.Get<TNamed>("library_file");
            if (!named_library_path) {
                std::cerr << "无法读取抽样库路径。\n";
                return;
            }
            vec_libraries[0].library_file = named_library_path->GetTitle();
        }
        t_endpoints = file_in.Get<TTree>("tree2");
        if (!t_endpoints) {
            std::cerr << "无法读取漂移时间。\n";
            return;
        }
        t_endpoints->SetBranchStatus("*", 0);
        t_endpoints->SetBranchStatus("te1", 1);
        t_endpoints->SetBranchAddress("te1", &arrival);

        // 先收集各批实际用到的库条目，再按源库顺序读波形，避免对同一数据篮反复随机解压。
        for (Long64_t i_entry = 0; i_entry < n_entries; ++i_entry) {
            if (t_events->GetEntry(i_entry) <= 0 || batch_index < 0 || batch_index >= int(vec_libraries.size())) {
                std::cerr << "无法读取抽样事例的批次和来源编号。\n";
                return;
            }
            if (ne > 0)
                vec_libraries[batch_index].vec_source_entries.push_back(source_entry);
        }
        for (auto& batch : vec_libraries) {
            TFile file_library(batch.library_file.c_str(), "READ");
            const auto* named_source_path = file_library.Get<TNamed>("source_file");
            if (file_library.IsZombie() || !named_source_path) {
                std::cerr << "无法读取抽样库及其来源：" << batch.library_file << '\n';
                return;
            }
            batch.source_file = named_source_path->GetTitle();
            if (batch.vec_source_entries.empty())
                continue;
            TFile file_library_source(batch.source_file.c_str(), "READ");
            auto* t_library_waveforms = file_library_source.Get<TTree>("tree_after_conv");
            if (file_library_source.IsZombie() || !t_library_waveforms) {
                std::cerr << "无法读取完整八路库波形：" << batch.source_file << '\n';
                return;
            }
            auto& vec_requested = batch.vec_source_entries;
            std::sort(vec_requested.begin(), vec_requested.end());
            vec_requested.erase(std::unique(vec_requested.begin(), vec_requested.end()), vec_requested.end());
            batch.arr_shaped_signals.resize(vec_requested.size());
            t_library_waveforms->SetBranchStatus("*", 0);
            std::vector<double> arr_library_signals[8];
            std::vector<double>* arr_shaped_waveform[8]{};
            for (int i_chan = 0; i_chan < 8; ++i_chan) {
                arr_shaped_waveform[i_chan] = &arr_library_signals[i_chan];
                t_library_waveforms->SetBranchStatus(k_branches[i_chan], 1);
                if (t_library_waveforms->SetBranchAddress(k_branches[i_chan], &arr_shaped_waveform[i_chan]) < 0) {
                    std::cerr << "无法读取整形波形分支：" << k_branches[i_chan] << '\n';
                    return;
                }
            }
            for (size_t i_row = 0; i_row < vec_requested.size(); ++i_row) {
                if (t_library_waveforms->GetEntry(vec_requested[i_row]) <= 0) {
                    std::cerr << "无法读取源库波形条目：" << vec_requested[i_row] << '\n';
                    return;
                }
                for (int i_chan = 0; i_chan < 8; ++i_chan) {
                    if (arr_shaped_waveform[i_chan]->size() != 140) {
                        std::cerr << "整形波形时轴不匹配：" << vec_requested[i_row] << '\n';
                        return;
                    }
                    for (int i_t = 0; i_t < 140; ++i_t)
                        batch.arr_shaped_signals[i_row][i_chan][i_t] = (*arr_shaped_waveform[i_chan])[i_t];
                }
            }
            t_library_waveforms->ResetBranchAddresses();
        }
    } else {
        for (int i_chan = 0; i_chan < 8; ++i_chan) {
            t_events->SetBranchStatus(k_branches[i_chan], 1);
            if (t_events->SetBranchAddress(k_branches[i_chan], &arr_input_waveform[i_chan]) < 0) {
                std::cerr << "无法读取整形波形分支：" << k_branches[i_chan] << '\n';
                return;
            }
        }
    }
    // ===== 2. 建立训练和验证输出树 =====
    if (std::string(training_file) == validation_file || !gSystem->AccessPathName(training_file) ||
        !gSystem->AccessPathName(validation_file)) {
        std::cerr << "训练和验证必须使用两个独立的新文件。\n";
        return;
    }
    gSystem->mkdir(gSystem->DirName(training_file), true);
    gSystem->mkdir(gSystem->DirName(validation_file), true);
    TFile file_out(training_file, "CREATE");
    TFile file_out_val(validation_file, "CREATE");
    if (file_out.IsZombie() || file_out_val.IsZombie()) {
        std::cerr << "不能创建前处理文件（不覆盖已有文件）。\n";
        return;
    }
    TFile* arr_sample_files[2] = {&file_out, &file_out_val};
    TTree* arr_gain_trees[2]{};
    TDirectory* arr_dirs_modes[2]{};
    for (int i_sample = 0; i_sample < 2; ++i_sample) {
        arr_sample_files[i_sample]->cd();
        arr_gain_trees[i_sample] = new TTree("gain", "本文件事件的ne，含零增益；合并两文件得到全部增益谱");
        arr_gain_trees[i_sample]->Branch("event", &event);
        arr_gain_trees[i_sample]->Branch("ne", &ne);
        if (is_sampled)
            arr_gain_trees[i_sample]->Branch("source_entry", &source_entry);
        if (t_batches)
            arr_gain_trees[i_sample]->Branch("batch_index", &batch_index);
        arr_dirs_modes[i_sample] = arr_sample_files[i_sample]->mkdir("modes");
    }
    // 树数组第二维为sampleKind：0训练、1验证。
    TTree* arr_mode_trees[3][2]{};
    // 各mode独立持有固定尺寸缓冲，避免逐事件在两条/三条之间反复ResizeTo。
    std::array<TMatrixD, 3> arr_mode_strip_signal; // 每个元素为28×本模式条数的逐条观测。
    std::array<TVectorD, 3> arr_mode_total_signal; // 每个元素为同事件的28点模式总信号。
    // 【定义】meanStripWaveform按列保存各条非零训练波形的平均值，meanTotalWaveform为cut前总信号的训练均值。
    // 先累加信号，再分别除以stripTrainingCount和totalTrainingCount；不按ne归一化。
    std::array<TMatrixD, 3> arr_mean_strip_waveform; // 28×本模式条数，列顺序与strip_signal一致。
    std::array<TVectorD, 3> arr_mean_total_waveform; // 本模式28点训练平均总波形。
    std::array<TVectorD, 3> arr_strip_training_count; // 各条实际参与均值的非零训练事件数。
    Long64_t vec_total_training_count[3]{};
    for (int i_mode = 0; i_mode < 3; ++i_mode) {
        arr_mode_strip_signal[i_mode].ResizeTo(28, kModeSizes[i_mode]);
        arr_mode_total_signal[i_mode].ResizeTo(28);
        arr_mean_strip_waveform[i_mode].ResizeTo(28, kModeSizes[i_mode]);
        arr_mean_total_waveform[i_mode].ResizeTo(28);
        arr_strip_training_count[i_mode].ResizeTo(kModeSizes[i_mode]);
        for (int i_sample = 0; i_sample < 2; ++i_sample) {
            arr_dirs_modes[i_sample]->mkdir(kModeNames[i_mode])->cd();
            auto* t_mode = new TTree(i_sample == 0 ? "training" : "validation", "正ne模式波形：条信号cut失败清零，总信号为cut前求和");
            t_mode->Branch("event", &event);
            t_mode->Branch("ne", &ne);
            if (is_sampled) {
                t_mode->Branch("arrival_ns", &arrival);
                t_mode->Branch("source_entry", &source_entry);
            }
            if (t_batches)
                t_mode->Branch("batch_index", &batch_index);
            t_mode->Branch("strip_signal", &arr_mode_strip_signal[i_mode]);
            t_mode->Branch("total_signal", &arr_mode_total_signal[i_mode]);
            arr_mode_trees[i_mode][i_sample] = t_mode;
        }
    }

    // ===== 3. 降采样、统一极性并划分样本 =====
    for (Long64_t i_entry = 0; i_entry < n_entries; ++i_entry) {
        if (t_events->GetEntry(i_entry) <= 0) {
            std::cerr << "模拟事例读取失败。\n";
            return;
        }
        const int i_sample = event % 2 == 0 ? 0 : 1; // 0为训练，1为验证。
        arr_gain_trees[i_sample]->Fill();
        if (ne <= 0)
            continue;
        if (is_sampled && (t_endpoints->GetEntry(i_entry) <= 0 || !std::isfinite(arrival))) {
            std::cerr << "无法读取同一事例的漂移时间。\n";
            return;
        }
        // 【定义】signal为降采样且统一极性的八路观测，j对应t=25*j ns。
        double mat_signal[8][28]{};
        // 【定义】integral为各条28点信号之和乘25 ns，用于有符号邻条积分比筛选。
        double vec_integral[8]{};
        if (is_sampled) {
            // 【定义】begin/alpha为5ns网格上的整点及小数延迟；直接平移已整形波形，再取25ns采样点。
            const int start_index = std::floor(arrival / 5.);
            const double alpha = arrival / 5. - start_index;
            const auto& batch = vec_libraries[batch_index];
            const auto i_row = std::lower_bound(batch.vec_source_entries.begin(), batch.vec_source_entries.end(), source_entry) - batch.vec_source_entries.begin();
            for (int i_chan = 0; i_chan < 8; ++i_chan) {
                const auto& vec_waveform = batch.arr_shaped_signals[i_row][i_chan];
                for (int i_t = 0; i_t < 28; ++i_t) {
                    const int i_sample = 5 * i_t - start_index;
                    if (i_sample < 0 || i_sample >= 140)
                        continue;
                    double shaped = (1. - alpha) * vec_waveform[i_sample];
                    if (i_sample > 0)
                        shaped += alpha * vec_waveform[i_sample - 1];
                    mat_signal[i_chan][i_t] = (i_chan < 5 ? 1. : -1.) * shaped;
                }
            }
        } else {
            for (int i_chan = 0; i_chan < 8; ++i_chan) {
                if (!arr_input_waveform[i_chan] || arr_input_waveform[i_chan]->size() < 140)
                    throw std::runtime_error(Form("Invalid raw waveform length (<140) at entry %lld, channel %d",
                                                  i_entry, i_chan));
                for (int i_t = 0; i_t < 28; ++i_t)
                    mat_signal[i_chan][i_t] = (i_chan < 5 ? 1. : -1.) * (*arr_input_waveform[i_chan])[5 * i_t];
            }
        }
        if (use_neighbor_cut)
            for (int i_chan = 0; i_chan < 8; ++i_chan)
                for (int i_t = 0; i_t < 28; ++i_t)
                    vec_integral[i_chan] += 25. * mat_signal[i_chan][i_t];
        for (int i_mode = 0; i_mode < 3; ++i_mode) {
            arr_mode_total_signal[i_mode].Zero();
            for (int i_strip = 0; i_strip < kModeSizes[i_mode]; ++i_strip) {
                const int i_chan = kModeChannels[i_mode][i_strip];
                TVectorD vec_waveform(28, mat_signal[i_chan]); // 独立复制原始本条，下面清零不修改signal数组。
                arr_mode_total_signal[i_mode] += vec_waveform; // 先累加cut前观测，保留原模式总信号。
                if (use_neighbor_cut && (i_chan == 1 || i_chan == 2 || i_chan == 6 || i_chan == 7)) {
                    const int i_center = i_chan < 5 ? 0 : 5;
                    if (!(vec_integral[i_center] != 0. && vec_integral[i_chan] / vec_integral[i_center] > .01))
                        vec_waveform.Zero();
                }
                // 把本条观测写入对应列（失败条全0，无额外accepted字段）。
                TMatrixDColumn(arr_mode_strip_signal[i_mode], i_strip) = vec_waveform;
                if (i_sample == 0 && vec_waveform.Norm2Sqr() > 0.) {
                    ++arr_strip_training_count[i_mode](i_strip);
                    for (int i_t = 0; i_t < 28; ++i_t)
                        arr_mean_strip_waveform[i_mode](i_t, i_strip) += vec_waveform(i_t);
                }
            }
            if (i_sample == 0) {
                arr_mean_total_waveform[i_mode] += arr_mode_total_signal[i_mode];
                ++vec_total_training_count[i_mode];
            }
            arr_mode_trees[i_mode][i_sample]->Fill();
        }
    }
    t_events->ResetBranchAddresses();
    if (is_sampled)
        t_endpoints->ResetBranchAddresses();

    // ===== 4. 保存波形、训练均值和来源 =====
    for (int i_sample = 0; i_sample < 2; ++i_sample) {
        arr_sample_files[i_sample]->cd();
        if (is_sampled) {
            for (const char* name : {"grid_sources", "raw_input_directory", "grid_pooling_definition"}) {
                if (auto* named_metadata = file_in.Get<TNamed>(name))
                    named_metadata->Write();
            }
            TNamed("readout_definition", "同一抽样事例按 source_entry 回读八路整形波形，"
                                        "用实际漂移时延线性平移后供三种模式使用。").Write();
            TNamed("sample_definition", "成功的正 ne 抽样事例，关闭邻条筛选。"
                                        "每事例计一次增益，允许重复抽取同一库事例。").Write();
            if (t_batches) {
                auto* t_batch_output = t_batches->CloneTree(-1, "fast");
                t_batch_output->Write("batches");
                delete t_batch_output;
                std::string paths;
                for (const auto& batch : vec_libraries) {
                    if (!paths.empty())
                        paths += '\n';
                    paths += batch.source_file;
                }
                TNamed("library_source_files", paths.c_str()).Write();
                file_in.Get("library_files")->Write();
            } else {
                TNamed("library_source_file", vec_libraries[0].source_file.c_str()).Write();
                file_in.Get("library_file")->Write();
            }
            file_in.Get("generated_events")->Write("generated_attempts");
            file_in.Get("sampled_events")->Write("successful_events");
        }
        arr_gain_trees[i_sample]->Write();
    }
    for (int i_mode = 0; i_mode < 3; ++i_mode) {
        for (int i_sample = 0; i_sample < 2; ++i_sample) {
            arr_dirs_modes[i_sample]->GetDirectory(kModeNames[i_mode])->cd();
            arr_mode_trees[i_mode][i_sample]->Write();
        }
        arr_dirs_modes[0]->GetDirectory(kModeNames[i_mode])->cd();
        for (int i_strip = 0; i_strip < kModeSizes[i_mode]; ++i_strip) {
            // 可写列视图原地除以本条训练计数；无有效样本时保留零均值及零计数。
            if (arr_strip_training_count[i_mode](i_strip) > 0.)
                TMatrixDColumn(arr_mean_strip_waveform[i_mode], i_strip) *= 1. / arr_strip_training_count[i_mode](i_strip);
        }
        if (vec_total_training_count[i_mode] > 0)
            arr_mean_total_waveform[i_mode] *= 1. / vec_total_training_count[i_mode];
        arr_mean_strip_waveform[i_mode].Write("training_mean_strip_waveform");
        arr_mean_total_waveform[i_mode].Write("training_mean_total_waveform");
        arr_strip_training_count[i_mode].Write("strip_training_count");
        TParameter<Long64_t>("total_training_count", vec_total_training_count[i_mode]).Write();
    }

    for (int i_sample = 0; i_sample < 2; ++i_sample) {
        arr_sample_files[i_sample]->cd();
        if (!file_in.Get<TNamed>("raw_input_directory"))
            TNamed("raw_input_file", input_file).Write();
        TParameter<Long64_t>("input_entries", n_entries).Write();
        TParameter<int>("apply_neighbor_cut", use_neighbor_cut).Write();
        TNamed("definition", "50 ns 整形，0–675 ns 按 25 ns 采样；X 保持原极性，Y 取反。"
                             "正 ne 偶数事例训练，奇数事例验证；gain 按输入事例计数。"
                             "total_signal 在模式内先求和。直接模拟启用邻条筛选时，"
                             "积分比须大于 0.01，未通过的邻条列清零。").Write();
    }
    file_out.cd();
    TNamed("strip_signal_definition", "按模式保存各条；邻条未通过筛选时整列清零。"
                                     "total_signal 使用筛选前的波形和。").Write();
    TNamed("training_mean_definition", "总波形为全部训练事例的算术均值，逐条均值只计该条非零波形，两者都不除以 ne。").Write();
    file_out.Close();
    file_out_val.Close();
    if (file_out.TestBit(TFile::kWriteError) || file_out_val.TestBit(TFile::kWriteError)) {
        std::cerr << "训练或验证文件写入失败。\n";
        return;
    }
    std::cout << "训练：" << training_file << "\n验证：" << validation_file << '\n';
}
