#ifndef GARFIELD_REGION_SAMPLES_AIINIT_H
#define GARFIELD_REGION_SAMPLES_AIINIT_H

#include <TDirectory.h>
#include <TFile.h>
#include <TKey.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>
#include <TVectorD.h>

#include <iostream>
#include <vector>

struct CellTrainingWaveformSums {
    CellTrainingWaveformSums(int n_samples, int n_strips)
        : mat_strip_waveform_sum(n_samples, n_strips), vec_total_waveform_sum(n_samples), vec_strip_training_count(n_strips) {}
    TMatrixD mat_strip_waveform_sum; // 时间点×条数，只累加对应条的非零训练波形。
    TVectorD vec_total_waveform_sum; // 本格该模式总波形的训练和。
    TVectorD vec_strip_training_count; // 每条非零训练波形数。
    Long64_t total_training_count = 0; // 本格该模式的训练事例数。
};

// 输入为 singleelectron 前处理产物。vec_cell_paths 为输出格目录的相对路径，vec_cell_index_by_event 以事例号查格子下标。
// 两份输入的 gain 和 modes 保持原分支布局，模式目录内是同名 training 或 validation 树。
// 训练文件保存 apply_neighbor_cut，训练和验证沿用同一筛选设置。gain 只写正 ne。
// 波形树已完成筛选和划分。output_directory 为尚不存在的目录路径。
inline void write_region_samples(const char* prepared_directory,
                                const std::vector<TString>& vec_cell_paths,
                                const std::vector<std::size_t>& vec_cell_index_by_event,
                                const char* output_directory) {
    // ===== 1. 建立本次分格输出目录 =====
    TFile training_input(TString::Format("%s/training.root", prepared_directory), "READ");
    TFile validation_input(TString::Format("%s/validation.root", prepared_directory), "READ");
    if (training_input.IsZombie() || validation_input.IsZombie()) {
        std::cerr << "无法打开前处理文件：" << prepared_directory << '\n';
        return;
    }
    const int apply_neighbor_cut = training_input.Get<TParameter<int>>("apply_neighbor_cut")->GetVal();
    const TString staging = TString::Format("%s.partial", output_directory);
    if (!gSystem->AccessPathName(output_directory) || gSystem->mkdir(staging, true) != 0) {
        std::cerr << "无法建立分格目录或目录已存在：" << output_directory << '\n';
        return;
    }
    for (const auto& cell_path : vec_cell_paths) {
        if (gSystem->mkdir(staging + "/" + cell_path, true) != 0) {
            std::cerr << "无法建立格目录：" << cell_path << '\n';
            return;
        }
    }

    // ===== 2. 保留训练和验证划分，复制正 ne 增益和各模式波形 =====
    for (const char* sample : {"training", "validation"}) {
        const bool is_training = TString(sample) == "training";
        TFile& input = is_training ? training_input : validation_input;
        std::vector<TFile*> vec_outputs;
        std::vector<TDirectory*> vec_modes_by_cell;
        for (const auto& cell_path : vec_cell_paths) {
            const TString path = TString::Format("%s/%s/%s.root", staging.Data(), cell_path.Data(), sample);
            TFile* output = new TFile(path, "CREATE");
            if (output->IsZombie()) {
                std::cerr << "无法创建分格文件：" << path << '\n';
                delete output;
                for (TFile* created_file : vec_outputs)
                    delete created_file;
                return;
            }
            vec_modes_by_cell.push_back(output->mkdir("modes"));
            vec_outputs.push_back(output);
        }

        auto* gain = input.Get<TTree>("gain");
        int event_id = 0;
        int ne = 0;
        gain->SetBranchAddress("event", &event_id);
        gain->SetBranchAddress("ne", &ne);
        std::vector<TTree*> vec_gain_by_cell;
        for (const auto& output : vec_outputs) {
            output->cd();
            vec_gain_by_cell.push_back(gain->CloneTree(0));
        }
        for (Long64_t i_evt = 0; i_evt < gain->GetEntries(); ++i_evt) {
            if (gain->GetEntry(i_evt) <= 0) {
                std::cerr << "无法读取增益事例：" << i_evt << '\n';
                return;
            }
            if (ne <= 0)
                continue;
            if (vec_gain_by_cell[vec_cell_index_by_event[event_id]]->Fill() < 0) {
                std::cerr << "无法写入增益事例：" << event_id << '\n';
                return;
            }
        }
        gain->ResetBranchAddresses();
        for (std::size_t i_cell = 0; i_cell < vec_cell_paths.size(); ++i_cell) {
            vec_outputs[i_cell]->cd();
            vec_gain_by_cell[i_cell]->Write();
            // 复制两种来源现有的说明字段，格内输入计数按已写入的增益树填写。
            for (const char* key : {"raw_input_file", "raw_input_directory", "readout_definition", "sample_definition",
                                   "library_file", "library_source_file", "strip_signal_definition",
                                   "training_mean_definition", "definition"}) {
                if (auto* metadata_named = input.Get<TNamed>(key))
                    metadata_named->Write();
            }
            TParameter<Long64_t>("input_entries", vec_gain_by_cell[i_cell]->GetEntries()).Write();
            TParameter<int>("apply_neighbor_cut", apply_neighbor_cut).Write();
        }

        auto* input_modes = input.GetDirectory("modes");
        TIter next_mode(input_modes->GetListOfKeys());
        while (auto* key = next_mode()) {
            const char* mode_name = key->GetName();
            auto* mode_input = input_modes->GetDirectory(mode_name);
            auto* waveforms = mode_input->Get<TTree>(sample);
            waveforms->SetBranchAddress("event", &event_id);
            TMatrixD mat_strip_waveform;
            TVectorD vec_total_waveform;
            auto* strip_signal_ptr = &mat_strip_waveform;
            auto* total_signal_ptr = &vec_total_waveform;
            std::vector<CellTrainingWaveformSums> vec_training_sums_by_cell;
            if (is_training) {
                const auto* mean_strip_waveform = mode_input->Get<TMatrixD>("training_mean_strip_waveform");
                mat_strip_waveform.ResizeTo(*mean_strip_waveform);
                vec_total_waveform.ResizeTo(mean_strip_waveform->GetNrows());
                waveforms->SetBranchAddress("strip_signal", &strip_signal_ptr);
                waveforms->SetBranchAddress("total_signal", &total_signal_ptr);
                vec_training_sums_by_cell.reserve(vec_cell_paths.size());
                for (std::size_t i_cell = 0; i_cell < vec_cell_paths.size(); ++i_cell)
                    vec_training_sums_by_cell.emplace_back(mean_strip_waveform->GetNrows(), mean_strip_waveform->GetNcols());
            }
            std::vector<TTree*> vec_waveforms_by_cell;
            for (auto* modes : vec_modes_by_cell) {
                modes->mkdir(mode_name)->cd();
                vec_waveforms_by_cell.push_back(waveforms->CloneTree(0));
            }
            for (Long64_t i_evt = 0; i_evt < waveforms->GetEntries(); ++i_evt) {
                if (waveforms->GetEntry(i_evt) <= 0) {
                    std::cerr << "无法读取 " << mode_name << " 波形条目：" << i_evt << '\n';
                    return;
                }
                const std::size_t i_cell = vec_cell_index_by_event[event_id];
                if (vec_waveforms_by_cell[i_cell]->Fill() < 0) {
                    std::cerr << "无法写入 " << mode_name << " 波形事例：" << event_id << '\n';
                    return;
                }
                if (is_training) {
                    auto& cell_sums = vec_training_sums_by_cell[i_cell];
                    cell_sums.vec_total_waveform_sum += *total_signal_ptr;
                    ++cell_sums.total_training_count;
                    for (int i_strip = 0; i_strip < strip_signal_ptr->GetNcols(); ++i_strip) {
                        const TMatrixDColumn_const strip_column(*strip_signal_ptr, i_strip); // 该条波形的只读列视图。
                        if (TVectorD(strip_column).Norm2Sqr() == 0.)
                            continue;
                        ++cell_sums.vec_strip_training_count[i_strip];
                        TMatrixDColumn(cell_sums.mat_strip_waveform_sum, i_strip) += strip_column;
                    }
                }
            }
            waveforms->ResetBranchAddresses();

            // ===== 3. 保存原波形分支和本格训练均值 =====
            for (std::size_t i_cell = 0; i_cell < vec_cell_paths.size(); ++i_cell) {
                vec_waveforms_by_cell[i_cell]->GetDirectory()->cd();
                vec_waveforms_by_cell[i_cell]->Write();
                if (!is_training)
                    continue;
                const auto& cell_sums = vec_training_sums_by_cell[i_cell];
                // 复制累加和后求均值。逐条除以本条非零波形数，总波形除以该模式训练事例数。
                TMatrixD mat_training_mean_strip_waveform(cell_sums.mat_strip_waveform_sum);
                TVectorD vec_training_mean_total_waveform(cell_sums.vec_total_waveform_sum);
                if (cell_sums.total_training_count > 0)
                    vec_training_mean_total_waveform *= 1. / cell_sums.total_training_count;
                for (int i_strip = 0; i_strip < mat_training_mean_strip_waveform.GetNcols(); ++i_strip) {
                    if (cell_sums.vec_strip_training_count[i_strip] > 0.)
                        TMatrixDColumn(mat_training_mean_strip_waveform, i_strip) *= 1. / cell_sums.vec_strip_training_count[i_strip];
                }
                mat_training_mean_strip_waveform.Write("training_mean_strip_waveform");
                vec_training_mean_total_waveform.Write("training_mean_total_waveform");
                cell_sums.vec_strip_training_count.Write("strip_training_count");
                TParameter<Long64_t>("total_training_count", cell_sums.total_training_count).Write();
            }
        }
        TString failed_file;
        for (TFile* output : vec_outputs) {
            output->Close();
            if (failed_file.IsNull() && output->TestBit(TFile::kWriteError))
                failed_file = output->GetName();
        }
        for (TFile* output : vec_outputs)
            delete output;
        if (!failed_file.IsNull()) {
            std::cerr << "分格 ROOT 文件写入失败：" << failed_file.Data() << '\n';
            return;
        }
    }
    if (gSystem->Rename(staging, output_directory) != 0) {
        std::cerr << "无法保存分格目录：" << output_directory << '\n';
        return;
    }
    std::cout << "已写入 " << vec_cell_paths.size() << " 格：" << output_directory << '\n';
}

#endif
