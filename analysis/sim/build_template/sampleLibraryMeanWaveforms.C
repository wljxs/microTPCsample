// ============================================================
// sampleLibraryMeanWaveforms.C
//
// 读取 buildSampleLibrary_AIinit.C 生成的抽样库，对每个 (ix, iy) 区域的八路
// 信号逐采样点求平均。输出每个区域的平均 TGraph、4 x 2 画布，以及按全部
// 抽样事例加权的全库平均波形。
//
// 运行示例（在仓库根目录）：
//   root -l -b -q 'analysis/sim/build_template/sampleLibraryMeanWaveforms.C()'
// ============================================================

#include "../../../simulation/macro/avalanche_library_AIinit.C"
#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraph.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <iostream>
#include <string>
#include <vector>

namespace {
constexpr int kNSignals = 8;
using avalanche_library::kSignalNames;

const std::array<const char*, kNSignals> kSignalTitles = {
    "X left-pair signal 0", "X left-pair signal 1",
    "X center signal -1",   "X center signal 0",
    "X center signal +1",   "Y signal -1",
    "Y signal 0",           "Y signal +1"};

using SignalVectors = std::array<std::vector<double>, kNSignals>;

TGraph* make_graph(const std::vector<double>& vec_time,
                   const std::vector<double>& vec_signal,
                   const std::string& graph_name,
                   const std::string& graph_title) {
    const int n_points = static_cast<int>(std::min(vec_time.size(), vec_signal.size()));
    TGraph* g_signal = new TGraph(n_points, vec_time.data(), vec_signal.data());
    g_signal->SetName(graph_name.c_str());
    g_signal->SetTitle((graph_title + ";time [ns];mean signal").c_str());
    g_signal->SetLineColor(kBlue + 1);
    g_signal->SetLineWidth(2);
    return g_signal;
}
} // namespace

void sampleLibraryMeanWaveforms(
    const char* input_file = "data/sim/sample_library_dlc560_500v.root",
    const char* output_file = "data/template/samplelibrary_mean_waveforms.root") {
    TFile file_in(input_file, "READ");
    auto* t_meta = file_in.Get<TTree>("t_meta");
    if (file_in.IsZombie() || !t_meta || t_meta->GetEntries() == 0) {
        std::cerr << "Error: cannot read sample-library metadata from "
                  << input_file << std::endl;
        return;
    }

    double x_min = 0., x_max = 0., y_min = 0., y_max = 0.;
    int n_bins = 0;
    std::vector<double>* vec_time_in = nullptr;
    t_meta->SetBranchAddress("x_min", &x_min);
    t_meta->SetBranchAddress("x_max", &x_max);
    t_meta->SetBranchAddress("y_min", &y_min);
    t_meta->SetBranchAddress("y_max", &y_max);
    t_meta->SetBranchAddress("n_bins", &n_bins);
    t_meta->SetBranchAddress("vec_t", &vec_time_in);
    t_meta->GetEntry(0);
    if (n_bins <= 0 || !vec_time_in || vec_time_in->empty()) {
        std::cerr << "Error: invalid nbins or time axis in " << input_file
                  << std::endl;
        return;
    }
    const std::vector<double> vec_time = *vec_time_in;

    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "Error: cannot create " << output_file << std::endl;
        return;
    }

    file_out.cd();
    auto* t_meta_out = t_meta->CloneTree(-1, "fast");
    t_meta_out->Write("t_meta");
    auto* dir_graphs = file_out.mkdir("region_graphs");
    auto* dir_canvases = file_out.mkdir("region_canvases");
    auto* dir_global = file_out.mkdir("global_mean");

    int ix = 0, iy = 0;
    Long64_t entries = 0;
    std::vector<double> vec_time_out = vec_time;
    SignalVectors mat_region_mean;
    TTree t_mean("regionMeanWaveforms", "Mean waveforms in each sample-library region");
    t_mean.Branch("ix", &ix, "ix/I");
    t_mean.Branch("iy", &iy, "iy/I");
    t_mean.Branch("entries", &entries, "entries/L");
    t_mean.Branch("t", &vec_time_out);
    for (int i_signal = 0; i_signal < kNSignals; ++i_signal)
        t_mean.Branch(kSignalNames[i_signal], &mat_region_mean[i_signal]);

    SignalVectors mat_global_sum;
    std::array<std::vector<Long64_t>, kNSignals> mat_global_count;
    for (int i_signal = 0; i_signal < kNSignals; ++i_signal) {
        mat_global_sum[i_signal].assign(vec_time.size(), 0.);
        mat_global_count[i_signal].assign(vec_time.size(), 0);
    }

    int n_regions_processed = 0;
    Long64_t n_entries_total = 0;
    for (ix = 0; ix < n_bins; ++ix) {
        for (iy = 0; iy < n_bins; ++iy) {
            auto* t_region = file_in.Get<TTree>(
                Form("t_region_%d_%d", ix, iy));
            if (!t_region) {
                std::cerr << "Warning: missing region_" << ix << "_"
                          << iy << std::endl;
                continue;
            }

            std::array<std::vector<double>*, kNSignals> arr_input_signal{};
            for (int i_signal = 0; i_signal < kNSignals; ++i_signal)
                t_region->SetBranchAddress(kSignalNames[i_signal],
                                           &arr_input_signal[i_signal]);

            SignalVectors mat_region_sum;
            std::array<std::vector<Long64_t>, kNSignals> mat_region_count;
            for (int i_signal = 0; i_signal < kNSignals; ++i_signal) {
                mat_region_sum[i_signal].assign(vec_time.size(), 0.);
                mat_region_count[i_signal].assign(vec_time.size(), 0);
            }

            entries = t_region->GetEntries();
            n_entries_total += entries;
            for (Long64_t i_entry = 0; i_entry < entries; ++i_entry) {
                t_region->GetEntry(i_entry);
                for (int i_signal = 0; i_signal < kNSignals; ++i_signal) {
                    if (!arr_input_signal[i_signal]) continue;
                    const size_t n_samples =
                        std::min(vec_time.size(), arr_input_signal[i_signal]->size());
                    for (size_t i_sample = 0; i_sample < n_samples; ++i_sample) {
                        const double value = arr_input_signal[i_signal]->at(i_sample);
                        mat_region_sum[i_signal][i_sample] += value;
                        ++mat_region_count[i_signal][i_sample];
                        mat_global_sum[i_signal][i_sample] += value;
                        ++mat_global_count[i_signal][i_sample];
                    }
                }
            }

            for (int i_signal = 0; i_signal < kNSignals; ++i_signal) {
                mat_region_mean[i_signal].assign(vec_time.size(), 0.);
                for (size_t i_sample = 0; i_sample < vec_time.size(); ++i_sample) {
                    if (mat_region_count[i_signal][i_sample] > 0)
                        mat_region_mean[i_signal][i_sample] =
                            mat_region_sum[i_signal][i_sample] /
                            mat_region_count[i_signal][i_sample];
                }
            }
            t_mean.Fill();

            dir_graphs->cd();
            auto* dir_region = dir_graphs->mkdir(
                Form("region_%d_%d", ix, iy));
            std::array<TGraph*, kNSignals> arr_g_mean;
            for (int i_signal = 0; i_signal < kNSignals; ++i_signal) {
                arr_g_mean[i_signal] = make_graph(
                    vec_time, mat_region_mean[i_signal],
                    Form("mean_%s", kSignalNames[i_signal]),
                    Form("Region (%d, %d), %s", ix, iy,
                         kSignalTitles[i_signal]));
                dir_region->WriteTObject(arr_g_mean[i_signal]);
            }

            TCanvas c_region(Form("region_%d_%d_mean_waveforms", ix, iy),
                             Form("Region (%d, %d) mean waveforms", ix, iy),
                             1600, 800);
            c_region.Divide(4, 2);
            for (int i_signal = 0; i_signal < kNSignals; ++i_signal) {
                c_region.cd(i_signal + 1);
                // 画布保存独立且名称不同的副本，避免与 region_graphs 中的
                // 同名对象在交互式读取和 SaveAs 时发生 ROOT 所有权冲突。
                TGraph* g_canvas = static_cast<TGraph*>(arr_g_mean[i_signal]->Clone(Form(
                    "canvas_region_%d_%d_%s", ix, iy,
                    kSignalNames[i_signal])));
                g_canvas->DrawClone("AL");
                delete g_canvas;
            }
            for (int i_signal = 0; i_signal < kNSignals; ++i_signal)
                delete arr_g_mean[i_signal];
            dir_canvases->WriteTObject(&c_region);
            ++n_regions_processed;
            std::cout << "Processed region (" << ix << ", " << iy
                      << "), entries=" << entries << std::endl;
        }
    }

    file_out.cd();
    t_mean.Write();

    SignalVectors mat_global_mean;
    std::array<TGraph*, kNSignals> arr_g_global;
    TCanvas c_global("globalMeanWaveforms", "Global mean waveforms", 1600, 800);
    c_global.Divide(4, 2);
    for (int i_signal = 0; i_signal < kNSignals; ++i_signal) {
        mat_global_mean[i_signal].assign(vec_time.size(), 0.);
        for (size_t i_sample = 0; i_sample < vec_time.size(); ++i_sample) {
            if (mat_global_count[i_signal][i_sample] > 0)
                mat_global_mean[i_signal][i_sample] =
                    mat_global_sum[i_signal][i_sample] / mat_global_count[i_signal][i_sample];
        }
        arr_g_global[i_signal] = make_graph(
            vec_time, mat_global_mean[i_signal], Form("global_mean_%s", kSignalNames[i_signal]),
            Form("Global mean, %s", kSignalTitles[i_signal]));
        dir_global->WriteTObject(arr_g_global[i_signal]);
        c_global.cd(i_signal + 1);
        TGraph* g_canvas = static_cast<TGraph*>(arr_g_global[i_signal]->Clone(Form(
            "canvas_global_%s", kSignalNames[i_signal])));
        g_canvas->DrawClone("AL");
        delete g_canvas;
    }
    for (int i_signal = 0; i_signal < kNSignals; ++i_signal)
        delete arr_g_global[i_signal];
    dir_global->WriteTObject(&c_global);

    file_out.Close();
    file_in.Close();
    std::cout << "Done! Wrote " << n_regions_processed << " regions and "
              << n_entries_total << " total samples to " << output_file
              << std::endl;
}
