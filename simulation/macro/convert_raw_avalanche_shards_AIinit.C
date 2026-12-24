// 将历史 cm 单位原始雪崩分片（tree/tree2/tree3, sigxtestminus1..sigytest1）
// 无损转换为符合 coding_style.md 的 mm 单位规范分片（t_wave/t_avalanche/t_init, vec_sig_*），另存到新目录。
// 用法（从 simulation/ 目录执行）：
//   root -l -b -q 'macro/convert_raw_avalanche_shards_AIinit.C("../data/sim/avalanche/dlc560_raw_0p5ns","../data/sim/avalanche/dlc560_500v_raw_mm")'
#include "../sim_config.h"
#include "avalanche_library_AIinit.C"

#include <TFile.h>
#include <TNamed.h>
#include <TTree.h>

#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef __CLING__
#pragma cling optimize(2)
#endif

void convert_raw_avalanche_shards_AIinit(
    const char* input_dir = "../data/sim/avalanche/dlc560_raw_0p5ns",
    const char* output_dir = "../data/sim/avalanche/dlc560_500v_raw_mm",
    int n_shards = 1000) {
    using namespace sim_config;
    using namespace avalanche_library;
    namespace fs = std::filesystem;

    if (n_shards < 1)
        throw std::runtime_error("n_shards must be >= 1");
    fs::create_directories(output_dir);

    int n_converted = 0;
    for (int i_part = 0; i_part < n_shards; ++i_part) {
        const fs::path in_path = fs::path(input_dir) / Form("avalanche%d.root", i_part);
        const fs::path out_path = fs::path(output_dir) / Form("avalanche%d.root", i_part);
        const fs::path partial_path = out_path.string() + ".partial";
        if (fs::exists(out_path) || fs::exists(partial_path))
            throw std::runtime_error("Target shard already exists: " + out_path.string());

        TFile file_in(in_path.c_str(), "READ");
        if (file_in.IsZombie() || file_in.TestBit(TFile::kRecovered))
            throw std::runtime_error("Cannot open source shard: " + in_path.string());
        auto* tag_field = file_in.Get<TNamed>("field_file");
        auto* t_wave_in = file_in.Get<TTree>("tree");
        auto* t_aval_in = file_in.Get<TTree>("tree2");
        auto* t_init_in = file_in.Get<TTree>("tree3");
        if (!tag_field || !t_wave_in || !t_aval_in || !t_init_in)
            throw std::runtime_error("Missing required trees or field_file in " + in_path.string());

        int ev_w = 0, ne = 0, ni = 0;
        std::vector<float> vec_t_in;
        std::vector<float>* ptr_t_in = &vec_t_in;
        std::array<std::vector<float>, kNChannels> mat_sig_in;
        std::array<std::vector<float>*, kNChannels> ptr_sig_in{};
        if (t_wave_in->SetBranchAddress("event", &ev_w) < 0 ||
            t_wave_in->SetBranchAddress("ne", &ne) < 0 ||
            t_wave_in->SetBranchAddress("ni", &ni) < 0 ||
            t_wave_in->SetBranchAddress("t", &ptr_t_in) < 0)
            throw std::runtime_error("Invalid tree branches in " + in_path.string());
        for (int i_chan = 0; i_chan < kNChannels; ++i_chan) {
            ptr_sig_in[i_chan] = &mat_sig_in[i_chan];
            if (t_wave_in->SetBranchAddress(kLegacySignalNames[i_chan], &ptr_sig_in[i_chan]) < 0)
                throw std::runtime_error(std::string("Missing legacy branch ") + kLegacySignalNames[i_chan]);
        }

        int ev_a = 0;
        float ex1_cm = 0.f, ey1_cm = 0.f, ez1_cm = 0.f, et1 = 0.f, ee1 = 0.f, it2 = 0.f;
        if (t_aval_in->SetBranchAddress("event", &ev_a) < 0 ||
            t_aval_in->SetBranchAddress("ex1", &ex1_cm) < 0 ||
            t_aval_in->SetBranchAddress("ey1", &ey1_cm) < 0 ||
            t_aval_in->SetBranchAddress("ez1", &ez1_cm) < 0 ||
            t_aval_in->SetBranchAddress("et1", &et1) < 0 ||
            t_aval_in->SetBranchAddress("ee1", &ee1) < 0 ||
            t_aval_in->SetBranchAddress("it2", &it2) < 0)
            throw std::runtime_error("Invalid tree2 branches in " + in_path.string());

        int ev_i = 0;
        double x0_cm = 0., y0_cm = 0., z0_cm = 0., t0 = 0., e0 = 0.;
        if (t_init_in->SetBranchAddress("event", &ev_i) < 0 ||
            t_init_in->SetBranchAddress("x0", &x0_cm) < 0 ||
            t_init_in->SetBranchAddress("y0", &y0_cm) < 0 ||
            t_init_in->SetBranchAddress("z0", &z0_cm) < 0 ||
            t_init_in->SetBranchAddress("t0", &t0) < 0 ||
            t_init_in->SetBranchAddress("e0", &e0) < 0)
            throw std::runtime_error("Invalid tree3 branches in " + in_path.string());

        TFile file_out(partial_path.c_str(), "CREATE");
        if (file_out.IsZombie())
            throw std::runtime_error("Cannot create " + partial_path.string());

        TTree t_wave("t_wave", "Raw 0.5 ns induced current waveforms (float32, fC/ns, no shaper)");
        t_wave.Branch("event", &ev_w, "event/I");
        t_wave.Branch("ne", &ne, "ne/I");
        t_wave.Branch("ni", &ni, "ni/I");
        t_wave.Branch("vec_t", &vec_t_in);
        for (int i_chan = 0; i_chan < kNChannels; ++i_chan)
            t_wave.Branch(kSignalNames[i_chan], &mat_sig_in[i_chan]);

        float ex1 = 0.f, ey1 = 0.f, ez1 = 0.f;
        TTree t_avalanche("t_avalanche", "Avalanche electron start and ion end time; mm, ns, eV");
        t_avalanche.Branch("event", &ev_a, "event/I");
        t_avalanche.Branch("ex1", &ex1, "ex1/F");
        t_avalanche.Branch("ey1", &ey1, "ey1/F");
        t_avalanche.Branch("ez1", &ez1, "ez1/F");
        t_avalanche.Branch("et1", &et1, "et1/F");
        t_avalanche.Branch("ee1", &ee1, "ee1/F");
        t_avalanche.Branch("it2", &it2, "it2/F");

        double x0 = 0., y0 = 0., z0 = 0.;
        TTree t_init("t_init", "Single electron launch; mm, ns, eV");
        t_init.Branch("event", &ev_i, "event/I");
        t_init.Branch("x0", &x0, "x0/D");
        t_init.Branch("y0", &y0, "y0/D");
        t_init.Branch("z0", &z0, "z0/D");
        t_init.Branch("t0", &t0, "t0/D");
        t_init.Branch("e0", &e0, "e0/D");

        const Long64_t n_wave = t_wave_in->GetEntries();
        for (Long64_t i_row = 0; i_row < n_wave; ++i_row) {
            if (t_wave_in->GetEntry(i_row) <= 0)
                throw std::runtime_error("Failed reading tree entry in " + in_path.string());
            t_wave.Fill();
        }
        const Long64_t n_aval = t_aval_in->GetEntries();
        for (Long64_t i_row = 0; i_row < n_aval; ++i_row) {
            if (t_aval_in->GetEntry(i_row) <= 0)
                throw std::runtime_error("Failed reading tree2 entry in " + in_path.string());
            ex1 = static_cast<float>(cm_to_mm(ex1_cm));
            ey1 = static_cast<float>(cm_to_mm(ey1_cm));
            ez1 = static_cast<float>(cm_to_mm(ez1_cm));
            t_avalanche.Fill();
        }
        const Long64_t n_init = t_init_in->GetEntries();
        for (Long64_t i_row = 0; i_row < n_init; ++i_row) {
            if (t_init_in->GetEntry(i_row) <= 0)
                throw std::runtime_error("Failed reading tree3 entry in " + in_path.string());
            x0 = cm_to_mm(x0_cm);
            y0 = cm_to_mm(y0_cm);
            z0 = cm_to_mm(z0_cm);
            t_init.Fill();
        }

        t_wave.Write();
        t_avalanche.Write();
        t_init.Write();
        TNamed("field_file", tag_field->GetTitle()).Write();
        write_root_metadata(file_out, {
            {"program", "convert_raw_avalanche_shards_AIinit"},
            {"source_shard", in_path.string()},
            {"field_file", tag_field->GetTitle()},
            {"units", {{"length", "mm"}, {"time", "ns"}, {"energy", "eV"}, {"raw", "fC/ns"}}}
        });
        if (file_out.TestBit(TFile::kWriteError))
            throw std::runtime_error("Write failure: " + partial_path.string());
        file_out.Close();
        fs::rename(partial_path, out_path);
        ++n_converted;
        if (n_converted % 200 == 0 || n_converted == n_shards)
            std::cout << "Converted " << n_converted << "/" << n_shards << " shards -> " << output_dir << '\n';
    }
}
