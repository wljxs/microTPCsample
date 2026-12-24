// 从 simulation/ 运行。读取规范化 mm 单位原始雪崩分片（t_wave / t_init, vec_sig_*），
// 按原 event 递增顺序写入 10×10 区域树 t_region_<ix>_<iy>，生成雪崩抽样库。
#include "avalanche_library_AIinit.C"

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef __CLING__
#pragma cling optimize(2)
#endif

namespace avalanche_library {

inline void write_meta(std::vector<double>* vec_t) {
    TTree t_meta("t_meta", "Binning & time metadata; mm and ns");
    auto grid = kSourceGrid;
    int n_bins = kBins;
    t_meta.Branch("x_min", &grid.x_min, "x_min/D");
    t_meta.Branch("x_max", &grid.x_max, "x_max/D");
    t_meta.Branch("y_min", &grid.y_min, "y_min/D");
    t_meta.Branch("y_max", &grid.y_max, "y_max/D");
    t_meta.Branch("n_bins", &n_bins, "n_bins/I");
    t_meta.Branch("vec_t", &vec_t);
    if (t_meta.Fill() < 0 || t_meta.Write() <= 0)
        throw std::runtime_error("Cannot write sample library metadata");
}

inline TTree* create_region_tree(int ix, int iy, double& x0, double& y0, double& z0, int& ne,
                                 Long64_t& source_entry, std::vector<double>** ptr_sig) {
    auto* t_reg = new TTree(Form("t_region_%d_%d", ix, iy),
                            Form("Signals in region (%d, %d); mm, ns, fC/ns", ix, iy));
    t_reg->Branch("x0", &x0);
    t_reg->Branch("y0", &y0);
    t_reg->Branch("z0", &z0);
    t_reg->Branch("ne", &ne);
    t_reg->Branch("source_entry", &source_entry);
    for (int i_chan = 0; i_chan < kNChannels; ++i_chan)
        t_reg->Branch(kSignalNames[i_chan], &ptr_sig[i_chan]);
    return t_reg;
}

}  // namespace avalanche_library

void build_sample_library_AIinit(
    const char* input_dir = "../data/sim/avalanche/dlc560_500v_raw_mm",
    const char* output_file = "../data/sim/sample_library_dlc560_500v.root",
    int n_shards = 1000) {
    using namespace avalanche_library;
    namespace fs = std::filesystem;

    const std::string partial_file = std::string(output_file) + ".partial";
    if (fs::exists(output_file) || fs::exists(partial_file))
        throw std::runtime_error("Library or partial output already exists: " + std::string(output_file));

    constexpr int kNTime = 1400;
    std::vector<double> vec_t(kNTime), mat_values[kNChannels], *ptr_sig[kNChannels];
    for (int i_t = 0; i_t < kNTime; ++i_t)
        vec_t[i_t] = 0.5 * i_t;
    for (int i_chan = 0; i_chan < kNChannels; ++i_chan)
        ptr_sig[i_chan] = &mat_values[i_chan];

    double x0 = 0., y0 = 0., z0 = 0.;
    int ne = 0;
    Long64_t source_entry = 0, n_accepted = 0, n_rejected = 0;
    TFile file_out(partial_file.c_str(), "CREATE", "DLC560 raw avalanche library (mm, ns, fC/ns)", 503);
    if (file_out.IsZombie())
        throw std::runtime_error("Cannot create " + partial_file);

    write_meta(&vec_t);
    TNamed("source_directory", input_dir).Write();
    TNamed("definition", "ne>=0; source_entry=event; length mm; 0.5 ns left edges; raw fC/ns; original signs").Write();

    TTree* t_regions[kBins][kBins];
    for (int ix = 0; ix < kBins; ++ix)
        for (int iy = 0; iy < kBins; ++iy)
            t_regions[ix][iy] = create_region_tree(ix, iy, x0, y0, z0, ne, source_entry, ptr_sig);

    std::string field_name;
    for (int i_part = 0; i_part < n_shards; ++i_part) {
        const fs::path in_path = fs::path(input_dir) / Form("avalanche%d.root", i_part);
        TFile file_in(in_path.c_str(), "READ");
        auto* tag_field = file_in.Get<TNamed>("field_file");
        if (!tag_field)
            throw std::runtime_error("Missing field_file in " + in_path.string());
        const std::string name = fs::path(tag_field->GetTitle()).filename().string();
        if (i_part == 0)
            field_name = name;
        if (name.empty() || field_name != name)
            throw std::runtime_error("Inconsistent field in " + in_path.string());

        auto* t_wave = file_in.Get<TTree>("t_wave");
        auto* t_init = file_in.Get<TTree>("t_init");
        int event = 0, ev_init = 0;
        std::vector<float> vec_axis, mat_raw[kNChannels], *ptr_t = &vec_axis, *ptr_raw[kNChannels];
        if (file_in.IsZombie() || file_in.TestBit(TFile::kRecovered) || !t_wave || !t_init ||
            t_wave->GetEntries() != 100 || t_init->GetEntries() != 100 ||
            t_wave->SetBranchAddress("event", &event) < 0 ||
            t_wave->SetBranchAddress("ne", &ne) < 0 ||
            t_wave->SetBranchAddress("vec_t", &ptr_t) < 0 ||
            t_init->SetBranchAddress("event", &ev_init) < 0 ||
            t_init->SetBranchAddress("x0", &x0) < 0 ||
            t_init->SetBranchAddress("y0", &y0) < 0 ||
            t_init->SetBranchAddress("z0", &z0) < 0)
            throw std::runtime_error("Invalid shard schema: " + in_path.string());
        for (int i_chan = 0; i_chan < kNChannels; ++i_chan) {
            ptr_raw[i_chan] = &mat_raw[i_chan];
            if (t_wave->SetBranchAddress(kSignalNames[i_chan], &ptr_raw[i_chan]) < 0)
                throw std::runtime_error(kSignalNames[i_chan]);
        }
        for (int i_row = 0; i_row < 100; ++i_row) {
            source_entry = 100 * i_part + i_row;
            if (t_init->GetEntry(i_row) <= 0 || t_wave->GetEntry(i_row) <= 0 ||
                event != source_entry || ev_init != event || !std::isfinite(x0 + y0 + z0))
                throw std::runtime_error("Invalid source entry " + std::to_string(source_entry));
            const auto bin = kSourceGrid.locate_source(x0, y0);
            if (ne < 0 || std::abs(z0 - kZTarget) > kZTolerance || !bin.is_valid()) {
                ++n_rejected;
                continue;
            }
            if (static_cast<int>(vec_axis.size()) != kNTime ||
                !std::equal(vec_axis.begin(), vec_axis.end(), vec_t.begin()))
                throw std::runtime_error("Time grid mismatch at " + std::to_string(source_entry));
            for (int i_chan = 0; i_chan < kNChannels; ++i_chan) {
                if (static_cast<int>(mat_raw[i_chan].size()) != kNTime ||
                    !std::all_of(mat_raw[i_chan].begin(), mat_raw[i_chan].end(),
                                 [](float a) { return std::isfinite(a); }))
                    throw std::runtime_error(std::to_string(source_entry) + " " + kSignalNames[i_chan]);
                mat_values[i_chan].assign(mat_raw[i_chan].begin(), mat_raw[i_chan].end());
            }
            if (t_regions[bin.ix][bin.iy]->Fill() < 0)
                throw std::runtime_error("Fill failed at " + std::to_string(source_entry));
            ++n_accepted;
        }
    }

    if (!file_out.cd())
        throw std::runtime_error("Cannot select output ROOT file");
    TNamed("field_file", field_name.c_str()).Write();
    TParameter<Long64_t>("accepted", n_accepted).Write();
    TParameter<Long64_t>("rejected", n_rejected).Write();
    for (int ix = 0; ix < kBins; ++ix) {
        for (int iy = 0; iy < kBins; ++iy) {
            if (t_regions[ix][iy]->Write() <= 0)
                throw std::runtime_error(Form("Cannot write t_region_%d_%d", ix, iy));
        }
    }
    file_out.Close();
    if (file_out.TestBit(TFile::kWriteError))
        throw std::runtime_error("ROOT write failure: " + partial_file);
    fs::rename(partial_file, output_file);
    std::cout << "Built " << output_file << " (field=" << field_name
              << ", accepted=" << n_accepted << ", rejected=" << n_rejected << ")\n";
}
