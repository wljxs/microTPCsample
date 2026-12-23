// 从模块根运行。按原 event 递增顺序写入各格，抽样时不再打开源分片。
#include "AvalancheLibrary_AIinit.C"
#include <TTree.h>
#include <stdexcept>
#include <vector>

namespace AvalancheLibrary {
// 原版 ROOT 库的共用时间轴和区域树。位置单位 cm，时间单位 ns。
inline void writeMeta(std::vector<double>* time) {
    TTree meta("meta", "Binning & time metadata");
    auto grid = sourceGrid;
    int n = bins;
    meta.Branch("xmin", &grid.xmin, "xmin/D");
    meta.Branch("xmax", &grid.xmax, "xmax/D");
    meta.Branch("ymin", &grid.ymin, "ymin/D");
    meta.Branch("ymax", &grid.ymax, "ymax/D");
    meta.Branch("nbins", &n, "nbins/I");
    meta.Branch("t", &time);
    if (meta.Fill() < 0 || meta.Write() <= 0)
        throw std::runtime_error("Cannot write sample library metadata");
}

inline TTree* createRegion(int ix, int iy, double& x, double& y, double& z, int& ne,
                           Long64_t& source, std::vector<double>** signal) {
    auto tree = new TTree(Form("region_%d_%d", ix, iy), Form("Signals in region (%d, %d)", ix, iy));
    tree->Branch("x0", &x);
    tree->Branch("y0", &y);
    tree->Branch("z0", &z);
    tree->Branch("ne", &ne);
    tree->Branch("source_entry", &source);
    for (int c = 0; c < 8; ++c)
        tree->Branch(signalNames[c], &signal[c]);
    return tree;
}
} // namespace AvalancheLibrary

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <algorithm>
#include <filesystem>
#include <iostream>
#ifdef __CLING__
#pragma cling optimize(2)
#endif

void buildSampleLibrary_AIinit(const char* input = "../data/sim/avalanche/dlc560_raw_0p5ns",
                               const char* output = "../data/sim/samplelibrary_avalanche.root") {
    using namespace AvalancheLibrary;
    namespace fs = std::filesystem;
    const std::string partial = std::string(output) + ".partial";
    if (fs::exists(output) || fs::exists(partial))
        throw std::runtime_error("Library or partial output already exists");
    constexpr int nTime = 1400;
    std::vector<double> time(nTime), values[8], *signal[8];
    for (int k = 0; k < nTime; ++k)
        time[k] = .5 * k;
    for (int c = 0; c < 8; ++c)
        signal[c] = &values[c];
    double x, y, z;
    int ne;
    Long64_t source, accepted = 0, rejected = 0;
    TFile out(partial.c_str(), "CREATE", "DLC560 raw avalanche library", 503);
    if (out.IsZombie())
        throw std::runtime_error(partial);
    writeMeta(&time);
    TNamed("source_directory", input).Write();
    TNamed("definition", "ne>=0; source_entry=event; 0.5 ns left edges; raw fC/ns; original signs").Write();
    TTree* trees[AvalancheLibrary::bins][AvalancheLibrary::bins];
    for (int i = 0; i < AvalancheLibrary::bins; ++i)
        for (int j = 0; j < AvalancheLibrary::bins; ++j)
            trees[i][j] = createRegion(i, j, x, y, z, ne, source, signal);

    std::string field;
    for (int part = 0; part < 1000; ++part) {
        const auto path = fs::path(input) / Form("avalanche%d.root", part);
        TFile f(path.c_str(), "READ");
        auto tag = f.Get<TNamed>("field_file");
        if (!tag) throw std::runtime_error("Missing field_file in " + path.string());
        const auto name = fs::path(tag->GetTitle()).filename().string();
        if (part == 0) field = name;
        if (name.empty() || field != name)
            throw std::runtime_error("Inconsistent field in " + path.string());
        auto wave = f.Get<TTree>("tree"), pos = f.Get<TTree>("tree3");
        int event, initial;
        std::vector<float> axis, raw[8], *t = &axis, *ptr[8];
        if (f.IsZombie() || f.TestBit(TFile::kRecovered) || !wave || !pos ||
            wave->GetEntries() != 100 || pos->GetEntries() != 100 ||
            wave->SetBranchAddress("event", &event) < 0 || wave->SetBranchAddress("ne", &ne) < 0 ||
            wave->SetBranchAddress("t", &t) < 0 || pos->SetBranchAddress("event", &initial) < 0 ||
            pos->SetBranchAddress("x0", &x) < 0 || pos->SetBranchAddress("y0", &y) < 0 ||
            pos->SetBranchAddress("z0", &z) < 0)
            throw std::runtime_error(path.string());
        for (int c = 0; c < 8; ++c) {
            ptr[c] = &raw[c];
            if (wave->SetBranchAddress(signalNames[c], &ptr[c]) < 0)
                throw std::runtime_error(signalNames[c]);
        }
        for (int row = 0; row < 100; ++row) {
            source = 100 * part + row;
            if (pos->GetEntry(row) <= 0 || wave->GetEntry(row) <= 0 || event != source ||
                initial != event || !std::isfinite(x + y + z))
                throw std::runtime_error("Invalid source " + std::to_string(source));
            const auto bin = sourceGrid.source(x, y);
            if (ne < 0 || std::abs(z - zTarget) > zTolerance || !bin.valid()) {
                ++rejected;
                continue;
            }
            if (axis.size() != nTime || !std::equal(axis.begin(), axis.end(), time.begin()))
                throw std::runtime_error("Time grid " + std::to_string(source));
            for (int c = 0; c < 8; ++c) {
                if (raw[c].size() != nTime || !std::all_of(raw[c].begin(), raw[c].end(),
                                                           [](float a) { return std::isfinite(a); }))
                    throw std::runtime_error(std::to_string(source) + " " + signalNames[c]);
                values[c].assign(raw[c].begin(), raw[c].end());
            }
            if (trees[bin.ix][bin.iy]->Fill() < 0)
                throw std::runtime_error("Fill " + std::to_string(source));
            ++accepted;
        }
        wave->ResetBranchAddresses();
        pos->ResetBranchAddresses();
    }
    out.cd();
    for (auto& row : trees)
        for (auto tree : row)
            if (tree->Write() <= 0)
                throw std::runtime_error(tree->GetName());
    TNamed("field_file", field.c_str()).Write();
    TParameter<Long64_t>("accepted", accepted).Write();
    TParameter<Long64_t>("rejected", rejected).Write();
    out.Close();
    if (out.TestBit(TFile::kWriteError) || !accepted || fs::exists(output))
        throw std::runtime_error(partial);
    fs::rename(partial, output);
    std::cout << "accepted=" << accepted << " rejected=" << rejected << std::endl;
}
