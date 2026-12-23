#ifndef RAW_SAMPLE_AIINIT_C
#define RAW_SAMPLE_AIINIT_C
#ifdef __CLING__
R__LOAD_LIBRARY(libGarfield)
#endif
#include "Garfield/Shaper.hh"
#include "AvalancheLibrary_AIinit.C"
#include "../Config.h"
#include <TRandom3.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace AvalancheLibrary {

inline std::string sampleLibraryPath(const std::string& fieldFile) {
    const std::string name = std::filesystem::path(fieldFile).filename().string();
    const bool drift250 = (name == "dlc560_drift250.txt");
    const char* key = drift250 ? "RAW_SAMPLE_LIBRARY_250" : "RAW_SAMPLE_LIBRARY";
    const char* path = std::getenv(key);
    if (path && *path)
        return path;
    return drift250 ? "../data/sim/samplelibrary_avalanche_drift250.root" : "../data/sim/samplelibrary_avalanche.root";
}

inline std::string sampleLibraryPath(bool drift250) {
    return sampleLibraryPath(drift250 ? "dlc560_drift250.txt" : "dlc560.txt");
}

struct RawSample {
    std::string dir;
    std::string fieldFile;
    int nTime = 0;
    double dt = 0.;
    std::vector<double> time;
    int ne = 0;
    Long64_t sourceEntry = -1;
    std::array<std::vector<double>, 8> raw;
    std::vector<double>* ptr[8]{};
    TTree* regions[bins][bins]{};
    std::unique_ptr<TFile> library;

    explicit RawSample(const std::string& path, const std::string& expectedFieldFile = "") {
        if (!std::filesystem::is_regular_file(path))
            throw std::runtime_error("Missing raw sample library: " + path);
        TDirectory::TContext context;
        library.reset(TFile::Open(path.c_str(), "READ"));
        if (!library || library->IsZombie() || library->TestBit(TFile::kRecovered))
            throw std::runtime_error("Cannot open sample library " + path);

        // 按场图文件名校验；无标签的历史标准库仅允许配合 dlc560.txt。
        auto* field = library->Get<TNamed>("field_file");
        if (field)
            fieldFile = std::filesystem::path(field->GetTitle()).filename().string();
        if (!expectedFieldFile.empty()) {
            const std::string expectedName = std::filesystem::path(expectedFieldFile).filename().string();
            if (field && fieldFile != expectedName)
                throw std::runtime_error("Incompatible field_file (" + fieldFile + " vs " + expectedName + ") in " + path);
            if (!field && expectedName != "dlc560.txt")
                throw std::runtime_error("Missing field_file tag for " + expectedName + " in " + path);
        }

        auto* meta = library->Get<TTree>("meta");
        auto* source = library->Get<TNamed>("source_directory");
        auto* accepted = library->Get<TParameter<Long64_t>>("accepted");
        Grid grid{};
        int n = 0;
        std::vector<double>* axis = &time;
        if (!meta || !source || !accepted || meta->GetEntries() != 1 ||
            meta->SetBranchAddress("xmin", &grid.xmin) < 0 || meta->SetBranchAddress("xmax", &grid.xmax) < 0 ||
            meta->SetBranchAddress("ymin", &grid.ymin) < 0 || meta->SetBranchAddress("ymax", &grid.ymax) < 0 ||
            meta->SetBranchAddress("nbins", &n) < 0 || meta->SetBranchAddress("t", &axis) < 0 ||
            meta->GetEntry(0) <= 0 || n != bins || time.size() < 2)
            throw std::runtime_error("Invalid library metadata " + path);
        meta->ResetBranchAddresses();

        dir = source->GetTitle();
        const auto& expected = sourceGrid;
        if (grid.xmin != expected.xmin || grid.xmax != expected.xmax ||
            grid.ymin != expected.ymin || grid.ymax != expected.ymax)
            throw std::runtime_error("Invalid library geometry");

        nTime = static_cast<int>(time.size());
        dt = time[1] - time[0];
        if (!std::isfinite(dt) || dt <= 0.)
            throw std::runtime_error("Invalid library time step");
        for (int k = 0; k < nTime; ++k) {
            if (!std::isfinite(time[k]) || std::abs(time[k] - k * dt) > 1.e-9 * dt)
                throw std::runtime_error("Invalid library time axis");
        }

        // 各格共用一个事例缓冲区，只有被抽中的树读取一条波形。
        for (int c = 0; c < 8; ++c)
            ptr[c] = &raw[c];
        Long64_t total = 0;
        for (int i = 0; i < bins; ++i) {
            for (int j = 0; j < bins; ++j) {
                auto& tree = regions[i][j];
                tree = library->Get<TTree>(Form("region_%d_%d", i, j));
                if (!tree || tree->SetBranchAddress("ne", &ne) < 0 ||
                    tree->SetBranchAddress("source_entry", &sourceEntry) < 0)
                    throw std::runtime_error(Form("Invalid region_%d_%d", i, j));
                for (int c = 0; c < 8; ++c) {
                    const char* name = signalNames[c];
                    if (tree->SetBranchAddress(name, &ptr[c]) < 0)
                        throw std::runtime_error(name);
                }
                total += tree->GetEntries();
            }
        }
        if (total <= 0 || total != accepted->GetVal())
            throw std::runtime_error("Incomplete region library");
    }

    bool draw(Region bin, TRandom3& random) {
        auto* tree = regions[bin.ix][bin.iy];
        const auto count = tree->GetEntries();
        if (!count)
            return false;
        const auto entry = random.Integer(count);
        if (tree->GetEntry(entry) <= 0 || sourceEntry < 0 || ne < 0)
            throw std::runtime_error(std::string("Invalid sample in ") + tree->GetName());
        for (const auto& v : raw) {
            if (static_cast<int>(v.size()) != nTime ||
                !std::all_of(v.begin(), v.end(), [](double a) { return std::isfinite(a); }))
                throw std::runtime_error("Invalid current " + std::to_string(sourceEntry));
        }
        return true;
    }
};

struct AdcSampler {
    int nTime = 0;
    double dt = 0.;
    int adcStep = 0;
    std::vector<double> kernel;
    std::vector<double> adcTime;

    AdcSampler(const Electronics& electronics, int nTimeBins, double timeStep)
        : nTime(nTimeBins), dt(timeStep) {
        if (nTime <= 0 || !std::isfinite(dt) || dt <= 0. ||
            !std::isfinite(electronics.sampleInterval) || electronics.sampleInterval <= 0.)
            throw std::runtime_error("Invalid time step or electronics sampleInterval");

        const double ratio = electronics.sampleInterval / dt;
        adcStep = static_cast<int>(std::llround(ratio));
        if (adcStep < 1 || std::abs(adcStep * dt - electronics.sampleInterval) > 1.e-9 * dt)
            throw std::runtime_error("electronics.sampleInterval must be a positive integer multiple of simulation.sampleInterval");

        std::vector<ShaperComponent> components = electronics.shapers;
        if (components.empty())
            components.push_back(ShaperComponent{electronics.n, electronics.tau, 1.});

        std::vector<Garfield::Shaper> shapers;
        shapers.reserve(components.size());
        for (const auto& comp : components) {
            if (comp.n == 0 || !std::isfinite(comp.tau) || comp.tau <= 0. || !std::isfinite(comp.weight))
                throw std::runtime_error("Invalid electronics shaper parameters");
            shapers.emplace_back(comp.n, comp.tau, 1., "unipolar");
        }

        kernel.assign(nTime, 0.);
        for (int i = 0; i < nTime; ++i) {
            const double t = i * dt;
            double value = 0.;
            for (size_t m = 0; m < components.size(); ++m)
                value += components[m].weight * shapers[m].Shape(t);
            kernel[i] = dt * value;
        }

        for (int i = 0; i < nTime; i += adcStep)
            adcTime.push_back(i * dt);
    }

    // 线性分数 bin 时移叠加；超出时间窗部分直接截断。
    void add(std::vector<double>& dest, const std::vector<double>& src, int begin, double alpha) const {
        for (int j = 0; j < nTime; ++j) {
            const int k = begin + j;
            if (k >= nTime)
                break;
            const double q = src[j];
            dest[k] += (1. - alpha) * q;
            if (k + 1 < nTime)
                dest[k + 1] += alpha * q;
        }
    }

    // 计算因果卷积在各 ADC 采样点处的输出（单位 fC）。
    std::vector<double> adc(const std::vector<double>& sig) const {
        std::vector<double> out(adcTime.size(), 0.);
        if (std::all_of(sig.begin(), sig.end(), [](double x) { return x == 0.; }))
            return out;
        for (size_t k = 0; k < adcTime.size(); ++k) {
            const int i = static_cast<int>(k) * adcStep;
            double sum = 0.;
            for (int j = 0; j <= i; ++j)
                sum += kernel[i - j] * sig[j];
            out[k] = sum;
        }
        return out;
    }
};

} // namespace AvalancheLibrary

inline void RawSample_AIinit(int ix = 0, int iy = 0, unsigned seed = 42, bool drift250 = false) {
    AvalancheLibrary::Region region{ix, iy};
    if (!region.valid())
        throw std::out_of_range("Invalid region");
    const std::string field = drift250 ? "dlc560_drift250.txt" : "dlc560.txt";
    AvalancheLibrary::RawSample sample(AvalancheLibrary::sampleLibraryPath(field), field);
    TRandom3 random(seed);
    if (!sample.draw(region, random))
        throw std::runtime_error("Empty region");
    std::cout << "source_entry=" << sample.sourceEntry << " ne=" << sample.ne << std::endl;
}
#endif
