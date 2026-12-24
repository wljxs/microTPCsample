#ifndef MICROTPC_RAW_SAMPLE_AIINIT_C
#define MICROTPC_RAW_SAMPLE_AIINIT_C

#ifdef __CLING__
R__LOAD_LIBRARY(libGarfield)
#endif

#include "../sim_config.h"
#include "avalanche_library_AIinit.C"

#include <Garfield/Shaper.hh>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TRandom3.h>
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

namespace avalanche_library {

inline std::string sample_library_path(const std::string& field_file) {
    const std::string name = std::filesystem::path(field_file).filename().string();
    const bool is_drift250 = (name == "dlc560_drift250.txt");
    const char* env_key = is_drift250 ? "RAW_SAMPLE_LIBRARY_250" : "RAW_SAMPLE_LIBRARY";
    const char* env_path = std::getenv(env_key);
    if (env_path && *env_path)
        return env_path;
    return is_drift250 ? "../data/sim/sample_library_dlc560_250v.root"
                       : "../data/sim/sample_library_dlc560_500v.root";
}

inline std::string sample_library_path(bool is_drift250) {
    return sample_library_path(is_drift250 ? "dlc560_drift250.txt" : "dlc560.txt");
}

struct RawSample {
    std::string source_dir;
    std::string field_file;
    int n_time = 0;
    double dt = 0.; // ns
    std::vector<double> vec_t;
    int ne = 0;
    Long64_t source_entry = -1;
    std::array<std::vector<double>, kNChannels> mat_raw;
    std::vector<double>* ptr_raw[kNChannels]{};
    TTree* t_regions[kBins][kBins]{};
    std::unique_ptr<TFile> file_lib;

    explicit RawSample(const std::string& path, const std::string& expected_field_file = "") {
        if (!std::filesystem::is_regular_file(path))
            throw std::runtime_error("Missing raw sample library: " + path);
        TDirectory::TContext context;
        file_lib.reset(TFile::Open(path.c_str(), "READ"));
        if (!file_lib || file_lib->IsZombie() || file_lib->TestBit(TFile::kRecovered))
            throw std::runtime_error("Cannot open sample library " + path);

        // 按场图文件名校验，防止 250 V 与 500 V 混用。
        auto* tag_field = file_lib->Get<TNamed>("field_file");
        if (tag_field)
            field_file = std::filesystem::path(tag_field->GetTitle()).filename().string();
        if (!expected_field_file.empty()) {
            const std::string expected_name = std::filesystem::path(expected_field_file).filename().string();
            if (!tag_field || field_file != expected_name)
                throw std::runtime_error("Incompatible or missing field_file (" + field_file + " vs " +
                                         expected_name + ") in " + path);
        }

        auto* t_meta = file_lib->Get<TTree>("t_meta");
        auto* tag_source = file_lib->Get<TNamed>("source_directory");
        auto* param_accepted = file_lib->Get<TParameter<Long64_t>>("accepted");
        Grid grid{};
        int n_bins = 0;
        std::vector<double>* ptr_t = &vec_t;
        if (!t_meta || !tag_source || !param_accepted || t_meta->GetEntries() != 1 ||
            t_meta->SetBranchAddress("x_min", &grid.x_min) < 0 ||
            t_meta->SetBranchAddress("x_max", &grid.x_max) < 0 ||
            t_meta->SetBranchAddress("y_min", &grid.y_min) < 0 ||
            t_meta->SetBranchAddress("y_max", &grid.y_max) < 0 ||
            t_meta->SetBranchAddress("n_bins", &n_bins) < 0 ||
            t_meta->SetBranchAddress("vec_t", &ptr_t) < 0 ||
            t_meta->GetEntry(0) <= 0 || n_bins != kBins || vec_t.size() < 2)
            throw std::runtime_error("Invalid library metadata " + path);
        t_meta->ResetBranchAddresses();

        source_dir = tag_source->GetTitle();
        if (std::abs(grid.x_min - kSourceGrid.x_min) > 1.e-12 ||
            std::abs(grid.x_max - kSourceGrid.x_max) > 1.e-12 ||
            std::abs(grid.y_min - kSourceGrid.y_min) > 1.e-12 ||
            std::abs(grid.y_max - kSourceGrid.y_max) > 1.e-12)
            throw std::runtime_error("Invalid library geometry (expected mm)");

        n_time = static_cast<int>(vec_t.size());
        dt = vec_t[1] - vec_t[0];
        if (!std::isfinite(dt) || dt <= 0.)
            throw std::runtime_error("Invalid library time step");
        for (int i_t = 0; i_t < n_time; ++i_t) {
            if (!std::isfinite(vec_t[i_t]) || std::abs(vec_t[i_t] - i_t * dt) > 1.e-9 * dt)
                throw std::runtime_error("Invalid library time axis");
        }

        // 各格共用一个事例缓冲区，只有被抽中的树读取一条波形。
        for (int i_chan = 0; i_chan < kNChannels; ++i_chan)
            ptr_raw[i_chan] = &mat_raw[i_chan];
        Long64_t n_total = 0;
        for (int ix = 0; ix < kBins; ++ix) {
            for (int iy = 0; iy < kBins; ++iy) {
                auto*& t_reg = t_regions[ix][iy];
                t_reg = file_lib->Get<TTree>(Form("t_region_%d_%d", ix, iy));
                if (!t_reg || t_reg->SetBranchAddress("ne", &ne) < 0 ||
                    t_reg->SetBranchAddress("source_entry", &source_entry) < 0)
                    throw std::runtime_error(Form("Invalid t_region_%d_%d", ix, iy));
                for (int i_chan = 0; i_chan < kNChannels; ++i_chan) {
                    if (t_reg->SetBranchAddress(kSignalNames[i_chan], &ptr_raw[i_chan]) < 0)
                        throw std::runtime_error(kSignalNames[i_chan]);
                }
                n_total += t_reg->GetEntries();
            }
        }
        if (n_total <= 0 || n_total != param_accepted->GetVal())
            throw std::runtime_error("Incomplete region library");
    }

    bool draw_sample(Region bin, TRandom3& rng) {
        auto* t_reg = t_regions[bin.ix][bin.iy];
        const auto count = t_reg->GetEntries();
        if (!count)
            return false;
        const auto i_entry = rng.Integer(count);
        if (t_reg->GetEntry(i_entry) <= 0 || source_entry < 0 || ne < 0)
            throw std::runtime_error(std::string("Invalid sample in ") + t_reg->GetName());
        for (const auto& vec_ch : mat_raw) {
            if (static_cast<int>(vec_ch.size()) != n_time ||
                !std::all_of(vec_ch.begin(), vec_ch.end(), [](double a) { return std::isfinite(a); }))
                throw std::runtime_error("Invalid current at source_entry " + std::to_string(source_entry));
        }
        return true;
    }
};

struct AdcSampler {
    int n_time = 0;
    double dt = 0.; // ns
    int adc_step = 0;
    std::vector<double> vec_kernel;
    std::vector<double> vec_adc_t;

    AdcSampler(const sim_config::ElectronicsParams& elec, int n_time_bins, double time_step)
        : n_time(n_time_bins), dt(time_step) {
        if (n_time <= 0 || !std::isfinite(dt) || dt <= 0. ||
            !std::isfinite(elec.sample_interval) || elec.sample_interval <= 0.)
            throw std::runtime_error("Invalid time step or electronics sample_interval");

        const double ratio = elec.sample_interval / dt;
        adc_step = static_cast<int>(std::llround(ratio));
        if (adc_step < 1 || std::abs(adc_step * dt - elec.sample_interval) > 1.e-9 * dt)
            throw std::runtime_error("electronics.sample_interval must be a positive integer multiple of simulation.sample_interval");

        std::vector<sim_config::ShaperComponent> vec_components = elec.shapers;
        if (vec_components.empty())
            vec_components.push_back(sim_config::ShaperComponent{elec.n, elec.tau, 1.0});

        std::vector<Garfield::Shaper> vec_shapers;
        vec_shapers.reserve(vec_components.size());
        for (const auto& comp : vec_components) {
            if (comp.n == 0 || !std::isfinite(comp.tau) || comp.tau <= 0. || !std::isfinite(comp.weight))
                throw std::runtime_error("Invalid electronics shaper parameters");
            vec_shapers.emplace_back(comp.n, comp.tau, 1.0, "unipolar");
        }

        vec_kernel.assign(n_time, 0.);
        for (int i_t = 0; i_t < n_time; ++i_t) {
            const double t = i_t * dt;
            double val = 0.;
            for (size_t i_comp = 0; i_comp < vec_components.size(); ++i_comp)
                val += vec_components[i_comp].weight * vec_shapers[i_comp].Shape(t);
            vec_kernel[i_t] = dt * val;
        }

        for (int i_t = 0; i_t < n_time; i_t += adc_step)
            vec_adc_t.push_back(i_t * dt);
    }

    // 线性分数 bin 时移叠加；超出时间窗部分直接截断。
    void add_shifted(std::vector<double>& vec_dest, const std::vector<double>& vec_src,
                     int begin, double alpha) const {
        for (int i_src = 0; i_src < n_time; ++i_src) {
            const int i_dst = begin + i_src;
            if (i_dst >= n_time)
                break;
            const double q = vec_src[i_src];
            vec_dest[i_dst] += (1.0 - alpha) * q;
            if (i_dst + 1 < n_time)
                vec_dest[i_dst + 1] += alpha * q;
        }
    }

    // 计算因果卷积在各 ADC 采样点处的输出（单位 fC）。
    std::vector<double> sample_adc(const std::vector<double>& vec_sig) const {
        std::vector<double> vec_out(vec_adc_t.size(), 0.);
        if (std::all_of(vec_sig.begin(), vec_sig.end(), [](double x) { return x == 0.; }))
            return vec_out;
        for (size_t i_adc = 0; i_adc < vec_adc_t.size(); ++i_adc) {
            const int i_end = static_cast<int>(i_adc) * adc_step;
            double sum = 0.;
            for (int i_src = 0; i_src <= i_end; ++i_src)
                sum += vec_kernel[i_end - i_src] * vec_sig[i_src];
            vec_out[i_adc] = sum;
        }
        return vec_out;
    }
};

}  // namespace avalanche_library

inline void raw_sample_AIinit(int ix = 0, int iy = 0, unsigned seed = 42, bool is_drift250 = false) {
    avalanche_library::Region region{ix, iy};
    if (!region.is_valid())
        throw std::out_of_range("Invalid region");
    const std::string field = is_drift250 ? "dlc560_drift250.txt" : "dlc560.txt";
    avalanche_library::RawSample sample(avalanche_library::sample_library_path(field), field);
    TRandom3 rng(seed);
    if (!sample.draw_sample(region, rng))
        throw std::runtime_error("Empty region");
    std::cout << "source_entry=" << sample.source_entry << " ne=" << sample.ne << '\n';
}

#endif
