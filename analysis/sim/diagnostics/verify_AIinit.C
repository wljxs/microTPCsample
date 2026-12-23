// 从模块根目录校验正式分片。以 float 电流重算 ADC，并按保存的源编号检查分箱。
// 用法（例如在 simulation 目录执行）：
//   root -l -b -q '../analysis/sim/diagnostics/verify_AIinit.C("DIR","tracks")' 2>DIR/tracks_diagnostics.txt | root -l -b -q '../analysis/sim/diagnostics/summary_AIinit.C("DIR","tracks")' >DIR/tracks_summary.txt

#include <TFile.h>
#include <TLeaf.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TString.h>
#include <TTree.h>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits.h>
#include <sys/stat.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <regex>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#ifdef __CLING__
#pragma cling optimize(2)
#endif

namespace {

constexpr int kNRaw = 1400;
constexpr int kNAdc = 28;
constexpr int kAdcStep = 50;
constexpr double kPi = 3.14159265358979323846;

const std::array<const char*, 8> kSignalNames = {
    "sigxtestminus1",
    "sigxtest1",
    "sigxtestminus2",
    "sigzero",
    "sigxtest2",
    "sigytestminus1",
    "sigy",
    "sigytest1",
};

inline void check(bool cond, const std::string& msg) {
    if (!cond)
        throw std::runtime_error("Verification failed: " + msg);
}

// 转为不含 "." 与 ".." 的绝对路径，用作路径比较与元数据。
TString normalized_absolute_path(const char* path) {
    TString full(path);
    if (!full.BeginsWith("/"))
        full = TString::Format("%s/%s", gSystem->WorkingDirectory(), full.Data());
    std::vector<TString> vec_parts;
    TString current;
    for (int i = 0; i <= full.Length(); ++i) {
        const char ch = i < full.Length() ? full[i] : '/';
        if (ch != '/') {
            current += ch;
            continue;
        }
        if (current.Length() == 0 || current == ".") {
            current.Clear();
        } else if (current == "..") {
            if (!vec_parts.empty()) vec_parts.pop_back();
            current.Clear();
        } else {
            vec_parts.push_back(current);
            current.Clear();
        }
    }
    TString result;
    for (std::size_t i = 0; i < vec_parts.size(); ++i)
        result += TString::Format("/%s", vec_parts[i].Data());
    return result.Length() > 0 ? result : TString("/");
}

// 兼容 TParameter<Long64_t> / TParameter<int> / TParameter<double> 读取标量参数。
double read_param_double(TFile& file, const char* name) {
    if (auto* param = file.Get<TParameter<double>>(name))
        return param->GetVal();
    if (auto* param = file.Get<TParameter<Long64_t>>(name))
        return static_cast<double>(param->GetVal());
    if (auto* param = file.Get<TParameter<int>>(name))
        return static_cast<double>(param->GetVal());
    throw std::runtime_error(std::string("Missing TParameter: ") + name);
}

Long64_t read_param_long64(TFile& file, const char* name) {
    if (auto* param = file.Get<TParameter<Long64_t>>(name))
        return param->GetVal();
    if (auto* param = file.Get<TParameter<int>>(name))
        return static_cast<Long64_t>(param->GetVal());
    if (auto* param = file.Get<TParameter<double>>(name))
        return static_cast<Long64_t>(param->GetVal());
    throw std::runtime_error(std::string("Missing TParameter: ") + name);
}

double get_leaf_double(TTree* tree, const char* name) {
    TLeaf* leaf = tree->GetLeaf(name);
    check(leaf != nullptr, std::string(tree->GetName()) + "." + name);
    return leaf->GetValue();
}

Long64_t get_leaf_long64(TTree* tree, const char* name) {
    TLeaf* leaf = tree->GetLeaf(name);
    check(leaf != nullptr, std::string(tree->GetName()) + "." + name);
    return leaf->GetValueLong64();
}

struct RegionData {
    TTree* tree = nullptr;
    std::vector<Long64_t> ids;
};

struct SourceCheckResult {
    int cell_x = -1;
    int cell_y = -1;
    int phase = -1;
    bool is_valid = false;
};

using StripKey = std::pair<int, int>;

SourceCheckResult check_source(
    Long64_t idx, int ne, double x, double y, double time,
    std::map<StripKey, std::array<double, kNRaw>>& map_strips,
    bool is_single, bool is_replay,
    const std::array<std::array<RegionData, 10>, 10>& mat_regions) {
    check(0.0 <= x && x < 8.0 && 0.0 <= y && y < 8.0 && 0.0 <= time && time < 700.0,
          "check_source bounds");
    const int phase = static_cast<int>(x / 0.1) % 4;
    const bool is_center = (phase == 1 || phase == 2);
    const double query = std::fmod(x, 0.4) + 0.04 - (is_center ? 0.2 : (phase == 3 ? 0.4 : 0.0));
    const int cell_x = static_cast<int>(std::floor(query / 0.008));
    const int cell_y = static_cast<int>(std::floor(std::fmod(y, 0.4) / 0.04));

    if (idx < 0) {
        check(ne == 0 && (std::min(cell_x, cell_y) < 0 || std::max(cell_x, cell_y) >= 10),
              "negative idx must have ne==0 and out-of-range cell");
        return {};
    }

    check(cell_x >= 0 && cell_x < 10 && cell_y >= 0 && cell_y < 10, "cell index out of [0,9]");
    const auto& region = mat_regions[cell_x][cell_y];
    auto it_id = std::lower_bound(region.ids.begin(), region.ids.end(), idx);
    check(it_id != region.ids.end() && *it_id == idx && ne > 0, "source_entry not found or ne<=0");
    const Long64_t entry = static_cast<Long64_t>(it_id - region.ids.begin());

    if (is_replay) {
        TTree* t_replay = region.tree;
        Long64_t source_entry = -1;
        int replay_ne = 0;
        std::array<std::vector<double>*, 8> arr_sig_ptr{};
        t_replay->SetBranchAddress("source_entry", &source_entry);
        t_replay->SetBranchAddress("ne", &replay_ne);
        for (int i_sig = 0; i_sig < 8; ++i_sig)
            t_replay->SetBranchAddress(kSignalNames[i_sig], &arr_sig_ptr[i_sig]);
        check(t_replay->GetEntry(entry) > 0 && source_entry == idx && ne == replay_ne,
              "library replay entry");

        struct MapSpec {
            int axis;
            int start;
            int count;
            int channel;
        };
        const std::array<MapSpec, 2> specs = {{
            {0, -(is_center || phase == 0 ? 1 : 0), is_center ? 3 : 2, is_center ? 2 : 0},
            {1, -1, 3, 5},
        }};
        const int delay = static_cast<int>(time * 2.0);
        const double alpha = time * 2.0 - delay;

        for (const auto& spec : specs) {
            const int base_strip = is_single ? 2 : static_cast<int>((spec.axis == 0 ? x : y) / 0.4);
            for (int i_strip = 0; i_strip < spec.count; ++i_strip) {
                const StripKey key{spec.axis, base_strip + spec.start + i_strip};
                const auto* raw_signal = arr_sig_ptr[spec.channel + i_strip];
                check(raw_signal != nullptr && static_cast<int>(raw_signal->size()) == kNRaw,
                      "library waveform size");
                auto it_strip = map_strips.find(key);
                if (it_strip == map_strips.end()) {
                    std::array<double, kNRaw> zeros{};
                    it_strip = map_strips.emplace(key, zeros).first;
                }
                auto& dest_signal = it_strip->second;
                for (int i_t = 0; i_t < kNRaw - 1 - delay; ++i_t)
                    dest_signal[delay + 1 + i_t] += (*raw_signal)[i_t] * alpha;
                for (int i_t = 0; i_t < kNRaw - delay; ++i_t)
                    dest_signal[delay + i_t] += (*raw_signal)[i_t] * (1.0 - alpha);
            }
        }
        t_replay->ResetBranchAddresses();
        for (auto* ptr_sig : arr_sig_ptr)
            delete ptr_sig;
    }

    return {cell_x, cell_y, phase, true};
}

} // namespace

void verify_AIinit(const char* out_dir, const char* stage_str) {
    const TString dir_out(out_dir);
    const std::string stage(stage_str);

    // 解析雪崩抽样库路径（优先环境变量 RAW_SAMPLE_LIBRARY）。
    TString library_path;
    if (const char* env_lib = std::getenv("RAW_SAMPLE_LIBRARY"); env_lib && env_lib[0] != '\0') {
        library_path = env_lib;
    } else {
        TString macro_path(__FILE__);
        char resolved_macro[PATH_MAX];
        if (realpath(__FILE__, resolved_macro))
            macro_path = resolved_macro;
        macro_path = normalized_absolute_path(macro_path.Data());
        TString macro_dir = gSystem->DirName(macro_path.Data());
        macro_dir = gSystem->DirName(macro_dir.Data());
        library_path = TString::Format("%s/result/samplelibrary_avalanche.root", macro_dir.Data());
    }

    TFile file_library(library_path.Data(), "READ");
    check(!file_library.IsZombie() && !file_library.TestBit(TFile::kRecovered),
          "Cannot open sample library: " + std::string(library_path.Data()));

    std::array<std::array<RegionData, 10>, 10> mat_regions;
    Long64_t total_library_entries = 0;
    for (int ix = 0; ix < 10; ++ix) {
        for (int iy = 0; iy < 10; ++iy) {
            auto* t_region = file_library.Get<TTree>(Form("region_%d_%d", ix, iy));
            check(t_region != nullptr, Form("Missing region_%d_%d", ix, iy));
            t_region->SetBranchStatus("*", 0);
            t_region->SetBranchStatus("source_entry", 1);
            Long64_t source_entry = 0;
            check(t_region->SetBranchAddress("source_entry", &source_entry) >= 0,
                  "region source_entry");
            const Long64_t n_entries = t_region->GetEntries();
            auto& vec_ids = mat_regions[ix][iy].ids;
            vec_ids.reserve(static_cast<size_t>(n_entries));
            for (Long64_t i_entry = 0; i_entry < n_entries; ++i_entry) {
                check(t_region->GetEntry(i_entry) > 0, "region GetEntry");
                if (i_entry > 0)
                    check(source_entry > vec_ids.back(),
                          "region source_entry not strictly increasing");
                vec_ids.push_back(source_entry);
            }
            t_region->ResetBranchAddresses();
            t_region->SetBranchStatus("*", 1);
            mat_regions[ix][iy].tree = t_region;
            total_library_entries += n_entries;
        }
    }
    const Long64_t n_accepted = read_param_long64(file_library, "accepted");
    check(total_library_entries == n_accepted && n_accepted == 83939,
          "sample library total entries != 83939");

    // 预计算时间轴与一阶 CR-RC（tau=50 ns）整形核。
    std::array<double, kNRaw> vec_t_axis{};
    std::array<double, kNAdc> vec_adc_t_axis{};
    for (int i_t = 0; i_t < kNRaw; ++i_t)
        vec_t_axis[i_t] = i_t * 0.5;
    for (int i_adc = 0; i_adc < kNAdc; ++i_adc)
        vec_adc_t_axis[i_adc] = vec_t_axis[i_adc * kAdcStep];

    std::array<std::array<double, kNRaw>, kNAdc> mat_kernel{};
    for (int i_adc = 0; i_adc < kNAdc; ++i_adc) {
        for (int i_t = 0; i_t < kNRaw; ++i_t) {
            const double u = std::max(vec_adc_t_axis[i_adc] - vec_t_axis[i_t], 0.0) / 50.0;
            mat_kernel[i_adc][i_t] = 0.5 * u * std::exp(1.0 - u);
        }
    }

    std::vector<std::string> vec_diagnostics;
    const auto push_diag = [&](const std::string& line) {
        vec_diagnostics.push_back(line);
    };

    const auto verify_file = [&](const TString& path) {
        const TString base_name = gSystem->BaseName(path.Data());
        const int dot = base_name.Last('.');
        const TString stem(base_name.Data(), dot > 0 ? dot : base_name.Length());
        const bool is_single = stem.BeginsWith("tier");
        const TString parent_dir = gSystem->DirName(path.Data());
        const TString parent_name = gSystem->BaseName(parent_dir.Data());
        const TString name = gSystem->BaseName(gSystem->DirName(parent_dir.Data()));
        const int part = std::stoi(std::string(parent_name.Data()).substr(4));
        const int n_events_expected = is_single ? 10000 : 1000;
        const int offset = part * n_events_expected;
        const int number = std::stoi(is_single ? std::string(name.Data()).substr(4) : std::string(name.Data()).substr(1));

        TFile file_data(path.Data(), "READ");
        check(!file_data.IsZombie(), "Cannot open " + std::string(path.Data()));
        check(file_data.GetCompressionSettings() == 505 && !file_data.TestBit(TFile::kRecovered),
              "Compression or recovery check failed: " + std::string(path.Data()));

        auto* t_wave = file_data.Get<TTree>("tree");
        auto* t_ini = file_data.Get<TTree>("tree3");
        auto* t_end = file_data.Get<TTree>("tree2");
        auto* t_meta = file_data.Get<TTree>("simulation_metadata");
        check(t_wave && t_ini && t_end && t_meta,
              "Missing required trees in " + std::string(path.Data()));

        // 读取 simulation_metadata 标量与向量字段。
        std::string* meta_sample_library = nullptr;
        std::vector<double>* meta_tier_lower = nullptr;
        std::vector<double>* meta_tier_upper = nullptr;
        if (t_meta->GetBranch("sampleLibrary"))
            t_meta->SetBranchAddress("sampleLibrary", &meta_sample_library);
        if (t_meta->GetBranch("tierLower"))
            t_meta->SetBranchAddress("tierLower", &meta_tier_lower);
        if (t_meta->GetBranch("tierUpper"))
            t_meta->SetBranchAddress("tierUpper", &meta_tier_upper);
        check(t_meta->GetEntry(0) > 0, "simulation_metadata GetEntry(0)");

        const Long64_t expected_seed =
            420000 + 10000LL * (is_single ? number : 5 + number / 10) + part +
            (is_single ? 1009LL * number : 0);
        const Long64_t seed = get_leaf_long64(t_meta, "seed");
        check(seed == expected_seed, "seed mismatch");
        check(meta_sample_library &&
                  normalized_absolute_path(meta_sample_library->c_str()) == normalized_absolute_path(library_path.Data()),
              "sampleLibrary path mismatch");
        check(get_leaf_long64(t_meta, "runid") == part &&
                  get_leaf_double(t_meta, "totalTime") == 700.0 &&
                  get_leaf_double(t_meta, "gap") == 5.0,
              "runid/totalTime/gap mismatch");
        check(get_leaf_double(t_meta, "uniformPitchSpan") == 1.0 &&
                  get_leaf_long64(t_meta, "nStrips") == 20,
              "uniformPitchSpan/nStrips mismatch");
        check(get_leaf_double(t_meta, "electronicsSampleInterval") == 25.0 &&
                  get_leaf_double(t_meta, "simulationSampleInterval") == 0.5 &&
                  get_leaf_long64(t_meta, "deltaElectron") == 0,
              "sampling/deltaElectron mismatch");
        check(t_wave->GetEntries() == t_ini->GetEntries() &&
                  t_wave->GetEntries() == t_end->GetEntries(),
              "tree/tree3/tree2 entry count mismatch");
        const Long64_t meta_n_events = get_leaf_long64(t_meta, "nEvents");
        check(meta_n_events == n_events_expected, "nEvents mismatch");

        const Long64_t meta_n_primary = get_leaf_long64(t_meta, "primaryElectrons");
        const Long64_t meta_n_drift_success = get_leaf_long64(t_meta, "driftSuccess");
        const Long64_t meta_n_readout_in_range = get_leaf_long64(t_meta, "readoutInRange");
        const Long64_t meta_n_sampled = get_leaf_long64(t_meta, "sampledElectrons");
        const Long64_t meta_n_library_out_of_range = get_leaf_long64(t_meta, "libraryOutOfRange");
        const Long64_t meta_n_empty_region = get_leaf_long64(t_meta, "emptyLibraryRegion");

        TTree* t_attempts = nullptr;
        std::vector<int> vec_saved;
        std::array<int, 7> vec_status{};

        if (is_single) {
            t_attempts = file_data.Get<TTree>("attempts");
            check(t_attempts && t_attempts->GetEntries() == n_events_expected,
                  "attempts tree check");
            auto* named_z0_sampling = file_data.Get<TNamed>("z0_sampling");
            check(named_z0_sampling && std::string(named_z0_sampling->GetTitle()) == "uniform_in_layer",
                  "z0_sampling != uniform_in_layer");
            check(meta_tier_lower && meta_tier_upper &&
                      static_cast<int>(meta_tier_lower->size()) > number &&
                      static_cast<int>(meta_tier_upper->size()) > number,
                  "tierLower/tierUpper missing");
            const double z_low = (*meta_tier_lower)[number];
            const double z_high = (*meta_tier_upper)[number];

            for (int i_attempt = 0; i_attempt < n_events_expected; ++i_attempt) {
                check(t_attempts->GetEntry(i_attempt) > 0, "attempts GetEntry");
                const int attempt_event = static_cast<int>(get_leaf_long64(t_attempts, "event"));
                const int attempt_layer = static_cast<int>(get_leaf_long64(t_attempts, "layer"));
                const int sample_status = static_cast<int>(get_leaf_long64(t_attempts, "sample_status"));
                const int drift_status = static_cast<int>(get_leaf_long64(t_attempts, "drift_status"));
                const double x0 = get_leaf_double(t_attempts, "x0");
                const double y0 = get_leaf_double(t_attempts, "y0");
                const double z0 = get_leaf_double(t_attempts, "z0");
                const double ze1 = get_leaf_double(t_attempts, "ze1");
                const double query_x = get_leaf_double(t_attempts, "query_x_mm");

                check(attempt_event == offset + i_attempt && attempt_layer == number,
                      "attempts event/layer mismatch");
                if (sample_status != 5) {
                    push_diag(Form("%s %d -1 template_status %d %d %.17g %.17g %.17g",
                                   name.Data(), attempt_event, sample_status, drift_status,
                                   z0, ze1, query_x));
                }
                check(z_low <= z0 && z0 < z_high, "attempts z0 out of tier range");
                check(0.8 <= x0 && x0 < 1.2 && 0.8 <= y0 && y0 < 1.2,
                      "attempts x0/y0 range");
                check(sample_status >= 0 && sample_status < 7, "sample_status out of [0,6]");
                vec_status[sample_status] += 1;
                if (sample_status == 5)
                    vec_saved.push_back(attempt_event);
            }
            check(static_cast<Long64_t>(vec_saved.size()) == t_wave->GetEntries(),
                  "saved count != wave entries");
        } else {
            check(get_leaf_double(t_meta, "theta") == static_cast<double>(number) &&
                      get_leaf_double(t_meta, "phi") == 90.0 &&
                      t_wave->GetEntries() == n_events_expected,
                  "track theta/phi/entries mismatch");
            check(get_leaf_long64(t_meta, "outsideTime") == 0, "outsideTime != 0");
            const Long64_t n_clipped_strips = get_leaf_long64(t_meta, "clippedStrips");
            if (n_clipped_strips) {
                push_diag(Form("%s %d -1 part_clipped_strips %lld", name.Data(), offset,
                               static_cast<long long>(n_clipped_strips)));
            }
        }

        // 绑定事例循环分支。
        int wave_event = 0, ini_event = 0, end_event = 0;
        std::vector<double>* vec_wave_t = nullptr;
        std::vector<double>* vec_wave_adc_t = nullptr;
        t_wave->SetBranchAddress("event", &wave_event);
        t_wave->SetBranchAddress("t", &vec_wave_t);
        t_wave->SetBranchAddress("adc_t", &vec_wave_adc_t);
        t_ini->SetBranchAddress("event", &ini_event);
        t_end->SetBranchAddress("event", &end_event);

        // 单电子分支
        Long64_t wave_source_entry = 0;
        int wave_ne = 0, wave_region_x = 0, wave_region_y = 0, wave_phase = 0;
        std::array<std::vector<float>*, 10> arr_wave_sig_raw{};
        std::array<std::vector<double>*, 10> arr_wave_sig_adc{};
        double ini_x0 = 0., ini_y0 = 0., ini_z0 = 0.;
        double end_xe1 = 0., end_ye1 = 0., end_ze1 = 0., end_te1 = 0.;

        // 径迹分支
        double wave_kx = 0., wave_ky = 0., wave_bx = 0., wave_by = 0.;
        double wave_track_x0 = 0., wave_track_y0 = 0., wave_track_mid_x = 0., wave_track_mid_y = 0.;
        std::vector<Long64_t>* vec_tier_avalanche_ne = nullptr;
        std::vector<int>* vec_types = nullptr;
        std::vector<int>* vec_strip_ids = nullptr;
        std::vector<float>* vec_waveforms = nullptr;
        std::vector<double>* vec_waveforms_adc = nullptr;

        std::vector<int>* vec_drift_status = nullptr;
        std::vector<int>* vec_cluster_id = nullptr;
        std::vector<double>* vec_ini_xe0 = nullptr;
        std::vector<double>* vec_ini_ye0 = nullptr;
        std::vector<double>* vec_ini_ze0 = nullptr;
        std::vector<double>* vec_cluster_x = nullptr;
        std::vector<Long64_t>* vec_ini_source_entry = nullptr;
        std::vector<int>* vec_ini_avalanche_ne = nullptr;
        int n_clusters = 0;
        bool is_track_ok = false;

        std::vector<int>* vec_primary_index = nullptr;
        std::vector<double>* vec_end_xe1 = nullptr;
        std::vector<double>* vec_end_ye1 = nullptr;
        std::vector<double>* vec_end_te1 = nullptr;

        if (is_single) {
            t_wave->SetBranchAddress("source_entry", &wave_source_entry);
            t_wave->SetBranchAddress("ne", &wave_ne);
            t_wave->SetBranchAddress("region_x", &wave_region_x);
            t_wave->SetBranchAddress("region_y", &wave_region_y);
            t_wave->SetBranchAddress("phase", &wave_phase);
            for (int axis = 0; axis < 2; ++axis) {
                for (int i_local = 0; i_local < 5; ++i_local) {
                    const int i_sig = axis * 5 + i_local;
                    const char axis_char = axis == 0 ? 'x' : 'y';
                    t_wave->SetBranchAddress(Form("sig%c%d", axis_char, i_local),
                                             &arr_wave_sig_raw[i_sig]);
                    t_wave->SetBranchAddress(Form("sig%c%d_adc", axis_char, i_local),
                                             &arr_wave_sig_adc[i_sig]);
                }
            }
            t_ini->SetBranchAddress("x0", &ini_x0);
            t_ini->SetBranchAddress("y0", &ini_y0);
            t_ini->SetBranchAddress("z0", &ini_z0);
            t_end->SetBranchAddress("xe1", &end_xe1);
            t_end->SetBranchAddress("ye1", &end_ye1);
            t_end->SetBranchAddress("ze1", &end_ze1);
            t_end->SetBranchAddress("te1", &end_te1);
        } else {
            t_wave->SetBranchAddress("kx", &wave_kx);
            t_wave->SetBranchAddress("ky", &wave_ky);
            t_wave->SetBranchAddress("bx", &wave_bx);
            t_wave->SetBranchAddress("by", &wave_by);
            t_wave->SetBranchAddress("track_x0", &wave_track_x0);
            t_wave->SetBranchAddress("track_y0", &wave_track_y0);
            t_wave->SetBranchAddress("track_mid_x", &wave_track_mid_x);
            t_wave->SetBranchAddress("track_mid_y", &wave_track_mid_y);
            t_wave->SetBranchAddress("tier_avalanche_ne", &vec_tier_avalanche_ne);
            t_wave->SetBranchAddress("types", &vec_types);
            t_wave->SetBranchAddress("stripIDs", &vec_strip_ids);
            t_wave->SetBranchAddress("waveforms", &vec_waveforms);
            t_wave->SetBranchAddress("waveforms_adc", &vec_waveforms_adc);

            t_ini->SetBranchAddress("drift_status", &vec_drift_status);
            t_ini->SetBranchAddress("cluster_id", &vec_cluster_id);
            t_ini->SetBranchAddress("xe0", &vec_ini_xe0);
            t_ini->SetBranchAddress("ye0", &vec_ini_ye0);
            t_ini->SetBranchAddress("ze0", &vec_ini_ze0);
            t_ini->SetBranchAddress("cluster_x", &vec_cluster_x);
            t_ini->SetBranchAddress("source_entry", &vec_ini_source_entry);
            t_ini->SetBranchAddress("avalanche_ne", &vec_ini_avalanche_ne);
            t_ini->SetBranchAddress("clusters", &n_clusters);
            t_ini->SetBranchAddress("track_ok", &is_track_ok);

            t_end->SetBranchAddress("primary_index", &vec_primary_index);
            t_end->SetBranchAddress("xe1", &vec_end_xe1);
            t_end->SetBranchAddress("ye1", &vec_end_ye1);
            t_end->SetBranchAddress("te1", &vec_end_te1);
        }

        Long64_t n_valid = 0;
        Long64_t n_sampled = 0;
        Long64_t n_channels = 0;
        double max_adc_diff = 0.0;
        double max_line_error = 0.0;
        Long64_t n_off_line = 0;

        const Long64_t n_wave = t_wave->GetEntries();
        for (Long64_t i_evt = 0; i_evt < n_wave; ++i_evt) {
            check(t_wave->GetEntry(i_evt) > 0 && t_ini->GetEntry(i_evt) > 0 &&
                      t_end->GetEntry(i_evt) > 0,
                  "event GetEntry");
            const int expected_event = is_single ? vec_saved[static_cast<size_t>(i_evt)]
                                                 : offset + static_cast<int>(i_evt);
            check(wave_event == ini_event && wave_event == end_event &&
                      wave_event == expected_event,
                  "event id mismatch");
            check(vec_wave_t && static_cast<int>(vec_wave_t->size()) == kNRaw &&
                      std::equal(vec_t_axis.begin(), vec_t_axis.end(), vec_wave_t->begin()),
                  "t axis mismatch");
            check(vec_wave_adc_t && static_cast<int>(vec_wave_adc_t->size()) == kNAdc &&
                      std::equal(vec_adc_t_axis.begin(), vec_adc_t_axis.end(), vec_wave_adc_t->begin()),
                  "adc_t axis mismatch");

            const bool is_replay = (i_evt == 0);
            std::map<StripKey, std::array<double, kNRaw>> map_strips;
            std::vector<StripKey> vec_keys;
            std::vector<const float*> vec_raw_rows;
            std::vector<const double*> vec_adc_rows;

            if (is_single) {
                check(t_attempts->GetEntry(wave_event - offset) > 0 &&
                          get_leaf_long64(t_attempts, "source_entry") == wave_source_entry &&
                          static_cast<int>(get_leaf_long64(t_attempts, "ne")) == wave_ne,
                      "attempts vs wave mismatch");
                check(get_leaf_double(t_attempts, "x0") == ini_x0 &&
                          get_leaf_double(t_attempts, "y0") == ini_y0 &&
                          get_leaf_double(t_attempts, "z0") == ini_z0,
                      "attempts vs tree3 mismatch");
                check(get_leaf_double(t_attempts, "xe1") == end_xe1 &&
                          get_leaf_double(t_attempts, "ye1") == end_ye1 &&
                          get_leaf_double(t_attempts, "ze1") == end_ze1 &&
                          get_leaf_double(t_attempts, "te1") == end_te1,
                      "attempts vs tree2 mismatch");

                const auto source_check = check_source(
                    wave_source_entry, wave_ne, end_xe1, end_ye1, end_te1,
                    map_strips, true, is_replay, mat_regions);
                check(source_check.is_valid && source_check.cell_x == wave_region_x &&
                          source_check.cell_y == wave_region_y &&
                          source_check.phase == wave_phase,
                      "single cell/phase mismatch");
                ++n_sampled;

                vec_keys.reserve(10);
                vec_raw_rows.reserve(10);
                vec_adc_rows.reserve(10);
                for (int axis = 0; axis < 2; ++axis) {
                    for (int i_local = 0; i_local < 5; ++i_local) {
                        const int i_sig = axis * 5 + i_local;
                        check(arr_wave_sig_raw[i_sig] &&
                                  static_cast<int>(arr_wave_sig_raw[i_sig]->size()) == kNRaw &&
                                  arr_wave_sig_adc[i_sig] &&
                                  static_cast<int>(arr_wave_sig_adc[i_sig]->size()) == kNAdc,
                              "single waveform length mismatch");
                        vec_keys.emplace_back(axis, i_local);
                        vec_raw_rows.push_back(arr_wave_sig_raw[i_sig]->data());
                        vec_adc_rows.push_back(arr_wave_sig_adc[i_sig]->data());
                    }
                }
            } else {
                check(std::abs(wave_kx) < 1.e-12 &&
                          std::abs(wave_ky + std::tan(number * kPi / 180.0)) < 1.e-12,
                      "track slope mismatch");
                const size_t n_prim = vec_ini_ze0->size();
                check(vec_drift_status->size() == n_prim && vec_cluster_id->size() == n_prim,
                      "drift_status/cluster_id/ze0 size mismatch");
                check(n_clusters == static_cast<int>(vec_cluster_x->size()),
                      "clusters count mismatch");
                if (!is_track_ok || n_prim == 0) {
                    push_diag(Form("%s %d -1 track_ok_clusters %s %d", name.Data(), wave_event,
                                   is_track_ok ? "True" : "False", n_clusters));
                }

                check(std::abs(wave_track_x0 - wave_bx - 5.0 * wave_kx) < 1.e-10 &&
                          std::abs(wave_track_mid_x - wave_bx - 2.5 * wave_kx) < 1.e-10 &&
                          std::abs(wave_track_y0 - wave_by - 5.0 * wave_ky) < 1.e-10 &&
                          std::abs(wave_track_mid_y - wave_by - 2.5 * wave_ky) < 1.e-10,
                      "track intercept/midpoint mismatch");

                for (size_t i_prim = 0; i_prim < n_prim; ++i_prim) {
                    const double dx = std::abs((*vec_ini_xe0)[i_prim] - wave_bx -
                                               wave_kx * (*vec_ini_ze0)[i_prim]);
                    const double dy = std::abs((*vec_ini_ye0)[i_prim] - wave_by -
                                               wave_ky * (*vec_ini_ze0)[i_prim]);
                    const double line_res = std::max(dx, dy);
                    if (line_res > max_line_error)
                        max_line_error = line_res;
                    if (line_res > 1.e-9) {
                        push_diag(Form("%s %d %zu off_line_mm %.17g", name.Data(), wave_event,
                                       i_prim, line_res));
                        ++n_off_line;
                    }
                }

                check(vec_ini_source_entry->size() == n_prim &&
                          vec_ini_avalanche_ne->size() == n_prim,
                      "source_entry/avalanche_ne size mismatch");
                Long64_t sum_ne = 0, sum_tier_ne = 0;
                for (int ne_value : *vec_ini_avalanche_ne)
                    sum_ne += ne_value;
                for (Long64_t ne_value : *vec_tier_avalanche_ne)
                    sum_tier_ne += ne_value;
                check(sum_ne == sum_tier_ne, "sum(avalanche_ne) != sum(tier_avalanche_ne)");

                std::set<int> set_end_primary(vec_primary_index->begin(), vec_primary_index->end());
                for (size_t i_prim = 0; i_prim < n_prim; ++i_prim) {
                    if ((*vec_ini_source_entry)[i_prim] >= 0) {
                        check(set_end_primary.count(static_cast<int>(i_prim)) > 0,
                              "positive source_entry missing from primary_index");
                    } else {
                        const bool is_in_end = set_end_primary.count(static_cast<int>(i_prim)) > 0;
                        push_diag(Form("%s %d %zu %s %d", name.Data(), wave_event, i_prim,
                                       is_in_end ? "lookup" : "drift_or_readout",
                                       (*vec_drift_status)[i_prim]));
                    }
                }

                for (size_t i_end = 0; i_end < vec_primary_index->size(); ++i_end) {
                    const int i_prim = (*vec_primary_index)[i_end];
                    check_source((*vec_ini_source_entry)[i_prim], (*vec_ini_avalanche_ne)[i_prim],
                                 (*vec_end_xe1)[i_end], (*vec_end_ye1)[i_end],
                                 (*vec_end_te1)[i_end], map_strips, false, is_replay,
                                 mat_regions);
                    if ((*vec_ini_source_entry)[i_prim] >= 0)
                        ++n_sampled;
                }

                const size_t n_channel = vec_types->size();
                check(vec_strip_ids->size() == n_channel &&
                          vec_waveforms->size() == n_channel * kNRaw &&
                          vec_waveforms_adc->size() == n_channel * kNAdc,
                      "track channel waveform array size mismatch");
                std::set<StripKey> set_unique_keys;
                vec_keys.reserve(n_channel);
                vec_raw_rows.reserve(n_channel);
                vec_adc_rows.reserve(n_channel);
                for (size_t i_channel = 0; i_channel < n_channel; ++i_channel) {
                    const int axis = (*vec_types)[i_channel];
                    const int strip_id = (*vec_strip_ids)[i_channel];
                    check((axis == 0 || axis == 1) && 0 <= strip_id && strip_id < 20,
                          "invalid (type, stripID)");
                    check(set_unique_keys.insert({axis, strip_id}).second,
                          "duplicate (type, stripID)");
                    vec_keys.emplace_back(axis, strip_id);
                    vec_raw_rows.push_back(vec_waveforms->data() + i_channel * kNRaw);
                    vec_adc_rows.push_back(vec_waveforms_adc->data() + i_channel * kNAdc);
                }
            }

            if (is_replay) {
                std::set<StripKey> set_keys(vec_keys.begin(), vec_keys.end());
                for (const auto& strip_entry : map_strips)
                    check(set_keys.count(strip_entry.first) > 0,
                          "replayed strip missing from output keys");
                for (size_t i_channel = 0; i_channel < vec_keys.size(); ++i_channel) {
                    auto it_strip = map_strips.find(vec_keys[i_channel]);
                    const float* raw_row = vec_raw_rows[i_channel];
                    for (int i_t = 0; i_t < kNRaw; ++i_t) {
                        const float expected_value =
                            it_strip != map_strips.end() ? static_cast<float>(it_strip->second[i_t]) : 0.0f;
                        check(raw_row[i_t] == expected_value,
                              "replay mismatch in " + std::string(name.Data()) + " strip (" +
                                  std::to_string(vec_keys[i_channel].first) + "," +
                                  std::to_string(vec_keys[i_channel].second) + ") sample " +
                                  std::to_string(i_t));
                    }
                }
            }

            // 有限性、非零信号与 float 电流重算 ADC 误差检查。
            bool has_raw = false;
            bool has_adc = false;
            for (size_t i_channel = 0; i_channel < vec_keys.size(); ++i_channel) {
                const float* raw_row = vec_raw_rows[i_channel];
                const double* adc_row = vec_adc_rows[i_channel];
                for (int i_t = 0; i_t < kNRaw; ++i_t) {
                    check(std::isfinite(raw_row[i_t]), "non-finite raw waveform");
                    if (raw_row[i_t] != 0.0f)
                        has_raw = true;
                }
                for (int i_adc = 0; i_adc < kNAdc; ++i_adc) {
                    check(std::isfinite(adc_row[i_adc]), "non-finite adc waveform");
                    if (adc_row[i_adc] != 0.0)
                        has_adc = true;
                    double adc_recomputed = 0.0;
                    const auto& kernel_row = mat_kernel[i_adc];
                    for (int i_t = 0; i_t < kNRaw; ++i_t)
                        adc_recomputed += static_cast<double>(raw_row[i_t]) * kernel_row[i_t];
                    const double adc_diff = std::abs(adc_recomputed - adc_row[i_adc]);
                    if (adc_diff > max_adc_diff)
                        max_adc_diff = adc_diff;
                }
            }

            if (!has_raw || !has_adc) {
                push_diag(Form("%s %d -1 empty_signal %zu", name.Data(), wave_event, vec_keys.size()));
            }
            if (has_raw && has_adc)
                ++n_valid;
            n_channels += static_cast<Long64_t>(vec_keys.size());
        }

        check(n_sampled == meta_n_sampled &&
                  meta_n_library_out_of_range == meta_n_readout_in_range - n_sampled &&
                  meta_n_empty_region == 0,
              "summary counts mismatch");
        check(read_param_long64(file_data, "checked_channels") == 3 && max_adc_diff < 1.e-5,
              "checked_channels != 3 or ADC error >= 1e-5");

        // 解析 run.log 中的耗时与峰值内存。
        const TString log_path = TString::Format("%s/run.log", gSystem->DirName(path.Data()));
        std::ifstream stream_log(log_path.Data());
        check(static_cast<bool>(stream_log), "Cannot read run.log for " + std::string(path.Data()));
        std::string log_text;
        std::string log_line;
        while (std::getline(stream_log, log_line))
            log_text += log_line + '\n';
        check(log_text.find("Error in <") == std::string::npos, "ROOT Error found in run.log");

        std::smatch match_wall, match_loop;
        check(std::regex_search(log_text, match_wall, std::regex(R"(wall=([.0-9]+) rss=(\d+))")),
              "Cannot parse wall/rss in run.log");
        check(std::regex_search(log_text, match_loop, std::regex(R"(Timing \(event loop\): ([.0-9]+))")),
              "Cannot parse event loop timing in run.log");
        const std::string wall = match_wall[1].str();
        const std::string rss = match_wall[2].str();
        const std::string loop = match_loop[1].str();

        const double lost_abs = read_param_double(file_data, "lost_abs_fC");
        const double total_abs = read_param_double(file_data, "total_abs_fC");
        const double max_adc_error = read_param_double(file_data, "max_adc_error");
        const double loss = lost_abs / total_abs;
        const double tree_ratio =
            std::round(static_cast<double>(t_wave->GetTotBytes()) / t_wave->GetZipBytes() * 1000.0) / 1000.0;
        FileStat_t file_stat;
        check(gSystem->GetPathInfo(path.Data(), file_stat) == 0, "Cannot stat " + std::string(path.Data()));
        const Long64_t file_bytes = file_stat.fSize;

        std::cout << name << ' '
                  << meta_n_events << ' '
                  << n_valid << ' '
                  << meta_n_primary << ' '
                  << meta_n_drift_success << ' '
                  << meta_n_readout_in_range << ' '
                  << n_sampled << ' '
                  << n_channels << ' '
                  << file_bytes << ' '
                  << tree_ratio << ' '
                  << wall << ' '
                  << loop << ' '
                  << rss << ' '
                  << std::setprecision(16) << loss << ' '
                  << max_adc_error << ' '
                  << max_adc_diff << ' '
                  << max_line_error << ' '
                  << n_off_line;
        if (is_single) {
            for (int status_value : vec_status)
                std::cout << ' ' << status_value;
        }
        std::cout << ' ' << part << ' ' << seed << ' '
                  << lost_abs << ' ' << total_abs << std::endl;

        t_wave->ResetBranchAddresses();
        t_ini->ResetBranchAddresses();
        t_end->ResetBranchAddresses();
        t_meta->ResetBranchAddresses();
        delete meta_sample_library;
        delete meta_tier_lower;
        delete meta_tier_upper;
        delete vec_wave_t;
        delete vec_wave_adc_t;
        for (auto* ptr_sig : arr_wave_sig_raw) delete ptr_sig;
        for (auto* ptr_sig : arr_wave_sig_adc) delete ptr_sig;
        delete vec_tier_avalanche_ne;
        delete vec_types;
        delete vec_strip_ids;
        delete vec_waveforms;
        delete vec_waveforms_adc;
        delete vec_drift_status;
        delete vec_cluster_id;
        delete vec_ini_xe0;
        delete vec_ini_ye0;
        delete vec_ini_ze0;
        delete vec_cluster_x;
        delete vec_ini_source_entry;
        delete vec_ini_avalanche_ne;
        delete vec_primary_index;
        delete vec_end_xe1;
        delete vec_end_ye1;
        delete vec_end_te1;
    };

    std::cout << "group attempts valid primary drift inRange sampled channels bytes treeRatio "
                 "wall_s loop_s rss_KiB lostFraction GarfieldDiff floatDiff lineDiff_mm off_line "
                 "status0_to_6 part seed lost_abs_fC total_abs_fC"
              << std::endl;

    std::vector<TString> vec_paths;
    if (stage == "templates") {
        for (int i_tier = 0; i_tier < 5; ++i_tier)
            for (int i_part = 0; i_part < 5; ++i_part)
                vec_paths.push_back(
                    TString::Format("%s/tier%d/part%02d/tier%d.root", dir_out.Data(), i_tier, i_part, i_tier));
    } else if (stage == "tracks") {
        for (int i_row = 0; i_row < 5; ++i_row)
            for (int i_part = 0; i_part < 10; ++i_part)
                vec_paths.push_back(
                    TString::Format("%s/y%d/part%02d/events.root", dir_out.Data(), 10 * i_row, i_part));
    } else {
        throw std::invalid_argument("Expected templates or tracks");
    }

    for (const auto& path : vec_paths)
        verify_file(path);

    std::cerr << "group event primary_index diagnostic value\n";
    for (const auto& line : vec_diagnostics)
        std::cerr << line << '\n';
    std::cerr.flush();
}
