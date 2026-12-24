// 基于抽样库的单电子分层原始电流与电子学成形模拟。
// 波形条编号相对漂移落点（0..2，1 为中心条）；默认单位 mm、ns、deg、fC，调 Garfield++ 时经 mm_to_cm/cm_to_mm 换算。
#include "macro/raw_sample_AIinit.C"
#include "sim_config.h"

#include <Garfield/AvalancheMC.hh>
#include <Garfield/ComponentComsol.hh>
#include <Garfield/MediumMagboltz.hh>
#include <Garfield/Random.hh>
#include <Garfield/RandomEngineRoot.hh>
#include <Garfield/Sensor.hh>

#include <TFile.h>
#include <TRandom3.h>
#include <TTree.h>

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <spawn.h>
#include <stdexcept>
#include <string>
#include <sys/wait.h>
#include <vector>

extern char** environ;

int main(int argc, char* argv[]) try {
    using namespace Garfield;
    using namespace sim_config;
    using namespace avalanche_library;

    bool is_z_uniform = false;
    std::vector<char*> vec_pos_args;
    vec_pos_args.push_back(argv[0]);
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--z-uniform")
            is_z_uniform = true;
        else
            vec_pos_args.push_back(argv[i]);
    }
    const int n_pos_argc = static_cast<int>(vec_pos_args.size());
    if (n_pos_argc < 3 || n_pos_argc > 5 || !std::filesystem::is_regular_file(vec_pos_args[1])) {
        std::cerr << "Usage: template [--z-uniform] config.json reference-events.root [layer-index [y0-bin]]\n";
        return 1;
    }

    // ===== 1. 读取径迹结果里的层深和模板配置 =====
    SimConfig cfg = read_sim_config(vec_pos_args[1]);
    constexpr double kZBottom = 0.1; // mm（对应 0.01 cm）
    constexpr int kPhysicalStrips = 20, kOutputStrips = 3, kCenterStrip = 1;
    const double pitch = cfg.simulation.pitch; // mm
    const double gap = cfg.simulation.gap;     // mm
    const double dt = cfg.simulation.sample_interval; // ns
    if (cfg.simulation.n_events == 0 || pitch <= 0. || gap <= kZBottom ||
        !std::isfinite(dt) || dt <= 0. || !std::isfinite(cfg.total_time) || cfg.total_time <= 0.)
        throw std::runtime_error("Invalid template configuration");

    const std::string library_file = sample_library_path(cfg.simulation.field_file);
    RawSample sample(library_file, cfg.simulation.field_file);
    if (std::abs(dt - sample.dt) > 1.e-9 * sample.dt ||
        std::abs(cfg.total_time - sample.n_time * sample.dt) > 1.e-9 * sample.dt)
        throw std::runtime_error("Configured sample_interval or total_time does not match sample library");

    constexpr int kInjectionYBins = 10;
    const bool is_split_y0 = (n_pos_argc == 5);
    int injection_y_bin = 0;
    double injection_y_low = -0.5, injection_y_high = 0.5; // 相对 1 mm 发射中心，以 pitch 为单位
    if (is_split_y0) {
        size_t parsed = 0;
        injection_y_bin = std::stoi(vec_pos_args[4], &parsed);
        if (vec_pos_args[4][parsed] != '\0' || injection_y_bin < 0 || injection_y_bin >= kInjectionYBins ||
            cfg.simulation.run_id != 0)
            throw std::runtime_error("Invalid y0 bin or nonzero run_id in target-count mode");
        injection_y_low += static_cast<double>(injection_y_bin) / kInjectionYBins;
        injection_y_high = -0.5 + static_cast<double>(injection_y_bin + 1) / kInjectionYBins;
        cfg.output_dir += "/y0_bin" + std::to_string(injection_y_bin);
    }

    const std::string reference_file = vec_pos_args[2];
    std::vector<double> vec_tier_lower, vec_tier_upper, vec_tier_center; // mm
    {
        TFile file_ref(reference_file.c_str(), "READ");
        if (file_ref.IsZombie())
            throw std::runtime_error("Cannot open reference file " + reference_file);
        const auto ref_meta = read_root_metadata(file_ref);
        const auto& ref_sim = ref_meta.at("config").at("simulation");
        const auto& ref_elec = ref_meta.at("config").at("electronics");
        const auto& ref_rt = ref_meta.at("runtime");
        if (ref_sim.at("field_file").get<std::string>() != cfg.simulation.field_file ||
            ref_sim.at("gas_file").get<std::string>() != cfg.simulation.gas_file ||
            std::abs(ref_sim.at("gap").get<double>() - gap) > 1.e-9 ||
            std::abs(ref_sim.at("pitch").get<double>() - pitch) > 1.e-9 ||
            std::abs(ref_elec.at("sample_interval").get<double>() - cfg.electronics.sample_interval) > 1.e-9)
            throw std::runtime_error("Reference field, gas, geometry or layer interval differs from template config");
        vec_tier_lower = ref_rt.at("tierLower_mm").get<std::vector<double>>();
        vec_tier_upper = ref_rt.at("tierUpper_mm").get<std::vector<double>>();
        vec_tier_center = ref_rt.at("tierCenter_mm").get<std::vector<double>>();
    }
    if (vec_tier_center.empty() || vec_tier_lower.size() != vec_tier_center.size() ||
        vec_tier_upper.size() != vec_tier_center.size())
        throw std::runtime_error("Inconsistent reference layer count");
    for (size_t i_layer = 0; i_layer < vec_tier_center.size(); ++i_layer) {
        if (!(vec_tier_lower[i_layer] >= kZBottom && vec_tier_upper[i_layer] <= gap &&
              vec_tier_lower[i_layer] < vec_tier_center[i_layer] &&
              vec_tier_center[i_layer] < vec_tier_upper[i_layer]))
            throw std::runtime_error("Invalid depth in reference layer " + std::to_string(i_layer));
    }

    int first_layer = 0;
    int end_layer = static_cast<int>(vec_tier_center.size());
    if (n_pos_argc >= 4) {
        size_t parsed = 0;
        first_layer = std::stoi(vec_pos_args[3], &parsed);
        if (vec_pos_args[3][parsed] != '\0' || first_layer < 0 || first_layer >= end_layer)
            throw std::runtime_error("Invalid template layer index");
        end_layer = first_layer + 1;
    }
    std::vector<int> vec_layers;
    for (int i_layer = first_layer; i_layer < end_layer; ++i_layer) {
        const std::string path = cfg.output_dir + "/tier" + std::to_string(i_layer) + ".root";
        if (!std::filesystem::exists(path))
            vec_layers.push_back(i_layer);
        else if (!std::filesystem::is_regular_file(path) || std::filesystem::file_size(path) == 0)
            throw std::runtime_error("Invalid existing output " + path);
        else
            std::cout << "Using existing template " << path << '\n';
    }
    if (vec_layers.empty())
        return 0;

    // Garfield 的高斯随机数有进程级缓存，每层在独立进程运行。
    if (n_pos_argc == 3) {
        std::string z_flag = "--z-uniform";
        for (int i_layer : vec_layers) {
            std::string layer_arg = std::to_string(i_layer);
            std::vector<char*> vec_child_args;
            vec_child_args.push_back(vec_pos_args[0]);
            if (is_z_uniform)
                vec_child_args.push_back(z_flag.data());
            vec_child_args.push_back(vec_pos_args[1]);
            vec_child_args.push_back(vec_pos_args[2]);
            vec_child_args.push_back(layer_arg.data());
            vec_child_args.push_back(nullptr);
            pid_t child = 0;
            if (posix_spawnp(&child, vec_pos_args[0], nullptr, nullptr, vec_child_args.data(), environ) != 0)
                throw std::runtime_error("Cannot launch template layer " + layer_arg);
            int status = 0;
            pid_t waited = 0;
            do {
                waited = waitpid(child, &status, 0);
            } while (waited < 0 && errno == EINTR);
            if (waited != child || !WIFEXITED(status) || WEXITSTATUS(status) != 0)
                throw std::runtime_error("Template layer failed: " + layer_arg);
        }
        return 0;
    }

    int layer = vec_layers.front();
    unsigned int layer_seed = cfg.simulation.seed + 1009u * static_cast<unsigned int>(layer);
    if (is_split_y0)
        layer_seed += 1000003u * static_cast<unsigned int>(injection_y_bin);
    const unsigned int drift_seed = layer_seed ^ 0x9e3779b9u;
    TRandom3 rng(layer_seed);
    RandomEngineRoot drift_rng;
    drift_rng.SetSeed(drift_seed);
    Random::SetEngine(drift_rng);

    const int n_time = sample.n_time;
    AdcSampler electronics(cfg.electronics, n_time, dt);
    std::vector<double> vec_t = sample.vec_t;

    // ===== 2. 初始化漂移 =====
    const auto& detector_dir = cfg.simulation.detector_dir;
    MediumMagboltz gas;
    if (!gas.LoadGasFile(detector_dir + "/" + cfg.simulation.gas_file))
        throw std::runtime_error("Cannot load configured gas");
    gas.EnablePenningTransfer(0.20, 0.0, "ar");
    if (!gas.LoadIonMobility("IonMobility_Ar+_Ar.txt"))
        throw std::runtime_error("Missing ion mobility table");
    gas.SetMaxElectronEnergy(200.0);

    ComponentComsol field;
    if (!field.Initialise((detector_dir + "/mesh.mphtxt").c_str(), (detector_dir + "/mplist.txt").c_str(),
                          (detector_dir + "/" + cfg.simulation.field_file).c_str(), "mm"))
        throw std::runtime_error("Cannot load field map");
    field.EnablePeriodicityX();
    field.EnablePeriodicityY();
    field.SetGas(&gas);

    Sensor sensor(&field);
    sensor.SetArea(0.0, 0.0, mm_to_cm(kZBottom),
                   mm_to_cm(kPhysicalStrips * pitch), mm_to_cm(kPhysicalStrips * pitch),
                   mm_to_cm(gap + kZBottom));
    sensor.SetTimeWindow(0.0, dt, n_time);
    AvalancheMC drift(&sensor);
    drift.SetTimeWindow(0.0, 2.0 * cfg.total_time);
    drift.SetDistanceSteps(mm_to_cm(0.01)); // 0.01 mm = 1e-3 cm

    // ===== 3. 单电子发射与抽样输出 =====
    std::filesystem::create_directories(cfg.output_dir);
    const std::string output_file = cfg.output_dir + "/tier" + std::to_string(layer) + ".root";
    const std::string partial_file = output_file + ".partial";
    TFile file_out(partial_file.c_str(), "CREATE", "", 505);
    if (file_out.IsZombie())
        throw std::runtime_error("Cannot create output file " + output_file);

    int event = 0, ne = 0, drift_status = 0;
    int x_bin = -1, y_bin = -1, x_strip = -1, y_strip = -1, phase = -1;
    Long64_t source_entry = -1;
    bool is_sampled = false;
    double x0 = 0., y0 = 0., z0 = vec_tier_center[layer];
    double xe1 = 0., ye1 = 0., ze1 = 0., te1 = 0.;
    std::vector<double> mat_raw[2][kOutputStrips], mat_adc[2][kOutputStrips];
    std::vector<float> mat_current[2][kOutputStrips];

    // 输出树名与分支名保持与下游 build_template/diagnostics 兼容。
    TTree t_wave("tree", "Single-electron sampled waveforms (3 strips centered at index 1)");
    t_wave.Branch("event", &event);
    t_wave.Branch("layer", &layer);
    t_wave.Branch("ne", &ne);
    t_wave.Branch("source_entry", &source_entry);
    t_wave.Branch("region_x", &x_bin);
    t_wave.Branch("region_y", &y_bin);
    t_wave.Branch("x_strip", &x_strip);
    t_wave.Branch("y_strip", &y_strip);
    t_wave.Branch("phase", &phase);
    t_wave.Branch("t", &vec_t);
    t_wave.Branch("adc_t", &electronics.vec_adc_t);
    for (int i_strip = 0; i_strip < kOutputStrips; ++i_strip) {
        t_wave.Branch(Form("sigx%d", i_strip), &mat_current[0][i_strip]);
        t_wave.Branch(Form("sigy%d", i_strip), &mat_current[1][i_strip]);
        t_wave.Branch(Form("sigx%d_adc", i_strip), &mat_adc[0][i_strip]);
        t_wave.Branch(Form("sigy%d_adc", i_strip), &mat_adc[1][i_strip]);
    }

    TTree t_init("tree3", "Initial positions of all attempts; mm");
    t_init.Branch("event", &event);
    t_init.Branch("layer", &layer);
    t_init.Branch("sampled", &is_sampled);
    t_init.Branch("x0", &x0);
    t_init.Branch("y0", &y0);
    t_init.Branch("z0", &z0);

    TTree t_endpoint("tree2", "Drift endpoints of successful samples; mm and ns");
    t_endpoint.Branch("event", &event);
    t_endpoint.Branch("layer", &layer);
    t_endpoint.Branch("xe1", &xe1);
    t_endpoint.Branch("ye1", &ye1);
    t_endpoint.Branch("ze1", &ze1);
    t_endpoint.Branch("te1", &te1);

    Long64_t n_attempts = 0, n_drift_ok = 0, n_readout_ok = 0;
    Long64_t n_lib_oob = 0, n_empty_reg = 0, n_sampled = 0, n_ne_zero = 0, n_saved = 0;
    const auto t_start = std::chrono::steady_clock::now();

    for (unsigned int i_evt = 0; (is_split_y0 ? n_saved : i_evt) < cfg.simulation.n_events; ++i_evt) {
        if (is_split_y0 && i_evt >= static_cast<unsigned int>(std::numeric_limits<int>::max()))
            throw std::runtime_error("Event identifier limit reached before finishing y0 bin");
        event = static_cast<int>(i_evt + cfg.simulation.run_id * cfg.simulation.n_events);
        sensor.ClearSignal();

        x0 = 1.0 + pitch * rng.Uniform(-0.5, 0.5);
        y0 = 1.0 + pitch * rng.Uniform(injection_y_low, injection_y_high);
        z0 = is_z_uniform ? rng.Uniform(vec_tier_lower[layer], vec_tier_upper[layer]) : vec_tier_center[layer];
        is_sampled = false;
        ++n_attempts;

        const bool is_drift_ok = drift.DriftElectron(mm_to_cm(x0), mm_to_cm(y0), mm_to_cm(z0), 0.0, 1);
        if (!is_drift_ok || drift.GetNumberOfElectronEndpoints() == 0) {
            t_init.Fill();
            continue;
        }
        double xs_cm = 0., ys_cm = 0., zs_cm = 0., ts = 0., xe_cm = 0., ye_cm = 0., ze_cm = 0.;
        drift.GetElectronEndpoint(0, xs_cm, ys_cm, zs_cm, ts, xe_cm, ye_cm, ze_cm, te1, drift_status);
        xe1 = cm_to_mm(xe_cm);
        ye1 = cm_to_mm(ye_cm);
        ze1 = cm_to_mm(ze_cm);
        if (drift_status != -1 || std::abs(ze1 - kZBottom) > 1.e-3) {
            t_init.Fill();
            continue;
        }
        ++n_drift_ok;

        x_strip = static_cast<int>(std::floor(xe1 / pitch));
        y_strip = static_cast<int>(std::floor(ye1 / pitch));
        if (x_strip < 0 || x_strip >= kPhysicalStrips || y_strip < 0 || y_strip >= kPhysicalStrips) {
            t_init.Fill();
            continue;
        }
        ++n_readout_ok;

        const auto hit = lookup_region(kSourceGrid, xe1, ye1, pitch);
        if (!hit.region.is_valid()) {
            ++n_lib_oob;
            t_init.Fill();
            continue;
        }
        if (!sample.draw_sample(hit.region, rng)) {
            ++n_empty_reg;
            t_init.Fill();
            continue;
        }
        const auto [begin, alpha] = calc_delay(te1, dt);
        if (begin < 0 || begin >= n_time) {
            t_init.Fill();
            continue;
        }

        phase = hit.phase;
        x_bin = hit.region.ix;
        y_bin = hit.region.iy;
        ne = sample.ne;
        source_entry = sample.source_entry;
        ++n_sampled;
        if (ne == 0)
            ++n_ne_zero;

        for (int i_dir = 0; i_dir < 2; ++i_dir)
            for (int i_strip = 0; i_strip < kOutputStrips; ++i_strip)
                mat_raw[i_dir][i_strip].assign(n_time, 0.);

        for_each_strip(phase, kCenterStrip, kCenterStrip, [&](int i_dir, int i_strip, int i_chan) {
            electronics.add_shifted(mat_raw[i_dir][i_strip], sample.mat_raw[i_chan], begin, alpha);
        });
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            for (int i_strip = 0; i_strip < kOutputStrips; ++i_strip) {
                mat_adc[i_dir][i_strip] = electronics.sample_adc(mat_raw[i_dir][i_strip]);
                mat_current[i_dir][i_strip].assign(mat_raw[i_dir][i_strip].begin(), mat_raw[i_dir][i_strip].end());
            }
        }

        is_sampled = true;
        t_wave.Fill();
        t_endpoint.Fill();
        t_init.Fill();
        ++n_saved;
        if (is_split_y0 && n_saved % 1000 == 0)
            std::cout << "y0 bin " << injection_y_bin << ": " << n_saved << " / "
                      << cfg.simulation.n_events << " saved from " << n_attempts << " attempts\n";
    }

    // ===== 4. 保存数据树与内嵌 JSON 元数据 =====
    if (!file_out.cd())
        throw std::runtime_error("Cannot select output");
    if (t_wave.Write() <= 0 || t_init.Write() <= 0 || t_endpoint.Write() <= 0)
        throw std::runtime_error("Cannot write template trees");

    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    nlohmann::json run_meta = {
        {"program", "template"},
        {"output_file", output_file},
        {"config", sim_config_to_json(cfg)},
        {"runtime", {
            {"layer", layer},
            {"layer_seed", layer_seed},
            {"drift_seed", drift_seed},
            {"reference_file", reference_file},
            {"sample_library", library_file},
            {"library_source_dir", sample.source_dir},
            {"library_field_file", sample.field_file},
            {"z0_sampling", is_z_uniform ? "uniform_in_layer" : "fixed_layer_center"},
            {"tierLower_mm", vec_tier_lower[layer]},
            {"tierUpper_mm", vec_tier_upper[layer]},
            {"tierCenter_mm", vec_tier_center[layer]},
            {"physical_strips", kPhysicalStrips},
            {"output_strips", kOutputStrips},
            {"center_strip", kCenterStrip},
            {"n_time", n_time},
            {"dt", dt},
            {"n_adc", electronics.vec_adc_t.size()},
            {"adc_step", electronics.adc_step},
            {"units", {{"length", "mm"}, {"time", "ns"}, {"raw", "fC/ns"}, {"adc", "fC"}}}
        }},
        {"summary", {
            {"attempts", n_attempts},
            {"drift_success", n_drift_ok},
            {"readout_in_range", n_readout_ok},
            {"library_out_of_range", n_lib_oob},
            {"empty_library_region", n_empty_reg},
            {"sampled_electrons", n_sampled},
            {"ne_zero_electrons", n_ne_zero},
            {"saved_entries", n_saved},
            {"failed_attempts", n_attempts - n_saved},
            {"elapsed_seconds", elapsed}
        }}
    };
    if (is_split_y0) {
        run_meta["runtime"]["injection_y0_bin"] = injection_y_bin;
        run_meta["runtime"]["injection_y0_low"] = 1.0 + pitch * injection_y_low;
        run_meta["runtime"]["injection_y0_high"] = 1.0 + pitch * injection_y_high;
    }
    write_root_metadata(file_out, run_meta);

    for (auto* t_ptr : {&t_wave, &t_init, &t_endpoint})
        t_ptr->SetDirectory(nullptr);
    file_out.Close();
    if (file_out.TestBit(TFile::kWriteError))
        throw std::runtime_error("ROOT write failure");
    std::filesystem::rename(partial_file, output_file);

    std::cout << "Tier " << layer << ": attempts=" << n_attempts << ", saved=" << n_saved
              << " (ne=0: " << n_ne_zero << "), elapsed=" << elapsed << " s\n"
              << "Done! Output written to " << output_file << '\n';
    return 0;
} catch (const std::exception& error) {
    std::cerr << "Error: " << error.what() << '\n';
    return 1;
}
