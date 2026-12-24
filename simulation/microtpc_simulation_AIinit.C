// 基于抽样库的径迹原始电流与电子学成形模拟。
// 默认单位：mm、ns、deg、fC；调用 Garfield++ 时统一用 mm_to_cm / cm_to_mm 换算。
#include "macro/raw_sample_AIinit.C"
#include "sim_config.h"

#include <Garfield/AvalancheMC.hh>
#include <Garfield/ComponentComsol.hh>
#include <Garfield/MediumMagboltz.hh>
#include <Garfield/Random.hh>
#include <Garfield/RandomEngineRoot.hh>
#include <Garfield/Sensor.hh>
#include <Garfield/TrackHeed.hh>

#include <TFile.h>
#include <TRandom3.h>
#include <TTree.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

int main(int argc, char* argv[]) try {
    using namespace Garfield;
    using namespace sim_config;
    using namespace avalanche_library;

    // ===== 1. 读取配置和雪崩抽样库 =====
    if (argc != 2 || !std::filesystem::is_regular_file(argv[1])) {
        std::cerr << "Usage: track config.json\n";
        return 1;
    }
    const SimConfig cfg = read_sim_config(argv[1]);
    const std::string output_file = cfg.output_dir + "/events.root";
    if (std::filesystem::exists(output_file)) {
        std::cerr << "Output already exists: " << output_file << '\n';
        return 1;
    }

    constexpr double kZBottom = 0.1; // mm（对应 0.01 cm）
    constexpr int kNStrips = 20;
    const double pitch = cfg.simulation.pitch; // mm
    const double gap = cfg.simulation.gap;     // mm
    const double dt = cfg.simulation.sample_interval; // ns
    if (cfg.simulation.n_events == 0 || pitch <= 0. || gap <= kZBottom ||
        !std::isfinite(dt) || dt <= 0. || !std::isfinite(cfg.total_time) || cfg.total_time <= 0. ||
        !std::isfinite(cfg.simulation.uniform_pitch_span) || cfg.simulation.uniform_pitch_span <= 0.)
        throw std::runtime_error("Invalid track configuration");

    const std::string library_file = sample_library_path(cfg.simulation.field_file);
    RawSample sample(library_file, cfg.simulation.field_file);
    if (std::abs(dt - sample.dt) > 1.e-9 * sample.dt ||
        std::abs(cfg.total_time - sample.n_time * sample.dt) > 1.e-9 * sample.dt)
        throw std::runtime_error("Configured sample_interval or total_time does not match sample library");

    const int n_time = sample.n_time;
    const unsigned int drift_seed = cfg.simulation.seed ^ 0x9e3779b9u;
    TRandom3 rng(cfg.simulation.seed);
    RandomEngineRoot drift_rng;
    drift_rng.SetSeed(drift_seed);
    Random::SetEngine(drift_rng);

    AdcSampler electronics(cfg.electronics, n_time, dt);
    std::vector<double> vec_t = sample.vec_t;

    // ===== 2. 初始化漂移和分层 =====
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

    const double readout_center = 0.5 * kNStrips * pitch; // mm
    const double z_mid = 0.5 * gap;                       // mm
    double ex = 0., ey = 0., ez = 0., vx_cm = 0., vy_cm = 0., vz_cm = 0.;
    int field_status = 0;
    Medium* medium = nullptr;
    field.ElectricField(mm_to_cm(readout_center), mm_to_cm(readout_center), mm_to_cm(z_mid),
                        ex, ey, ez, medium, field_status);
    if (field_status != 0 || medium != &gas ||
        !gas.ElectronVelocity(ex, ey, ez, 0., 0., 0., vx_cm, vy_cm, vz_cm))
        throw std::runtime_error("Cannot calculate central drift velocity");
    const double dz = cm_to_mm(std::abs(vz_cm)) * cfg.electronics.sample_interval; // mm
    if (dz <= 0.)
        throw std::runtime_error("The z drift velocity is zero");

    std::vector<double> vec_tier_lower, vec_tier_upper, vec_tier_center; // mm
    for (unsigned int i_tier = 0; i_tier * dz < gap; ++i_tier) {
        const double lo = std::max(kZBottom, i_tier * dz);
        const double hi = std::min((i_tier + 1) * dz, gap);
        if (hi > lo) {
            vec_tier_lower.push_back(lo);
            vec_tier_upper.push_back(hi);
            vec_tier_center.push_back(0.5 * (lo + hi));
        }
    }
    if (vec_tier_center.empty())
        throw std::runtime_error("No drift layers generated");

    Sensor sensor(&field);
    sensor.SetArea(0.0, 0.0, mm_to_cm(kZBottom),
                   mm_to_cm(kNStrips * pitch), mm_to_cm(kNStrips * pitch), mm_to_cm(gap + kZBottom));
    sensor.SetTimeWindow(0.0, dt, n_time);
    AvalancheMC drift(&sensor);
    drift.SetTimeWindow(0.0, 2.0 * cfg.total_time);
    drift.SetDistanceSteps(mm_to_cm(0.01));

    TrackHeed track(&sensor);
    track.SetParticle("muon");
    track.SetEnergy(150.e9);
    if (cfg.simulation.use_delta_electron)
        track.EnableDeltaElectronTransport();
    else
        track.DisableDeltaElectronTransport();

    // ===== 3. 建立事例波形和逐电子位置树 =====
    const std::string partial_file = output_file + ".partial";
    std::filesystem::create_directories(cfg.output_dir);
    TFile file_out(partial_file.c_str(), "CREATE", "", 505);
    if (file_out.IsZombie())
        throw std::runtime_error("Cannot create output file " + output_file);

    int event = 0;
    const double theta_rad = cfg.simulation.theta * M_PI / 180.0;
    const double phi_rad = cfg.simulation.phi * M_PI / 180.0;
    const double dx = std::sin(theta_rad) * std::cos(phi_rad);
    const double dy = std::sin(theta_rad) * std::sin(phi_rad);
    const double track_dz = -std::cos(theta_rad);
    double kx = dx / track_dz, ky = dy / track_dz;
    double bx = 0., by = 0., top_x = 0., top_y = 0., mid_x = 0., mid_y = 0.; // mm
    std::vector<int> vec_types, vec_strip_ids, vec_primary_index;
    std::vector<float> vec_waveforms;
    std::vector<double> vec_adc_waveforms;
    std::vector<Long64_t> vec_tier_ne(vec_tier_center.size(), 0);
    std::vector<double> mat_raw[2][kNStrips];

    // 输出树名与分支名保持与下游 analysis/sim 兼容。
    TTree t_wave("tree", "Track sampled data");
    t_wave.Branch("event", &event, "event/I");
    t_wave.Branch("t", &vec_t);
    t_wave.Branch("adc_t", &electronics.vec_adc_t);
    t_wave.Branch("types", &vec_types);
    t_wave.Branch("stripIDs", &vec_strip_ids);
    t_wave.Branch("waveforms", &vec_waveforms);
    t_wave.Branch("waveforms_adc", &vec_adc_waveforms);
    t_wave.Branch("tier_avalanche_ne", &vec_tier_ne);
    t_wave.Branch("kx", &kx, "kx/D");
    t_wave.Branch("bx", &bx, "bx/D");
    t_wave.Branch("ky", &ky, "ky/D");
    t_wave.Branch("by", &by, "by/D");
    t_wave.Branch("track_x0", &top_x, "track_x0/D");
    t_wave.Branch("track_y0", &top_y, "track_y0/D");
    t_wave.Branch("track_mid_x", &mid_x, "track_mid_x/D");
    t_wave.Branch("track_mid_y", &mid_y, "track_mid_y/D");

    std::vector<double> vec_xe, vec_ye, vec_ze, vec_te;
    std::vector<int> vec_end_strip_x, vec_end_strip_y;
    TTree t_endpoint("tree2", "Electron endpoint positions per event");
    t_endpoint.Branch("event", &event, "event/I");
    t_endpoint.Branch("primary_index", &vec_primary_index);
    t_endpoint.Branch("xe1", &vec_xe);
    t_endpoint.Branch("ye1", &vec_ye);
    t_endpoint.Branch("ze1", &vec_ze);
    t_endpoint.Branch("te1", &vec_te);
    t_endpoint.Branch("xe_stripid", &vec_end_strip_x);
    t_endpoint.Branch("ye_stripid", &vec_end_strip_y);

    std::vector<double> vec_x0, vec_y0, vec_z0, vec_t0, vec_e0;
    std::vector<int> vec_init_strip_x, vec_init_strip_y, vec_aval_ne, vec_drift_status;
    std::vector<Long64_t> vec_source_entry;
    TTree t_init("tree3", "Electron initial ionization positions per event");
    t_init.Branch("event", &event, "event/I");
    t_init.Branch("xe0", &vec_x0);
    t_init.Branch("ye0", &vec_y0);
    t_init.Branch("ze0", &vec_z0);
    t_init.Branch("te0", &vec_t0);
    t_init.Branch("ee0", &vec_e0);
    t_init.Branch("xe0_stripid", &vec_init_strip_x);
    t_init.Branch("ye0_stripid", &vec_init_strip_y);
    t_init.Branch("avalanche_ne", &vec_aval_ne);
    t_init.Branch("source_entry", &vec_source_entry);
    t_init.Branch("drift_status", &vec_drift_status);

    Long64_t n_primary = 0, n_drift_ok = 0, n_readout_ok = 0;
    Long64_t n_lib_oob = 0, n_empty_reg = 0, n_sampled = 0, n_ne_zero = 0;
    const auto t_start = std::chrono::steady_clock::now();

    // ===== 4. 产生电离电子、漂移查库并按条叠加 =====
    const auto sample_electron = [&](double x_cm, double y_cm, double z_cm, double arrival, double energy) {
        ++n_primary;
        const double x_mm = cm_to_mm(x_cm);
        const double y_mm = cm_to_mm(y_cm);
        const double z_mm = cm_to_mm(z_cm);
        vec_x0.push_back(x_mm);
        vec_y0.push_back(y_mm);
        vec_z0.push_back(z_mm);
        vec_t0.push_back(arrival);
        vec_e0.push_back(energy);
        vec_init_strip_x.push_back(static_cast<int>(std::floor(x_mm / pitch)));
        vec_init_strip_y.push_back(static_cast<int>(std::floor(y_mm / pitch)));
        vec_aval_ne.push_back(0);
        vec_source_entry.push_back(-1);

        const bool is_ok = drift.DriftElectron(x_cm, y_cm, z_cm, arrival, 1);
        vec_drift_status.push_back(is_ok ? 101 : 100);
        if (!is_ok || drift.GetNumberOfElectronEndpoints() == 0)
            return;
        int status = 0;
        double end_x_cm = 0., end_y_cm = 0., end_z_cm = 0., end_t = 0.;
        drift.GetElectronEndpoint(0, x_cm, y_cm, z_cm, arrival, end_x_cm, end_y_cm, end_z_cm, end_t, status);
        vec_drift_status.back() = status;
        const double end_x = cm_to_mm(end_x_cm);
        const double end_y = cm_to_mm(end_y_cm);
        const double end_z = cm_to_mm(end_z_cm);
        if (status != -1 || std::abs(end_z - kZBottom) > 1.e-3)
            return;
        ++n_drift_ok;

        const int x_strip = static_cast<int>(std::floor(end_x / pitch));
        const int y_strip = static_cast<int>(std::floor(end_y / pitch));
        if (x_strip < 0 || x_strip >= kNStrips || y_strip < 0 || y_strip >= kNStrips)
            return;
        ++n_readout_ok;
        vec_xe.push_back(end_x);
        vec_ye.push_back(end_y);
        vec_ze.push_back(end_z);
        vec_te.push_back(end_t);
        vec_end_strip_x.push_back(x_strip);
        vec_end_strip_y.push_back(y_strip);
        vec_primary_index.push_back(static_cast<int>(vec_source_entry.size() - 1));

        const auto hit = lookup_region(kSourceGrid, end_x, end_y, pitch);
        if (!hit.region.is_valid()) {
            ++n_lib_oob;
            return;
        }
        if (!sample.draw_sample(hit.region, rng)) {
            ++n_empty_reg;
            return;
        }
        const auto [begin, alpha] = calc_delay(end_t, dt);
        if (begin < 0 || begin >= n_time)
            return;

        for_each_strip(hit.phase, x_strip, y_strip, [&](int i_dir, int i_strip, int i_chan) {
            if (i_strip < 0 || i_strip >= kNStrips)
                return;
            electronics.add_shifted(mat_raw[i_dir][i_strip], sample.mat_raw[i_chan], begin, alpha);
        });

        ++n_sampled;
        if (sample.ne == 0)
            ++n_ne_zero;
        vec_aval_ne.back() = sample.ne;
        vec_source_entry.back() = sample.source_entry;
        for (size_t i_tier = 0; i_tier < vec_tier_lower.size(); ++i_tier) {
            if (z_mm >= vec_tier_lower[i_tier] &&
                (z_mm < vec_tier_upper[i_tier] ||
                 (i_tier + 1 == vec_tier_lower.size() && z_mm <= vec_tier_upper[i_tier]))) {
                vec_tier_ne[i_tier] += sample.ne;
                break;
            }
        }
    };

    const double half_span = 0.5 * cfg.simulation.uniform_pitch_span * pitch; // mm
    const auto is_outside = [&](double x, double y) {
        return x < 0. || x >= kNStrips * pitch || y < 0. || y >= kNStrips * pitch;
    };
    for (unsigned int i_evt = 0; i_evt < cfg.simulation.n_events; ++i_evt) {
        event = static_cast<int>(i_evt + cfg.simulation.run_id * cfg.simulation.n_events);
        if (i_evt % 100 == 0)
            std::cout << "Event: " << i_evt << "/" << cfg.simulation.n_events << '\n';
        sensor.ClearSignal();
        for (auto* vec : {&vec_x0, &vec_y0, &vec_z0, &vec_t0, &vec_e0, &vec_xe, &vec_ye, &vec_ze, &vec_te})
            vec->clear();
        for (auto* vec : {&vec_init_strip_x, &vec_init_strip_y, &vec_end_strip_x, &vec_end_strip_y,
                          &vec_aval_ne, &vec_drift_status, &vec_types, &vec_strip_ids, &vec_primary_index})
            vec->clear();
        vec_source_entry.clear();
        vec_waveforms.clear();
        vec_adc_waveforms.clear();
        std::fill(vec_tier_ne.begin(), vec_tier_ne.end(), 0);
        for (int i_dir = 0; i_dir < 2; ++i_dir)
            for (int i_strip = 0; i_strip < kNStrips; ++i_strip)
                mat_raw[i_dir][i_strip].assign(n_time, 0.);

        mid_x = readout_center;
        mid_y = readout_center;
        if (cfg.simulation.mode == "uniform") {
            mid_x += rng.Uniform(-half_span, half_span);
            mid_y += rng.Uniform(-half_span, half_span);
        }
        top_x = mid_x + kx * (gap - z_mid);
        top_y = mid_y + ky * (gap - z_mid);
        if (is_outside(top_x, top_y) ||
            is_outside(mid_x + kx * (kZBottom - z_mid), mid_y + ky * (kZBottom - z_mid)))
            throw std::runtime_error("Configured track crosses outside readout at event " + std::to_string(event));
        bx = top_x - kx * gap;
        by = top_y - ky * gap;

        // 沿同一直线找到顶部边界下的第一个气体点，真值起点仍取 z = gap。
        double offset = 1.e-4; // mm
        double start_z = gap - offset;
        double start_x = mid_x + kx * (start_z - z_mid);
        double start_y = mid_y + ky * (start_z - z_mid);
        while (sensor.GetMedium(mm_to_cm(start_x), mm_to_cm(start_y), mm_to_cm(start_z)) != &gas && offset < 0.1) {
            offset += 1.e-4;
            start_z = gap - offset;
            start_x = mid_x + kx * (start_z - z_mid);
            start_y = mid_y + ky * (start_z - z_mid);
        }
        if (sensor.GetMedium(mm_to_cm(start_x), mm_to_cm(start_y), mm_to_cm(start_z)) != &gas)
            throw std::runtime_error("Cannot find gas below track start at event " + std::to_string(event));

        track.NewTrack(mm_to_cm(start_x), mm_to_cm(start_y), mm_to_cm(start_z), 0.0, dx, dy, track_dz);
        double xc_cm = 0., yc_cm = 0., zc_cm = 0., tc = 0., ec = 0., extra = 0.;
        int n_e = 0;
        while (track.GetCluster(xc_cm, yc_cm, zc_cm, tc, n_e, ec, extra)) {
            for (int i_elec = 0; i_elec < n_e; ++i_elec) {
                double x_cm = 0., y_cm = 0., z_cm = 0., t = 0., e = 0., dxe = 0., dye = 0., dze = 0.;
                if (!track.GetElectron(i_elec, x_cm, y_cm, z_cm, t, e, dxe, dye, dze))
                    throw std::runtime_error("Cannot read Heed electron");
                sample_electron(x_cm, y_cm, z_cm, t, e);
            }
        }

        const auto is_nonzero = [](double val) { return val != 0.; };
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            for (int i_strip = 0; i_strip < kNStrips; ++i_strip) {
                const auto& vec_sig = mat_raw[i_dir][i_strip];
                if (!std::any_of(vec_sig.begin(), vec_sig.end(), is_nonzero))
                    continue;
                vec_types.push_back(i_dir);
                vec_strip_ids.push_back(i_strip);
                auto vec_adc = electronics.sample_adc(vec_sig);
                vec_waveforms.insert(vec_waveforms.end(), vec_sig.begin(), vec_sig.end());
                vec_adc_waveforms.insert(vec_adc_waveforms.end(), vec_adc.begin(), vec_adc.end());
            }
        }
        t_endpoint.Fill();
        t_init.Fill();
        t_wave.Fill();
    }

    // ===== 5. 保存事例树与内嵌 JSON 元数据 =====
    if (!file_out.cd())
        throw std::runtime_error("Cannot select output");
    if (t_wave.Write() <= 0 || t_endpoint.Write() <= 0 || t_init.Write() <= 0)
        throw std::runtime_error("Cannot write track trees");

    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    write_root_metadata(file_out, {
        {"program", "track"},
        {"output_file", output_file},
        {"config", sim_config_to_json(cfg)},
        {"runtime", {
            {"particle", "150 GeV muon"},
            {"drift_seed", drift_seed},
            {"sample_library", library_file},
            {"library_source_dir", sample.source_dir},
            {"library_field_file", sample.field_file},
            {"n_strips", kNStrips},
            {"n_time", n_time},
            {"dt", dt},
            {"n_adc", electronics.vec_adc_t.size()},
            {"adc_step", electronics.adc_step},
            {"tierLower_mm", vec_tier_lower},
            {"tierUpper_mm", vec_tier_upper},
            {"tierCenter_mm", vec_tier_center},
            {"units", {{"length", "mm"}, {"time", "ns"}, {"energy", "eV"}, {"raw", "fC/ns"}, {"adc", "fC"}}}
        }},
        {"summary", {
            {"primary_electrons", n_primary},
            {"drift_success", n_drift_ok},
            {"readout_in_range", n_readout_ok},
            {"library_out_of_range", n_lib_oob},
            {"empty_library_region", n_empty_reg},
            {"sampled_electrons", n_sampled},
            {"ne_zero_electrons", n_ne_zero},
            {"elapsed_seconds", elapsed}
        }}
    });

    for (auto* t_ptr : {&t_wave, &t_endpoint, &t_init})
        t_ptr->SetDirectory(nullptr);
    file_out.Close();
    if (file_out.TestBit(TFile::kWriteError))
        throw std::runtime_error("ROOT write failure");
    std::filesystem::rename(partial_file, output_file);

    std::cout << "Sample-library acceptance: " << n_sampled << " / " << n_primary
              << " (ne=0: " << n_ne_zero << ")\n"
              << "Elapsed: " << elapsed << " s\n"
              << "Done! Output written to " << output_file << '\n';
    return 0;
} catch (const std::exception& error) {
    std::cerr << "Error: " << error.what() << '\n';
    return 1;
}
