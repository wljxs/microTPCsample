// DLC560 单电子雪崩原始感应电流模拟（0.5 ns 全 bin 保存，float32 存储，不做整形卷积）。
// 输出 t_wave（原始波形与 ne/ni）、t_avalanche（逐电子起点与离子终止时间）、t_init（发射条件）及 JSON 元数据。
// 默认单位：长度 mm、时间 ns、能量 eV、原始电流 fC/ns；调用 Garfield++ 时统一用 mm_to_cm / cm_to_mm 换算。
#include "macro/avalanche_library_AIinit.C"
#include "sim_config.h"

#include <Garfield/AvalancheMC.hh>
#include <Garfield/AvalancheMicroscopic.hh>
#include <Garfield/ComponentComsol.hh>
#include <Garfield/MediumMagboltz.hh>
#include <Garfield/Random.hh>
#include <Garfield/Sensor.hh>

#include <TFile.h>
#include <TNamed.h>
#include <TTree.h>

#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct RunConfig {
    int run_id = 0;
    int n_events = 100;
    std::string detector_dir = "microTPC5mmsmall_dlc";
    std::string gas_file = "ar_45_cf4_40_co2_15100-100000.gas";
    std::string field_file = "dlc560.txt";
    std::string ion_mobility_file = "IonMobility_Ar+_Ar.txt";
    std::string output_file;
    bool is_fixed_position = false;
    double x0 = 0.60; // mm
    double y0 = 0.60; // mm
};

void print_usage(const char* program) {
    std::cout << "Usage: " << program << " [options]\n"
              << "  --run-id N | --events N | --detector-dir PATH | --gas-file NAME\n"
              << "  --field-file NAME | --ion-mobility PATH | --fixed-position-mm X Y | --output PATH\n";
}

RunConfig parse_args(int argc, char* argv[]) {
    RunConfig cfg;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--fixed-position-mm" && i + 2 < argc) {
            cfg.x0 = std::stod(argv[++i]);
            cfg.y0 = std::stod(argv[++i]);
            cfg.is_fixed_position = true;
        } else if (i + 1 < argc) {
            const std::string val = argv[++i];
            if (arg == "--run-id") cfg.run_id = std::stoi(val);
            else if (arg == "--events") cfg.n_events = std::stoi(val);
            else if (arg == "--detector-dir") cfg.detector_dir = val;
            else if (arg == "--gas-file") cfg.gas_file = val;
            else if (arg == "--field-file") cfg.field_file = val;
            else if (arg == "--ion-mobility") cfg.ion_mobility_file = val;
            else if (arg == "--output") cfg.output_file = val;
            else throw std::invalid_argument("Unknown option: " + arg);
        } else {
            throw std::invalid_argument("Missing value for: " + arg);
        }
    }
    if (cfg.run_id < 0 || cfg.n_events <= 0 || !std::isfinite(cfg.x0) || !std::isfinite(cfg.y0))
        throw std::invalid_argument("Invalid numeric argument");
    if (cfg.output_file.empty())
        cfg.output_file = "../data/sim/shards/avalanche" + std::to_string(cfg.run_id) + ".root";
    return cfg;
}

}  // namespace

int main(int argc, char* argv[]) try {
    using namespace sim_config;
    using namespace avalanche_library;

    if (argc == 2 && std::string(argv[1]) == "--help") {
        print_usage(argv[0]);
        return 0;
    }
    const RunConfig cfg = parse_args(argc, argv);

    // ===== 1. 加载气体、电场和 8 路 X/Y 权重场 =====
    const std::string gas_path = cfg.detector_dir + "/" + cfg.gas_file;
    const std::string field_path = cfg.detector_dir + "/" + cfg.field_file;
    const int first_event = cfg.run_id * cfg.n_events;

    Garfield::MediumMagboltz gas;
    if (!gas.LoadGasFile(gas_path) || !gas.LoadIonMobility(cfg.ion_mobility_file))
        throw std::runtime_error("Cannot load gas or ion mobility file");
    gas.EnablePenningTransfer(0.20, 0.0, "ar");
    gas.SetMaxElectronEnergy(200.0);

    Garfield::ComponentComsol field;
    if (!field.Initialise(cfg.detector_dir + "/mesh.mphtxt",
                          cfg.detector_dir + "/mplist.txt",
                          field_path, "mm"))
        throw std::runtime_error("Cannot load COMSOL mesh or field map");
    field.EnablePeriodicityX();
    field.EnablePeriodicityY();

    // 顺序与 avalanche_library::kSignalNames 保持 1 对 1 一致（0..1 X 跨条，2..4 X 中心，5..7 Y 三路）。
    const std::array<const char*, kNChannels> kWeightFiles = {
        "xlabel-1.txt", "xlabel1.txt", "xlabel-2.txt", "xlabel.txt",
        "xlabel2.txt",  "ylabel-1.txt", "ylabel.txt",  "ylabel1.txt"};
    const std::array<const char*, kNChannels> kElectrodeLabels = {
        "xlabeltest-1", "xlabeltest1", "xlabeltest-2", "xlabel",
        "xlabeltest2",  "ylabeltest-1", "ylabel",      "ylabeltest1"};

    for (int i_chan = 0; i_chan < kNChannels; ++i_chan) {
        if (!field.SetWeightingPotential(cfg.detector_dir + "/" + kWeightFiles[i_chan], kElectrodeLabels[i_chan]))
            throw std::runtime_error(std::string("Cannot load weighting potential ") + kWeightFiles[i_chan]);
    }
    field.SetGas(&gas);

    // ===== 2. 配置 Sensor（0.5 ns 全 bin 原始信号，不做整形）和雪崩输运 =====
    constexpr double kPitch = 0.4;       // mm
    constexpr double kTMin = 0.0;        // ns
    constexpr double kTMax = 700.0;      // ns
    constexpr int kNTimeBins = 1400;
    constexpr double kTStep = (kTMax - kTMin) / kNTimeBins; // 0.5 ns

    Garfield::Sensor sensor(&field);
    sensor.SetArea(0.0, 0.0, mm_to_cm(-0.03),
                   mm_to_cm(3.0 * kPitch), mm_to_cm(3.0 * kPitch), mm_to_cm(5.01));
    for (int i_chan = 0; i_chan < kNChannels; ++i_chan)
        sensor.AddElectrode(&field, kElectrodeLabels[i_chan]);
    sensor.SetTimeWindow(kTMin, kTStep, kNTimeBins);

    Garfield::AvalancheMicroscopic aval(&sensor);
    Garfield::AvalancheMC drift(&sensor);
    drift.SetTimeWindow(0.0, 1400.0);
    drift.SetDistanceSteps(mm_to_cm(0.01)); // 0.01 mm = 1e-3 cm

    // ===== 3. 定义输出 ROOT 文件和三棵树（长度统一 mm） =====
    const std::filesystem::path out_path(cfg.output_file);
    if (out_path.has_parent_path())
        std::filesystem::create_directories(out_path.parent_path());
    TFile file_out(cfg.output_file.c_str(), "CREATE");
    if (file_out.IsZombie())
        throw std::runtime_error("Cannot create " + cfg.output_file);

    TTree t_wave("t_wave", "Raw 0.5 ns induced current waveforms (float32, fC/ns, no shaper)");
    TTree t_avalanche("t_avalanche", "Avalanche electron start and ion end time; mm, ns, eV");
    TTree t_init("t_init", "Single electron launch; mm, ns, eV");

    int event = first_event, ne = 0, ni = 0;
    std::vector<float> vec_t(kNTimeBins);
    for (int i_t = 0; i_t < kNTimeBins; ++i_t)
        vec_t[i_t] = static_cast<float>(kTMin + i_t * kTStep);

    std::array<std::vector<float>, kNChannels> mat_signals;
    for (auto& vec_wf : mat_signals)
        vec_wf.resize(kNTimeBins);

    t_wave.Branch("event", &event, "event/I");
    t_wave.Branch("ne", &ne, "ne/I");
    t_wave.Branch("ni", &ni, "ni/I");
    t_wave.Branch("vec_t", &vec_t);
    for (int i_chan = 0; i_chan < kNChannels; ++i_chan)
        t_wave.Branch(kSignalNames[i_chan], &mat_signals[i_chan]);

    float ex1 = 0.f, ey1 = 0.f, ez1 = 0.f, et1 = 0.f, ee1 = 0.f, it2 = 0.f;
    t_avalanche.Branch("event", &event, "event/I");
    t_avalanche.Branch("ex1", &ex1, "ex1/F");
    t_avalanche.Branch("ey1", &ey1, "ey1/F");
    t_avalanche.Branch("ez1", &ez1, "ez1/F");
    t_avalanche.Branch("et1", &et1, "et1/F");
    t_avalanche.Branch("ee1", &ee1, "ee1/F");
    t_avalanche.Branch("it2", &it2, "it2/F");

    double x0 = 0.0, y0 = 0.0, z0 = kZTarget, t0 = 0.0, e0 = 0.1; // mm, ns, eV
    t_init.Branch("event", &event, "event/I");
    t_init.Branch("x0", &x0, "x0/D");
    t_init.Branch("y0", &y0, "y0/D");
    t_init.Branch("z0", &z0, "z0/D");
    t_init.Branch("t0", &t0, "t0/D");
    t_init.Branch("e0", &e0, "e0/D");

    // ===== 4. 逐事例运行微观雪崩和离子漂移 =====
    int n_ne_zero = 0;
    const auto t_start = std::chrono::steady_clock::now();
    for (int i_evt = 0; i_evt < cfg.n_events; ++i_evt) {
        event = first_event + i_evt;
        ne = 0;
        ni = 0;
        if (cfg.is_fixed_position) {
            x0 = cfg.x0;
            y0 = cfg.y0;
        } else {
            x0 = kSourceGrid.x_min + (kSourceGrid.x_max - kSourceGrid.x_min) * Garfield::RndmUniform();
            y0 = kSourceGrid.y_min + (kSourceGrid.y_max - kSourceGrid.y_min) * Garfield::RndmUniform();
        }

        sensor.ClearSignal();
        sensor.NewSignal();
        aval.AvalancheElectron(mm_to_cm(x0), mm_to_cm(y0), mm_to_cm(z0), t0, e0, 0.0, 0.0, 0.0);

        const std::size_t n_endpoints = aval.GetNumberOfElectronEndpoints();
        for (std::size_t i_ep = 0; i_ep < n_endpoints; ++i_ep) {
            double xe1_cm = 0., ye1_cm = 0., ze1_cm = 0., te1 = 0., e1 = 0.;
            double xe2_cm = 0., ye2_cm = 0., ze2_cm = 0., te2 = 0., e2 = 0.;
            int status = 0;
            aval.GetElectronEndpoint(i_ep, xe1_cm, ye1_cm, ze1_cm, te1, e1,
                                     xe2_cm, ye2_cm, ze2_cm, te2, e2, status);
            ex1 = static_cast<float>(cm_to_mm(xe1_cm));
            ey1 = static_cast<float>(cm_to_mm(ye1_cm));
            ez1 = static_cast<float>(cm_to_mm(ze1_cm));
            et1 = static_cast<float>(te1);
            ee1 = static_cast<float>(e1);

            drift.DriftIon(xe1_cm, ye1_cm, ze1_cm, te1);
            it2 = std::numeric_limits<float>::quiet_NaN();
            if (drift.GetNumberOfIonEndpoints() > 0) {
                double xi1_cm = 0., yi1_cm = 0., zi1_cm = 0., ti1 = 0.;
                double xi2_cm = 0., yi2_cm = 0., zi2_cm = 0., ti2 = 0.;
                drift.GetIonEndpoint(0, xi1_cm, yi1_cm, zi1_cm, ti1,
                                     xi2_cm, yi2_cm, zi2_cm, ti2, status);
                it2 = static_cast<float>(ti2);
            }
            t_avalanche.Fill();
        }

        aval.GetAvalancheSize(ne, ni);
        if (ne == 0)
            ++n_ne_zero;
        for (int i_chan = 0; i_chan < kNChannels; ++i_chan) {
            for (int i_t = 0; i_t < kNTimeBins; ++i_t)
                mat_signals[i_chan][i_t] = static_cast<float>(sensor.GetSignal(kElectrodeLabels[i_chan], i_t));
        }

        t_wave.Fill();
        t_init.Fill();
        if ((i_evt + 1) % 10 == 0 || i_evt + 1 == cfg.n_events) {
            std::cout << "Completed " << (i_evt + 1) << "/" << cfg.n_events
                      << " (event=" << event << ", ne=" << ne << ", ni=" << ni << ")\n";
        }
    }

    // ===== 5. 写入数据树与内嵌 JSON 元数据 =====
    t_wave.Write();
    t_avalanche.Write();
    t_init.Write();
    TNamed("field_file", field_path.c_str()).Write();
    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    write_root_metadata(file_out, {
        {"program", "microtpc_raw_AIinit"},
        {"output_file", cfg.output_file},
        {"config", {
            {"run_id", cfg.run_id},
            {"n_events", cfg.n_events},
            {"detector_dir", cfg.detector_dir},
            {"gas_file", cfg.gas_file},
            {"field_file", cfg.field_file},
            {"ion_mobility_file", cfg.ion_mobility_file},
            {"launch_xy", cfg.is_fixed_position ? "fixed" : "uniform"},
            {"fixed_x0", cfg.x0},
            {"fixed_y0", cfg.y0}
        }},
        {"runtime", {
            {"launch_box", {{"x_min", kSourceGrid.x_min}, {"x_max", kSourceGrid.x_max},
                            {"y_min", kSourceGrid.y_min}, {"y_max", kSourceGrid.y_max}, {"z0", z0}}},
            {"time_window", {{"t_min", kTMin}, {"t_max", kTMax}, {"t_step", kTStep}, {"n_time_bins", kNTimeBins}}},
            {"units", {{"length", "mm"}, {"time", "ns"}, {"energy", "eV"}, {"raw", "fC/ns"}}}
        }},
        {"summary", {
            {"events", cfg.n_events},
            {"ne_zero_events", n_ne_zero},
            {"elapsed_seconds", elapsed}
        }}
    });
    if (file_out.TestBit(TFile::kWriteError))
        throw std::runtime_error("ROOT output write failed");
    file_out.Close();

    std::cout << "Finished! Output written to " << cfg.output_file << '\n';
    return 0;
} catch (const std::exception& error) {
    std::cerr << "Error: " << error.what() << '\n';
    print_usage(argv[0]);
    return 1;
}
