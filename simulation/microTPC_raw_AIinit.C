// DLC560 单电子雪崩原始感应电流模拟（0.5 ns 全 bin 保存，float32 存储，不做整形卷积）。
// 输出 tree（原始波形与 ne/ni）、tree2（逐电子起点与离子终止时间）、tree3（发射条件）及 JSON 元数据。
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

#include "Config.h"

namespace {

struct RunConfig {
    int runId = 0;
    int nEvents = 100;
    std::string detectorDir = "microTPC5mmsmall_dlc";
    std::string gasFile = "ar_45_cf4_40_co2_15100-100000.gas";
    std::string fieldFile = "dlc560.txt";
    std::string ionMobilityFile = "IonMobility_Ar+_Ar.txt";
    std::string outputFile;
    bool fixedPosition = false;
    double x0Mm = 0.60;
    double y0Mm = 0.60;
};

void PrintUsage(const char* program) {
    std::cout << "Usage: " << program << " [options]\n"
              << "  --run-id N | --events N | --detector-dir PATH | --gas-file NAME\n"
              << "  --field-file NAME | --ion-mobility PATH | --fixed-position-mm X Y | --output PATH\n";
}

RunConfig ParseArgs(int argc, char* argv[]) {
    RunConfig cfg;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--fixed-position-mm" && i + 2 < argc) {
            cfg.x0Mm = std::stod(argv[++i]);
            cfg.y0Mm = std::stod(argv[++i]);
            cfg.fixedPosition = true;
        } else if (i + 1 < argc) {
            const std::string val = argv[++i];
            if (arg == "--run-id") cfg.runId = std::stoi(val);
            else if (arg == "--events") cfg.nEvents = std::stoi(val);
            else if (arg == "--detector-dir") cfg.detectorDir = val;
            else if (arg == "--gas-file") cfg.gasFile = val;
            else if (arg == "--field-file") cfg.fieldFile = val;
            else if (arg == "--ion-mobility") cfg.ionMobilityFile = val;
            else if (arg == "--output") cfg.outputFile = val;
            else throw std::invalid_argument("Unknown option: " + arg);
        } else {
            throw std::invalid_argument("Missing value for: " + arg);
        }
    }
    if (cfg.runId < 0 || cfg.nEvents <= 0 || !std::isfinite(cfg.x0Mm) || !std::isfinite(cfg.y0Mm))
        throw std::invalid_argument("Invalid numeric argument");
    if (cfg.outputFile.empty())
        cfg.outputFile = "../data/sim/shards/avalanche" + std::to_string(cfg.runId) + ".root";
    return cfg;
}

} // namespace

int main(int argc, char* argv[]) try {
    if (argc == 2 && std::string(argv[1]) == "--help") {
        PrintUsage(argv[0]);
        return 0;
    }
    const RunConfig config = ParseArgs(argc, argv);

    // ===== 1. 加载气体、电场和 8 路 X/Y 权重场 =====
    const std::string gasPath = config.detectorDir + "/" + config.gasFile;
    const std::string fieldPath = config.detectorDir + "/" + config.fieldFile;
    const int firstEvent = config.runId * config.nEvents;

    Garfield::MediumMagboltz gas;
    if (!gas.LoadGasFile(gasPath) || !gas.LoadIonMobility(config.ionMobilityFile))
        throw std::runtime_error("Cannot load gas or ion mobility file");
    gas.EnablePenningTransfer(0.20, 0.0, "ar");
    gas.SetMaxElectronEnergy(200.0);

    Garfield::ComponentComsol fm;
    if (!fm.Initialise(config.detectorDir + "/mesh.mphtxt",
                       config.detectorDir + "/mplist.txt",
                       fieldPath, "mm"))
        throw std::runtime_error("Cannot load COMSOL mesh or field map");
    fm.EnablePeriodicityX();
    fm.EnablePeriodicityY();

    constexpr int nChannels = 8;
    const std::array<const char*, nChannels> weightFiles = {
        "xlabel.txt", "xlabel1.txt", "xlabel2.txt", "xlabel-1.txt",
        "xlabel-2.txt", "ylabel.txt", "ylabel1.txt", "ylabel-1.txt"};
    const std::array<const char*, nChannels> electrodeLabels = {
        "xlabel", "xlabeltest1", "xlabeltest2", "xlabeltest-1",
        "xlabeltest-2", "ylabel", "ylabeltest1", "ylabeltest-1"};
    const std::array<const char*, nChannels> branchNames = {
        "sigzero", "sigxtest1", "sigxtest2", "sigxtestminus1",
        "sigxtestminus2", "sigy", "sigytest1", "sigytestminus1"};

    for (int c = 0; c < nChannels; ++c) {
        if (!fm.SetWeightingPotential(config.detectorDir + "/" + weightFiles[c], electrodeLabels[c]))
            throw std::runtime_error(std::string("Cannot load weighting potential ") + weightFiles[c]);
    }
    fm.SetGas(&gas);

    // ===== 2. 配置 Sensor（0.5 ns 全 bin 原始信号，不做整形）和雪崩输运 =====
    constexpr double pitch = 0.04; // cm
    constexpr double tmin = 0.0;   // ns
    constexpr double tmax = 700.0; // ns
    constexpr int nTimeBins = 1400;
    constexpr double tstep = (tmax - tmin) / nTimeBins; // 0.5 ns

    Garfield::Sensor sensor(&fm);
    sensor.SetArea(0.0, 0.0, -0.003, 3.0 * pitch, 3.0 * pitch, 0.501);
    for (int c = 0; c < nChannels; ++c)
        sensor.AddElectrode(&fm, electrodeLabels[c]);
    sensor.SetTimeWindow(tmin, tstep, nTimeBins);

    Garfield::AvalancheMicroscopic aval(&sensor);
    Garfield::AvalancheMC drift(&sensor);
    drift.SetTimeWindow(0.0, 1400.0);
    drift.SetDistanceSteps(1.e-3); // cm

    // ===== 3. 定义输出 ROOT 文件和三棵树 =====
    const std::filesystem::path outPath(config.outputFile);
    if (outPath.has_parent_path())
        std::filesystem::create_directories(outPath.parent_path());
    TFile output(config.outputFile.c_str(), "CREATE");
    if (output.IsZombie())
        throw std::runtime_error("Cannot create " + config.outputFile);

    TTree tree1("tree", "Raw 0.5 ns induced current waveforms (float32, no shaper)");
    TTree tree2("tree2", "Avalanche electron start and ion end time; position cm, time ns, energy eV");
    TTree tree3("tree3", "Single electron launch; position cm, time ns, energy eV");

    int event = firstEvent, ne = 0, ni = 0;
    std::vector<float> t(nTimeBins);
    for (int bin = 0; bin < nTimeBins; ++bin)
        t[bin] = static_cast<float>(tmin + bin * tstep);

    std::array<std::vector<float>, nChannels> signals;
    for (auto& waveform : signals)
        waveform.resize(nTimeBins);

    tree1.Branch("event", &event, "event/I");
    tree1.Branch("ne", &ne, "ne/I");
    tree1.Branch("ni", &ni, "ni/I");
    tree1.Branch("t", &t);
    for (int c = 0; c < nChannels; ++c)
        tree1.Branch(branchNames[c], &signals[c]);

    float ex1 = 0.f, ey1 = 0.f, ez1 = 0.f, et1 = 0.f, ee1 = 0.f, it2 = 0.f;
    tree2.Branch("event", &event, "event/I");
    tree2.Branch("ex1", &ex1, "ex1/F");
    tree2.Branch("ey1", &ey1, "ey1/F");
    tree2.Branch("ez1", &ez1, "ez1/F");
    tree2.Branch("et1", &et1, "et1/F");
    tree2.Branch("ee1", &ee1, "ee1/F");
    tree2.Branch("it2", &it2, "it2/F");

    constexpr double xmin = 0.056, xmax = 0.064; // cm (0.56 - 0.64 mm)
    constexpr double ymin = 0.040, ymax = 0.080; // cm (0.40 - 0.80 mm)
    double x0 = 0.0, y0 = 0.0, z0 = 0.01, t0 = 0.0, e0 = 0.1; // cm, ns, eV
    tree3.Branch("event", &event, "event/I");
    tree3.Branch("x0", &x0, "x0/D");
    tree3.Branch("y0", &y0, "y0/D");
    tree3.Branch("z0", &z0, "z0/D");
    tree3.Branch("t0", &t0, "t0/D");
    tree3.Branch("e0", &e0, "e0/D");

    // ===== 4. 逐事例运行微观雪崩和离子漂移 =====
    int nNeZero = 0;
    const auto start = std::chrono::steady_clock::now();
    for (int i = 0; i < config.nEvents; ++i) {
        event = firstEvent + i;
        ne = 0;
        ni = 0;
        if (config.fixedPosition) {
            x0 = config.x0Mm / 10.0;
            y0 = config.y0Mm / 10.0;
        } else {
            x0 = xmin + (xmax - xmin) * Garfield::RndmUniform();
            y0 = ymin + (ymax - ymin) * Garfield::RndmUniform();
        }

        sensor.ClearSignal();
        sensor.NewSignal();
        aval.AvalancheElectron(x0, y0, z0, t0, e0, 0.0, 0.0, 0.0);

        const std::size_t np = aval.GetNumberOfElectronEndpoints();
        for (std::size_t j = 0; j < np; ++j) {
            double xe1, ye1, ze1, te1, e1, xe2, ye2, ze2, te2, e2;
            int status = 0;
            aval.GetElectronEndpoint(j, xe1, ye1, ze1, te1, e1,
                                     xe2, ye2, ze2, te2, e2, status);
            ex1 = static_cast<float>(xe1);
            ey1 = static_cast<float>(ye1);
            ez1 = static_cast<float>(ze1);
            et1 = static_cast<float>(te1);
            ee1 = static_cast<float>(e1);

            drift.DriftIon(xe1, ye1, ze1, te1);
            it2 = std::numeric_limits<float>::quiet_NaN();
            if (drift.GetNumberOfIonEndpoints() > 0) {
                double xi1, yi1, zi1, ti1, xi2, yi2, zi2, ti2;
                drift.GetIonEndpoint(0, xi1, yi1, zi1, ti1, xi2, yi2, zi2, ti2, status);
                it2 = static_cast<float>(ti2);
            }
            tree2.Fill();
        }

        aval.GetAvalancheSize(ne, ni);
        if (ne == 0)
            ++nNeZero;
        for (int c = 0; c < nChannels; ++c) {
            for (int bin = 0; bin < nTimeBins; ++bin)
                signals[c][bin] = static_cast<float>(sensor.GetSignal(electrodeLabels[c], bin));
        }

        tree1.Fill();
        tree3.Fill();
        if ((i + 1) % 10 == 0 || i + 1 == config.nEvents) {
            std::cout << "Completed " << (i + 1) << "/" << config.nEvents
                      << " (event=" << event << ", ne=" << ne << ", ni=" << ni << ")\n";
        }
    }

    // ===== 5. 写入数据树与内嵌 JSON 元数据 =====
    tree1.Write();
    tree2.Write();
    tree3.Write();
    TNamed("field_file", fieldPath.c_str()).Write(); // 供 buildSampleLibrary_AIinit 校验场图
    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    WriteRootMetadata(output, {
        {"program", "microTPC_raw_AIinit"},
        {"outputFile", config.outputFile},
        {"config", {
            {"runId", config.runId},
            {"nEvents", config.nEvents},
            {"detectorDir", config.detectorDir},
            {"gasFile", config.gasFile},
            {"fieldFile", config.fieldFile},
            {"ionMobilityFile", config.ionMobilityFile},
            {"launchXY", config.fixedPosition ? "fixed" : "uniform"},
            {"fixedX0_mm", config.x0Mm},
            {"fixedY0_mm", config.y0Mm}
        }},
        {"runtime", {
            {"launchBox_cm", {{"xmin", xmin}, {"xmax", xmax}, {"ymin", ymin}, {"ymax", ymax}, {"z0", z0}}},
            {"timeWindow_ns", {{"tmin", tmin}, {"tmax", tmax}, {"tstep", tstep}, {"nTimeBins", nTimeBins}}},
            {"units", {{"length", "cm"}, {"time", "ns"}, {"energy", "eV"}, {"raw", "fC/ns"}}}
        }},
        {"summary", {
            {"events", config.nEvents},
            {"neZeroEvents", nNeZero},
            {"elapsedSeconds", elapsed}
        }}
    });
    if (output.TestBit(TFile::kWriteError))
        throw std::runtime_error("ROOT output write failed");
    output.Close();

    std::cout << "Finished! Output written to " << config.outputFile << '\n';
    return 0;
} catch (const std::exception& error) {
    std::cerr << "Error: " << error.what() << '\n';
    PrintUsage(argv[0]);
    return 1;
}
