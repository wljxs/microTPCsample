// 基于抽样库的单电子分层原始电流与电子学成形模拟。
// 波形条编号相对漂移落点（0..2，1 为中心条），位置树使用 mm。
#include "macro/RawSample_AIinit.C"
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
#include <stdexcept>
#include <string>
#include <vector>
#include <spawn.h>
#include <sys/wait.h>

#include "Garfield/AvalancheMC.hh"
#include "Garfield/ComponentComsol.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "Config.h"

using namespace Garfield;
extern char** environ;

int main(int argc, char* argv[]) try {
    bool zUniform = false;
    std::vector<char*> posArgs;
    posArgs.push_back(argv[0]);
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--z-uniform")
            zUniform = true;
        else
            posArgs.push_back(argv[i]);
    }
    const int posArgc = static_cast<int>(posArgs.size());
    if (posArgc < 3 || posArgc > 5 || !std::filesystem::is_regular_file(posArgs[1])) {
        std::cerr << "Usage: template [--z-uniform] config.jsonc reference-events.root [layer-index [y0-bin]]\n";
        return 1;
    }

    // ===== 1. 读取径迹结果里的层深和模板配置 =====
    Config config = ReadConfig(posArgs[1]);
    constexpr double cmToMm = 10.;
    constexpr double zBottom = 0.01; // cm
    constexpr int physicalStrips = 20, outputStrips = 3, centerStrip = 1;
    const double pitch = config.simulation.pitch;
    const double gap = config.simulation.gap;
    const double dt = config.simulation.sampleInterval;
    if (config.simulation.nEvents == 0 || pitch <= 0. || gap <= zBottom ||
        !std::isfinite(dt) || dt <= 0. || !std::isfinite(config.totalTime) || config.totalTime <= 0.)
        throw std::runtime_error("Invalid template configuration");

    const std::string libraryFile = AvalancheLibrary::sampleLibraryPath(config.simulation.fieldFile);
    AvalancheLibrary::RawSample sample(libraryFile, config.simulation.fieldFile);
    if (std::abs(dt - sample.dt) > 1.e-9 * sample.dt ||
        std::abs(config.totalTime - sample.nTime * sample.dt) > 1.e-9 * sample.dt)
        throw std::runtime_error("Configured sampleInterval or totalTime does not match sample library");

    constexpr int injectionYBins = 10;
    const bool splitY0 = posArgc == 5;
    int injectionYBin = 0;
    double injectionYLow = -.5, injectionYHigh = .5; // 相对 1 mm 发射中心，以 pitch 为单位
    if (splitY0) {
        size_t parsed = 0;
        injectionYBin = std::stoi(posArgs[4], &parsed);
        if (posArgs[4][parsed] != '\0' || injectionYBin < 0 || injectionYBin >= injectionYBins ||
            config.simulation.runid != 0)
            throw std::runtime_error("Invalid y0 bin or nonzero runid in the target-count mode");
        injectionYLow += static_cast<double>(injectionYBin) / injectionYBins;
        injectionYHigh = -.5 + static_cast<double>(injectionYBin + 1) / injectionYBins;
        config.outputDir += "/y0_bin" + std::to_string(injectionYBin);
    }

    const std::string referenceFile = posArgs[2];
    std::vector<double> tierLower, tierUpper, tierCenter; // mm，和径迹 ROOT 一致
    {
        TFile reference(referenceFile.c_str(), "READ");
        if (reference.IsZombie())
            throw std::runtime_error("Cannot open reference file " + referenceFile);
        const auto refMeta = ReadRootMetadata(reference);
        const auto& refSim = refMeta.at("config").at("simulation");
        const auto& refElec = refMeta.at("config").at("electronics");
        const auto& refRt = refMeta.at("runtime");
        if (refSim.at("fieldFile").get<std::string>() != config.simulation.fieldFile ||
            refSim.at("gasFile").get<std::string>() != config.simulation.gasFile ||
            refSim.at("gap").get<double>() != gap ||
            refSim.at("pitch").get<double>() != pitch ||
            refElec.at("sampleInterval").get<double>() != config.electronics.sampleInterval)
            throw std::runtime_error("Reference field, gas, geometry or layer interval differs from the template configuration");
        tierLower = refRt.at("tierLower_mm").get<std::vector<double>>();
        tierUpper = refRt.at("tierUpper_mm").get<std::vector<double>>();
        tierCenter = refRt.at("tierCenter_mm").get<std::vector<double>>();
    }
    if (tierCenter.empty() || tierLower.size() != tierCenter.size() || tierUpper.size() != tierCenter.size())
        throw std::runtime_error("Inconsistent reference layer count");
    for (size_t i = 0; i < tierCenter.size(); ++i)
        if (!(tierLower[i] >= cmToMm * zBottom && tierUpper[i] <= cmToMm * gap &&
              tierLower[i] < tierCenter[i] && tierCenter[i] < tierUpper[i]))
            throw std::runtime_error("Invalid depth in reference layer " + std::to_string(i));

    int firstLayer = 0;
    int endLayer = static_cast<int>(tierCenter.size());
    if (posArgc >= 4) {
        size_t parsed = 0;
        firstLayer = std::stoi(posArgs[3], &parsed);
        if (posArgs[3][parsed] != '\0' || firstLayer < 0 || firstLayer >= endLayer)
            throw std::runtime_error("Invalid template layer index");
        endLayer = firstLayer + 1;
    }
    std::vector<int> layers;
    for (int layer = firstLayer; layer < endLayer; ++layer) {
        const std::string path = config.outputDir + "/tier" + std::to_string(layer) + ".root";
        if (!std::filesystem::exists(path))
            layers.push_back(layer);
        else if (!std::filesystem::is_regular_file(path) || std::filesystem::file_size(path) == 0)
            throw std::runtime_error("Invalid existing output " + path);
        else
            std::cout << "Using existing template " << path << '\n';
    }
    if (layers.empty())
        return 0;

    // Garfield 的高斯随机数有进程级缓存，每层在独立进程运行。
    if (posArgc == 3) {
        std::string zFlag = "--z-uniform";
        for (int layer : layers) {
            std::string layerArgument = std::to_string(layer);
            std::vector<char*> args;
            args.push_back(posArgs[0]);
            if (zUniform)
                args.push_back(zFlag.data());
            args.push_back(posArgs[1]);
            args.push_back(posArgs[2]);
            args.push_back(layerArgument.data());
            args.push_back(nullptr);
            pid_t child = 0;
            if (posix_spawnp(&child, posArgs[0], nullptr, nullptr, args.data(), environ) != 0)
                throw std::runtime_error("Cannot launch template layer " + layerArgument);
            int status = 0;
            pid_t waited = 0;
            do {
                waited = waitpid(child, &status, 0);
            } while (waited < 0 && errno == EINTR);
            if (waited != child || !WIFEXITED(status) || WEXITSTATUS(status) != 0)
                throw std::runtime_error("Template layer failed: " + layerArgument);
        }
        return 0;
    }

    int layer = layers.front();
    unsigned int layerSeed = config.simulation.seed + 1009u * static_cast<unsigned int>(layer);
    if (splitY0)
        layerSeed += 1000003u * static_cast<unsigned int>(injectionYBin);
    const unsigned int driftSeed = layerSeed ^ 0x9e3779b9u;
    TRandom3 random(layerSeed);
    RandomEngineRoot driftRandom;
    driftRandom.SetSeed(driftSeed);
    Random::SetEngine(driftRandom);

    const int nTime = sample.nTime;
    AvalancheLibrary::AdcSampler electronics(config.electronics, nTime, dt);
    std::vector<double> time = sample.time;

    // ===== 2. 初始化漂移 =====
    const auto& detector = config.simulation.detectorDir;
    MediumMagboltz gas;
    if (!gas.LoadGasFile(detector + "/" + config.simulation.gasFile))
        throw std::runtime_error("Cannot load configured gas");
    gas.EnablePenningTransfer(.20, 0., "ar");
    if (!gas.LoadIonMobility("IonMobility_Ar+_Ar.txt"))
        throw std::runtime_error("Missing ion mobility table");
    gas.SetMaxElectronEnergy(200.);

    ComponentComsol field;
    if (!field.Initialise((detector + "/mesh.mphtxt").c_str(), (detector + "/mplist.txt").c_str(),
                          (detector + "/" + config.simulation.fieldFile).c_str(), "mm"))
        throw std::runtime_error("Cannot load field map");
    field.EnablePeriodicityX();
    field.EnablePeriodicityY();
    field.SetGas(&gas);

    Sensor sensor(&field);
    sensor.SetArea(0., 0., zBottom, physicalStrips * pitch, physicalStrips * pitch, gap + zBottom);
    sensor.SetTimeWindow(0., dt, nTime);
    AvalancheMC drift(&sensor);
    drift.SetTimeWindow(0., 2. * config.totalTime);
    drift.SetDistanceSteps(1.e-3);

    // ===== 3. 单电子发射与抽样输出 =====
    std::filesystem::create_directories(config.outputDir);
    const double injectionZ = tierCenter[layer] / cmToMm;
    const std::string outputFile = config.outputDir + "/tier" + std::to_string(layer) + ".root";
    const std::string partialFile = outputFile + ".partial";
    TFile output(partialFile.c_str(), "CREATE", "", 505);
    if (output.IsZombie())
        throw std::runtime_error("Cannot create output file " + outputFile);

    int event = 0, ne = 0, driftStatus = 0;
    int xBin = -1, yBin = -1, xStrip = -1, yStrip = -1, phase = -1;
    Long64_t sourceEntry = -1;
    bool sampled = false;
    double x0 = 0., y0 = 0., z0 = tierCenter[layer];
    double xe1 = 0., ye1 = 0., ze1 = 0., te1 = 0.;
    std::vector<double> raw[2][outputStrips], adc[2][outputStrips];
    std::vector<float> current[2][outputStrips];

    TTree wave("tree", "Single-electron sampled waveforms (3 strips centered at index 1)");
    wave.Branch("event", &event);
    wave.Branch("layer", &layer);
    wave.Branch("ne", &ne);
    wave.Branch("source_entry", &sourceEntry);
    wave.Branch("region_x", &xBin);
    wave.Branch("region_y", &yBin);
    wave.Branch("x_strip", &xStrip);
    wave.Branch("y_strip", &yStrip);
    wave.Branch("phase", &phase);
    wave.Branch("t", &time);
    wave.Branch("adc_t", &electronics.adcTime);
    for (int strip = 0; strip < outputStrips; ++strip) {
        wave.Branch(Form("sigx%d", strip), &current[0][strip]);
        wave.Branch(Form("sigy%d", strip), &current[1][strip]);
        wave.Branch(Form("sigx%d_adc", strip), &adc[0][strip]);
        wave.Branch(Form("sigy%d_adc", strip), &adc[1][strip]);
    }

    // tree3 记录全部尝试，sampled=false 表示漂移/读出/查库/时间窗失败。
    TTree initial("tree3", "Initial positions of all attempts; mm");
    initial.Branch("event", &event);
    initial.Branch("layer", &layer);
    initial.Branch("sampled", &sampled);
    initial.Branch("x0", &x0);
    initial.Branch("y0", &y0);
    initial.Branch("z0", &z0);

    TTree endpoint("tree2", "Drift endpoints of successful samples; mm and ns");
    endpoint.Branch("event", &event);
    endpoint.Branch("layer", &layer);
    endpoint.Branch("xe1", &xe1);
    endpoint.Branch("ye1", &ye1);
    endpoint.Branch("ze1", &ze1);
    endpoint.Branch("te1", &te1);

    Long64_t nAttempts = 0, nDriftSuccess = 0, nReadoutInRange = 0;
    Long64_t nLibraryOutOfRange = 0, nEmptyRegion = 0, nSampledElectrons = 0, nNeZero = 0, nSaved = 0;
    const auto start = std::chrono::steady_clock::now();

    for (unsigned int i = 0; (splitY0 ? nSaved : i) < config.simulation.nEvents; ++i) {
        if (splitY0 && i >= static_cast<unsigned int>(std::numeric_limits<int>::max()))
            throw std::runtime_error("Event identifier limit reached before finishing the y0 bin");
        event = static_cast<int>(i + config.simulation.runid * config.simulation.nEvents);
        sensor.ClearSignal();

        const double xCm = .1 + pitch * random.Uniform(-.5, .5);
        const double yCm = .1 + pitch * random.Uniform(injectionYLow, injectionYHigh);
        const double zCm = zUniform ? random.Uniform(tierLower[layer], tierUpper[layer]) / cmToMm : injectionZ;
        x0 = cmToMm * xCm;
        y0 = cmToMm * yCm;
        z0 = cmToMm * zCm;
        sampled = false;
        ++nAttempts;

        const bool driftOk = drift.DriftElectron(xCm, yCm, zCm, 0., 1);
        if (!driftOk || drift.GetNumberOfElectronEndpoints() == 0) {
            initial.Fill();
            continue;
        }
        double xs = 0., ys = 0., zs = 0., ts = 0., xe = 0., ye = 0., ze = 0.;
        drift.GetElectronEndpoint(0, xs, ys, zs, ts, xe, ye, ze, te1, driftStatus);
        if (driftStatus != -1 || std::abs(ze - zBottom) > 1.e-4) {
            initial.Fill();
            continue;
        }
        ++nDriftSuccess;

        xStrip = static_cast<int>(std::floor(xe / pitch));
        yStrip = static_cast<int>(std::floor(ye / pitch));
        if (xStrip < 0 || xStrip >= physicalStrips || yStrip < 0 || yStrip >= physicalStrips) {
            initial.Fill();
            continue;
        }
        ++nReadoutInRange;

        const auto hit = AvalancheLibrary::lookup(AvalancheLibrary::sourceGrid, xe, ye, pitch);
        if (!hit.region.valid()) {
            ++nLibraryOutOfRange;
            initial.Fill();
            continue;
        }
        if (!sample.draw(hit.region, random)) {
            ++nEmptyRegion;
            initial.Fill();
            continue;
        }
        const auto [begin, alpha] = AvalancheLibrary::delay(te1, dt);
        if (begin < 0 || begin >= nTime) {
            initial.Fill();
            continue;
        }

        phase = hit.phase;
        xBin = hit.region.ix;
        yBin = hit.region.iy;
        xe1 = cmToMm * xe;
        ye1 = cmToMm * ye;
        ze1 = cmToMm * ze;
        ne = sample.ne;
        sourceEntry = sample.sourceEntry;
        ++nSampledElectrons;
        if (ne == 0)
            ++nNeZero;

        for (int d = 0; d < 2; ++d)
            for (int strip = 0; strip < outputStrips; ++strip)
                raw[d][strip].assign(nTime, 0.);

        AvalancheLibrary::forEachStrip(phase, centerStrip, centerStrip, [&](int d, int strip, int channel) {
            electronics.add(raw[d][strip], sample.raw[channel], begin, alpha);
        });
        for (int d = 0; d < 2; ++d) {
            for (int s = 0; s < outputStrips; ++s) {
                adc[d][s] = electronics.adc(raw[d][s]);
                current[d][s].assign(raw[d][s].begin(), raw[d][s].end());
            }
        }

        sampled = true;
        wave.Fill();
        endpoint.Fill();
        initial.Fill();
        ++nSaved;
        if (splitY0 && nSaved % 1000 == 0)
            std::cout << "y0 bin " << injectionYBin << ": " << nSaved << " / "
                      << config.simulation.nEvents << " saved from " << nAttempts << " attempts" << std::endl;
    }

    // ===== 4. 保存数据树与内嵌 JSON 元数据 =====
    if (!output.cd())
        throw std::runtime_error("Cannot select output");
    if (wave.Write() <= 0 || initial.Write() <= 0 || endpoint.Write() <= 0)
        throw std::runtime_error("Cannot write template trees");

    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    nlohmann::json runMeta = {
        {"program", "template"},
        {"outputFile", outputFile},
        {"config", ConfigToJson(config)},
        {"runtime", {
            {"layer", layer},
            {"layerSeed", layerSeed},
            {"driftSeed", driftSeed},
            {"referenceFile", referenceFile},
            {"sampleLibrary", libraryFile},
            {"librarySourceDir", sample.dir},
            {"libraryFieldFile", sample.fieldFile},
            {"z0Sampling", zUniform ? "uniform_in_layer" : "fixed_layer_center"},
            {"tierLower_mm", tierLower[layer]},
            {"tierUpper_mm", tierUpper[layer]},
            {"tierCenter_mm", tierCenter[layer]},
            {"physicalStrips", physicalStrips},
            {"outputStrips", outputStrips},
            {"centerStrip", centerStrip},
            {"nTime", nTime},
            {"dt_ns", dt},
            {"nAdc", electronics.adcTime.size()},
            {"adcStep", electronics.adcStep},
            {"units", {
                {"length", "mm"},
                {"time", "ns"},
                {"raw", "fC/ns"},
                {"adc", "fC"}
            }}
        }},
        {"summary", {
            {"attempts", nAttempts},
            {"driftSuccess", nDriftSuccess},
            {"readoutInRange", nReadoutInRange},
            {"libraryOutOfRange", nLibraryOutOfRange},
            {"emptyLibraryRegion", nEmptyRegion},
            {"sampledElectrons", nSampledElectrons},
            {"neZeroElectrons", nNeZero},
            {"savedEntries", nSaved},
            {"failedAttempts", nAttempts - nSaved},
            {"elapsedSeconds", elapsed}
        }}
    };
    if (splitY0) {
        runMeta["runtime"]["injectionY0Bin"] = injectionYBin;
        runMeta["runtime"]["injectionY0Low_mm"] = cmToMm * (.1 + pitch * injectionYLow);
        runMeta["runtime"]["injectionY0High_mm"] = cmToMm * (.1 + pitch * injectionYHigh);
    }
    WriteRootMetadata(output, runMeta);

    for (auto* tree : {&wave, &initial, &endpoint})
        tree->SetDirectory(nullptr);
    output.Close();
    if (output.TestBit(TFile::kWriteError))
        throw std::runtime_error("ROOT write failure");
    std::filesystem::rename(partialFile, outputFile);

    std::cout << "Tier " << layer << ": attempts=" << nAttempts << ", saved=" << nSaved
              << " (ne=0: " << nNeZero << "), elapsed=" << elapsed << " s\n"
              << "Done! Output written to " << outputFile << '\n';
    return 0;
} catch (const std::exception& error) {
    std::cerr << "Error: " << error.what() << '\n';
    return 1;
}
