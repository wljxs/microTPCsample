// 基于抽样库的径迹原始电流与电子学成形模拟。
#include "macro/RawSample_AIinit.C"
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

#include "Garfield/AvalancheMC.hh"
#include "Garfield/ComponentComsol.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"
#include "Config.h"

using namespace Garfield;

int main(int argc, char* argv[]) try {
    // ===== 1. 读取配置和雪崩抽样库 =====
    if (argc != 2 || !std::filesystem::is_regular_file(argv[1])) {
        std::cerr << "Usage: track config.jsonc\n";
        return 1;
    }
    const Config config = ReadConfig(argv[1]);
    const std::string outputFile = config.outputDir + "/events.root";
    if (std::filesystem::exists(outputFile)) {
        std::cerr << "Output already exists: " << outputFile << '\n';
        return 1;
    }

    constexpr double cmToMm = 10.;
    constexpr double zBottom = 0.01; // cm
    constexpr int nStrips = 20;
    const double pitch = config.simulation.pitch;
    const double gap = config.simulation.gap;
    const double dt = config.simulation.sampleInterval;
    if (config.simulation.nEvents == 0 || pitch <= 0. || gap <= zBottom ||
        !std::isfinite(dt) || dt <= 0. || !std::isfinite(config.totalTime) || config.totalTime <= 0. ||
        !std::isfinite(config.simulation.uniformPitchSpan) || config.simulation.uniformPitchSpan <= 0.)
        throw std::runtime_error("Invalid track configuration");

    const std::string libraryFile = AvalancheLibrary::sampleLibraryPath(config.simulation.fieldFile);
    AvalancheLibrary::RawSample sample(libraryFile, config.simulation.fieldFile);
    if (std::abs(dt - sample.dt) > 1.e-9 * sample.dt ||
        std::abs(config.totalTime - sample.nTime * sample.dt) > 1.e-9 * sample.dt)
        throw std::runtime_error("Configured sampleInterval or totalTime does not match sample library");

    const int nTime = sample.nTime;
    const unsigned int driftSeed = config.simulation.seed ^ 0x9e3779b9u;
    TRandom3 random(config.simulation.seed);
    RandomEngineRoot driftRandom;
    driftRandom.SetSeed(driftSeed);
    Random::SetEngine(driftRandom);

    AvalancheLibrary::AdcSampler electronics(config.electronics, nTime, dt);
    std::vector<double> time = sample.time;

    // ===== 2. 初始化漂移和分层 =====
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

    const double readoutCenter = 0.5 * nStrips * pitch;
    const double zMid = 0.5 * gap;
    double ex = 0., ey = 0., ez = 0., vx = 0., vy = 0., vz = 0.;
    int fieldStatus = 0;
    Medium* medium = nullptr;
    field.ElectricField(readoutCenter, readoutCenter, zMid, ex, ey, ez, medium, fieldStatus);
    if (fieldStatus != 0 || medium != &gas ||
        !gas.ElectronVelocity(ex, ey, ez, 0., 0., 0., vx, vy, vz))
        throw std::runtime_error("Cannot calculate central drift velocity");
    const double dz = std::abs(vz) * config.electronics.sampleInterval;
    if (dz <= 0.)
        throw std::runtime_error("The z drift velocity is zero");

    std::vector<double> tierLower, tierUpper, tierCenter;
    for (unsigned int k = 0; k * dz < gap; ++k) {
        const double lo = std::max(zBottom, k * dz);
        const double hi = std::min((k + 1) * dz, gap);
        if (hi > lo) {
            tierLower.push_back(lo);
            tierUpper.push_back(hi);
            tierCenter.push_back(0.5 * (lo + hi));
        }
    }
    if (tierCenter.empty())
        throw std::runtime_error("No drift layers generated");

    Sensor sensor(&field);
    sensor.SetArea(0., 0., zBottom, nStrips * pitch, nStrips * pitch, gap + zBottom);
    sensor.SetTimeWindow(0., dt, nTime);
    AvalancheMC drift(&sensor);
    drift.SetTimeWindow(0., 2. * config.totalTime);
    drift.SetDistanceSteps(1.e-3);

    TrackHeed track(&sensor);
    track.SetParticle("muon");
    track.SetEnergy(150.e9);
    if (config.simulation.deltaElectron)
        track.EnableDeltaElectronTransport();
    else
        track.DisableDeltaElectronTransport();

    // ===== 3. 建立事例波形和逐电子位置树 =====
    const std::string partialFile = outputFile + ".partial";
    std::filesystem::create_directories(config.outputDir);
    TFile output(partialFile.c_str(), "CREATE", "", 505);
    if (output.IsZombie())
        throw std::runtime_error("Cannot create output file " + outputFile);

    int event = 0;
    const double theta = config.simulation.theta * M_PI / 180.0;
    const double phi = config.simulation.phi * M_PI / 180.0;
    const double dx = std::sin(theta) * std::cos(phi);
    const double dy = std::sin(theta) * std::sin(phi);
    const double trackDz = -std::cos(theta);
    double kx = dx / trackDz, ky = dy / trackDz;
    double bxMm = 0., byMm = 0., topXmm = 0., topYmm = 0., midXmm = 0., midYmm = 0.;
    std::vector<int> types, stripIds;
    std::vector<float> waveforms;
    std::vector<double> adcWaveforms;
    std::vector<int> primaryIndex;
    std::vector<Long64_t> tierNe(tierCenter.size(), 0);
    std::vector<double> raw[2][nStrips];

    TTree wave("tree", "Track sampled data");
    wave.Branch("event", &event, "event/I");
    wave.Branch("t", &time);
    wave.Branch("adc_t", &electronics.adcTime);
    wave.Branch("types", &types);
    wave.Branch("stripIDs", &stripIds);
    wave.Branch("waveforms", &waveforms);
    wave.Branch("waveforms_adc", &adcWaveforms);
    wave.Branch("tier_avalanche_ne", &tierNe);
    wave.Branch("kx", &kx, "kx/D");
    wave.Branch("bx", &bxMm, "bx/D");
    wave.Branch("ky", &ky, "ky/D");
    wave.Branch("by", &byMm, "by/D");
    wave.Branch("track_x0", &topXmm, "track_x0/D");
    wave.Branch("track_y0", &topYmm, "track_y0/D");
    wave.Branch("track_mid_x", &midXmm, "track_mid_x/D");
    wave.Branch("track_mid_y", &midYmm, "track_mid_y/D");

    std::vector<double> xe, ye, ze, te;
    std::vector<int> endStripX, endStripY;
    TTree endpoint("tree2", "Electron endpoint positions per event");
    endpoint.Branch("event", &event, "event/I");
    endpoint.Branch("primary_index", &primaryIndex);
    endpoint.Branch("xe1", &xe);
    endpoint.Branch("ye1", &ye);
    endpoint.Branch("ze1", &ze);
    endpoint.Branch("te1", &te);
    endpoint.Branch("xe_stripid", &endStripX);
    endpoint.Branch("ye_stripid", &endStripY);

    std::vector<double> x0, y0, z0, t0, e0;
    std::vector<int> initialStripX, initialStripY, avalancheNe, driftStatus;
    std::vector<Long64_t> sourceEntry;
    TTree initial("tree3", "Electron initial ionization positions per event");
    initial.Branch("event", &event, "event/I");
    initial.Branch("xe0", &x0);
    initial.Branch("ye0", &y0);
    initial.Branch("ze0", &z0);
    initial.Branch("te0", &t0);
    initial.Branch("ee0", &e0);
    initial.Branch("xe0_stripid", &initialStripX);
    initial.Branch("ye0_stripid", &initialStripY);
    initial.Branch("avalanche_ne", &avalancheNe);
    initial.Branch("source_entry", &sourceEntry);
    initial.Branch("drift_status", &driftStatus);

    Long64_t nPrimary = 0, nDriftSuccess = 0, nReadoutInRange = 0;
    Long64_t nLibraryOutOfRange = 0, nEmptyRegion = 0, nSampledElectrons = 0, nNeZero = 0;
    const auto start = std::chrono::steady_clock::now();

    // ===== 4. 产生电离电子、漂移查库并按条叠加 =====
    const auto sampleElectron = [&](double x, double y, double z, double arrival, double energy) {
        ++nPrimary;
        x0.push_back(cmToMm * x);
        y0.push_back(cmToMm * y);
        z0.push_back(cmToMm * z);
        t0.push_back(arrival);
        e0.push_back(energy);
        initialStripX.push_back(static_cast<int>(std::floor(x / pitch)));
        initialStripY.push_back(static_cast<int>(std::floor(y / pitch)));
        avalancheNe.push_back(0);
        sourceEntry.push_back(-1);

        const bool ok = drift.DriftElectron(x, y, z, arrival, 1);
        driftStatus.push_back(ok ? 101 : 100);
        if (!ok || drift.GetNumberOfElectronEndpoints() == 0)
            return;
        int status = 0;
        double endX = 0., endY = 0., endZ = 0., endTime = 0.;
        drift.GetElectronEndpoint(0, x, y, z, arrival, endX, endY, endZ, endTime, status);
        driftStatus.back() = status;
        if (status != -1 || std::abs(endZ - zBottom) > 1.e-4)
            return;
        ++nDriftSuccess;

        const int xStrip = static_cast<int>(std::floor(endX / pitch));
        const int yStrip = static_cast<int>(std::floor(endY / pitch));
        if (xStrip < 0 || xStrip >= nStrips || yStrip < 0 || yStrip >= nStrips)
            return;
        ++nReadoutInRange;
        xe.push_back(cmToMm * endX);
        ye.push_back(cmToMm * endY);
        ze.push_back(cmToMm * endZ);
        te.push_back(endTime);
        endStripX.push_back(xStrip);
        endStripY.push_back(yStrip);
        primaryIndex.push_back(static_cast<int>(sourceEntry.size() - 1));

        const auto hit = AvalancheLibrary::lookup(AvalancheLibrary::sourceGrid, endX, endY, pitch);
        if (!hit.region.valid()) {
            ++nLibraryOutOfRange;
            return;
        }
        if (!sample.draw(hit.region, random)) {
            ++nEmptyRegion;
            return;
        }
        const auto [begin, alpha] = AvalancheLibrary::delay(endTime, dt);
        if (begin < 0 || begin >= nTime)
            return;

        AvalancheLibrary::forEachStrip(hit.phase, xStrip, yStrip, [&](int d, int strip, int channel) {
            if (strip < 0 || strip >= nStrips)
                return;
            electronics.add(raw[d][strip], sample.raw[channel], begin, alpha);
        });

        ++nSampledElectrons;
        if (sample.ne == 0)
            ++nNeZero;
        avalancheNe.back() = sample.ne;
        sourceEntry.back() = sample.sourceEntry;
        const double initialZ = z0.back() / cmToMm;
        for (size_t tier = 0; tier < tierLower.size(); ++tier) {
            if (initialZ >= tierLower[tier] &&
                (initialZ < tierUpper[tier] || (tier + 1 == tierLower.size() && initialZ <= tierUpper[tier]))) {
                tierNe[tier] += sample.ne;
                break;
            }
        }
    };

    const double halfSpan = 0.5 * config.simulation.uniformPitchSpan * pitch;
    const auto outside = [&](double x, double y) {
        return x < 0. || x >= nStrips * pitch || y < 0. || y >= nStrips * pitch;
    };
    for (unsigned int i = 0; i < config.simulation.nEvents; ++i) {
        event = static_cast<int>(i + config.simulation.runid * config.simulation.nEvents);
        if (i % 100 == 0)
            std::cout << "Event: " << i << "/" << config.simulation.nEvents << '\n';
        sensor.ClearSignal();
        for (auto* v : {&x0, &y0, &z0, &t0, &e0, &xe, &ye, &ze, &te})
            v->clear();
        for (auto* v : {&initialStripX, &initialStripY, &endStripX, &endStripY, &avalancheNe,
                        &driftStatus, &types, &stripIds, &primaryIndex})
            v->clear();
        sourceEntry.clear();
        waveforms.clear();
        adcWaveforms.clear();
        std::fill(tierNe.begin(), tierNe.end(), 0);
        for (int d = 0; d < 2; ++d)
            for (int strip = 0; strip < nStrips; ++strip)
                raw[d][strip].assign(nTime, 0.);

        double midX = readoutCenter, midY = readoutCenter;
        if (config.simulation.mode == "uniform") {
            midX += random.Uniform(-halfSpan, halfSpan);
            midY += random.Uniform(-halfSpan, halfSpan);
        }
        const double topX = midX + kx * (gap - zMid);
        const double topY = midY + ky * (gap - zMid);
        if (outside(topX, topY) || outside(midX + kx * (zBottom - zMid), midY + ky * (zBottom - zMid)))
            throw std::runtime_error("Configured track crosses outside readout at event " + std::to_string(event));
        bxMm = (topX - kx * gap) * cmToMm;
        byMm = (topY - ky * gap) * cmToMm;
        topXmm = topX * cmToMm;
        topYmm = topY * cmToMm;
        midXmm = midX * cmToMm;
        midYmm = midY * cmToMm;

        // 沿同一直线找到顶部边界下的第一个气体点，真值起点仍取 z=gap。
        double offset = 1.e-5;
        double startZ = gap - offset;
        double startX = midX + kx * (startZ - zMid);
        double startY = midY + ky * (startZ - zMid);
        while (sensor.GetMedium(startX, startY, startZ) != &gas && offset < .01) {
            offset += 1.e-5;
            startZ = gap - offset;
            startX = midX + kx * (startZ - zMid);
            startY = midY + ky * (startZ - zMid);
        }
        if (sensor.GetMedium(startX, startY, startZ) != &gas)
            throw std::runtime_error("Cannot find gas below track start at event " + std::to_string(event));

        track.NewTrack(startX, startY, startZ, 0., dx, dy, trackDz);
        double xc = 0., yc = 0., zc = 0., tc = 0., ec = 0., extra = 0.;
        int ne = 0;
        while (track.GetCluster(xc, yc, zc, tc, ne, ec, extra)) {
            for (int iElectron = 0; iElectron < ne; ++iElectron) {
                double x = 0., y = 0., z = 0., t = 0., e = 0., dxe = 0., dye = 0., dze = 0.;
                if (!track.GetElectron(iElectron, x, y, z, t, e, dxe, dye, dze))
                    throw std::runtime_error("Cannot read Heed electron");
                sampleElectron(x, y, z, t, e);
            }
        }

        const auto nonzero = [](double value) { return value != 0.; };
        for (int d = 0; d < 2; ++d) {
            for (int strip = 0; strip < nStrips; ++strip) {
                const auto& sig = raw[d][strip];
                if (!std::any_of(sig.begin(), sig.end(), nonzero))
                    continue;
                types.push_back(d);
                stripIds.push_back(strip);
                auto adc = electronics.adc(sig);
                waveforms.insert(waveforms.end(), sig.begin(), sig.end());
                adcWaveforms.insert(adcWaveforms.end(), adc.begin(), adc.end());
            }
        }
        endpoint.Fill();
        initial.Fill();
        wave.Fill();
    }

    // ===== 5. 保存事例树与内嵌 JSON 元数据 =====
    if (!output.cd())
        throw std::runtime_error("Cannot select output");
    if (wave.Write() <= 0 || endpoint.Write() <= 0 || initial.Write() <= 0)
        throw std::runtime_error("Cannot write track trees");

    for (auto* limits : {&tierLower, &tierUpper, &tierCenter})
        for (double& z : *limits)
            z *= cmToMm;

    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    WriteRootMetadata(output, {
        {"program", "track"},
        {"outputFile", outputFile},
        {"config", ConfigToJson(config)},
        {"runtime", {
            {"particle", "150 GeV muon"},
            {"driftSeed", driftSeed},
            {"sampleLibrary", libraryFile},
            {"librarySourceDir", sample.dir},
            {"libraryFieldFile", sample.fieldFile},
            {"nStrips", nStrips},
            {"nTime", nTime},
            {"dt_ns", dt},
            {"nAdc", electronics.adcTime.size()},
            {"adcStep", electronics.adcStep},
            {"tierLower_mm", tierLower},
            {"tierUpper_mm", tierUpper},
            {"tierCenter_mm", tierCenter},
            {"units", {
                {"length", "mm"},
                {"time", "ns"},
                {"energy", "eV"},
                {"raw", "fC/ns"},
                {"adc", "fC"}
            }}
        }},
        {"summary", {
            {"primaryElectrons", nPrimary},
            {"driftSuccess", nDriftSuccess},
            {"readoutInRange", nReadoutInRange},
            {"libraryOutOfRange", nLibraryOutOfRange},
            {"emptyLibraryRegion", nEmptyRegion},
            {"sampledElectrons", nSampledElectrons},
            {"neZeroElectrons", nNeZero},
            {"elapsedSeconds", elapsed}
        }}
    });

    for (auto* tree : {&wave, &endpoint, &initial})
        tree->SetDirectory(nullptr);
    output.Close();
    if (output.TestBit(TFile::kWriteError))
        throw std::runtime_error("ROOT write failure");
    std::filesystem::rename(partialFile, outputFile);

    std::cout << "Sample-library acceptance: " << nSampledElectrons << " / " << nPrimary
              << " (ne=0: " << nNeZero << ")\n"
              << "Elapsed: " << elapsed << " s\n"
              << "Done! Output written to " << outputFile << '\n';
    return 0;
} catch (const std::exception& error) {
    std::cerr << "Error: " << error.what() << '\n';
    return 1;
}
