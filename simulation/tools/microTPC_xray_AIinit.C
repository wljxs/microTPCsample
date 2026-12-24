// DLC560 X 射线抽样。雪崩原始及预整形波形随漂移时间时移到实际读出条。
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TRandom3.h>
#include <TTree.h>

#include <algorithm>
#include <array>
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

namespace {
struct RegionSample {
    TTree* tree = nullptr;
    Long64_t entries = 0;
    Long64_t sourceEntry = -1;
    int ne = 0;
    std::array<std::vector<double>*, 8> raw{};
    std::array<std::vector<double>*, 8> shaped{};
};
} // namespace

int main(int argc, char* argv[]) try {
    // ===== 1. 读取配置和雪崩抽样库 =====
    if (argc != 4 || !std::filesystem::is_regular_file(argv[1])) {
        std::cerr << "Usage: microTPC_xray_AIinit config.jsonc shaped-library.root photon-energy-eV\n";
        return 1;
    }
    Config config = ReadConfig(argv[1]);
    const double photonEnergy = std::stod(argv[3]);
    if (!std::isfinite(photonEnergy) || photonEnergy <= 0.)
        throw std::runtime_error("Invalid photon energy");
    const std::string outputFile = config.outputDir + "/events.root";
    if (std::filesystem::exists(outputFile)) {
        std::cerr << "Output already exists: " << outputFile << '\n';
        return 1;
    }

    constexpr double cmToMm = 10.;
    constexpr double zBottom = 0.01;  // cm
    constexpr int nStrips = 20, libraryBins = 10;
    const double pitch = config.simulation.pitch;
    const double gap = config.simulation.gap;
    const double dt = config.simulation.sampleInterval;
    const bool drift250 = config.simulation.fieldFile == "dlc560_drift250.txt";
    if (config.simulation.nEvents == 0 ||
        (!drift250 && config.simulation.fieldFile != "dlc560.txt") ||
        dt != 5. || config.electronics.sampleInterval != 25. ||
        config.totalTime != 700. || config.electronics.n != 1 || config.electronics.tau != 50. ||
        !config.electronics.shapers.empty() || pitch <= 0. || gap <= zBottom ||
        !std::isfinite(config.simulation.uniformPitchSpan) || config.simulation.uniformPitchSpan <= 0.)
        throw std::runtime_error("Invalid DLC560 X-ray configuration");

    TRandom3 random(config.simulation.seed);
    RandomEngineRoot driftRandom;
    driftRandom.SetSeed(config.simulation.seed);
    Random::SetEngine(driftRandom);

    const char* libraryFile = argv[2];
    TFile library(libraryFile, "READ");
    auto* meta = library.Get<TTree>("meta");
    const auto* shaperN = library.Get<TParameter<int>>("shaper_n");
    const auto* shaperTau = library.Get<TParameter<double>>("shaper_tau_ns");
    if (library.IsZombie() || !meta || !shaperN || shaperN->GetVal() != 1 ||
        !shaperTau || shaperTau->GetVal() != 50.)
        throw std::runtime_error("Cannot read n=1, tau=50 ns avalanche library");

    double xmin = 0., xmax = 0., ymin = 0., ymax = 0.;
    int bins = 0;
    std::vector<double>* libraryTime = nullptr;
    if (meta->SetBranchAddress("xmin", &xmin) < 0 ||
        meta->SetBranchAddress("xmax", &xmax) < 0 ||
        meta->SetBranchAddress("ymin", &ymin) < 0 ||
        meta->SetBranchAddress("ymax", &ymax) < 0 ||
        meta->SetBranchAddress("nbins", &bins) < 0 ||
        meta->SetBranchAddress("t", &libraryTime) < 0 ||
        meta->GetEntry(0) <= 0 || !libraryTime || bins != libraryBins ||
        libraryTime->size() != 140 || libraryTime->front() != 0. || libraryTime->back() != 695.)
        throw std::runtime_error("Invalid avalanche library metadata");
    meta->ResetBranchAddresses();
    delete libraryTime;

    const double binWidthX = (xmax - xmin) / bins;
    const double binWidthY = (ymax - ymin) / bins;
    RegionSample regions[libraryBins][libraryBins];
    const char* signalNames[]{"sigxtestminus1", "sigxtest1", "sigxtestminus2", "sigzero",
                              "sigxtest2", "sigytestminus1", "sigy", "sigytest1"};
    for (int ix = 0; ix < bins; ++ix)
        for (int iy = 0; iy < bins; ++iy) {
            auto& sample = regions[ix][iy];
            sample.tree = library.Get<TTree>(Form("region_%d_%d", ix, iy));
            if (!sample.tree)
                continue;
            sample.entries = sample.tree->GetEntries();
            if (sample.tree->SetBranchAddress("ne", &sample.ne) < 0 ||
                sample.tree->SetBranchAddress("source_entry", &sample.sourceEntry) < 0)
                throw std::runtime_error("Missing avalanche truth branches");
            for (int c = 0; c < 8; ++c)
                if (sample.tree->SetBranchAddress(signalNames[c], &sample.raw[c]) < 0 ||
                    sample.tree->SetBranchAddress(Form("%s_shaped", signalNames[c]), &sample.shaped[c]) < 0)
                    throw std::runtime_error("Missing raw or shaped avalanche waveform");
        }
    const int nTime = std::ceil(config.totalTime / dt);
    std::vector<double> time(nTime);
    for (int i = 0; i < nTime; ++i)
        time[i] = i * dt;

    // ===== 2. 初始化漂移和分层 =====
    const auto& detector = config.simulation.detectorDir;
    MediumMagboltz gas;
    if (!gas.LoadGasFile(detector + "/" + config.simulation.gasFile))
        throw std::runtime_error("Cannot load configured gas");
    gas.EnablePenningTransfer(.20, 0., "ar");
    if (!gas.LoadIonMobility("IonMobility_Ar+_Ar.txt")) throw std::runtime_error("Missing ion mobility table");
    gas.SetMaxElectronEnergy(200.);
    ComponentComsol field;
    if (!field.Initialise((detector + "/mesh.mphtxt").c_str(), (detector + "/mplist.txt").c_str(),
                          (detector + "/" + config.simulation.fieldFile).c_str(), "mm"))
        throw std::runtime_error("Cannot load DLC560 field map");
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

    Sensor sensor(&field);
    sensor.SetArea(0., 0., zBottom, nStrips * pitch, nStrips * pitch, gap + zBottom);
    sensor.SetTimeWindow(0., dt, nTime);
    AvalancheMC drift(&sensor);
    drift.SetTimeWindow(0, 1400);
    drift.SetDistanceSteps(1.e-3);

    TrackHeed track(&sensor);
    if (config.simulation.deltaElectron)
        track.EnableDeltaElectronTransport();
    else
        track.DisableDeltaElectronTransport();

    // ===== 3. 建立事例波形和逐电子位置树 =====
    const std::string partialFile = outputFile + ".partial";
    std::filesystem::create_directories(config.outputDir);
    TFile output(partialFile.c_str(), "CREATE");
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
    std::vector<std::vector<double>> waveforms, shapedWaveforms;
    std::vector<Long64_t> tierNe(tierCenter.size(), 0);
    std::vector<double> raw[2][nStrips], shaped[2][nStrips];
    TTree wave("tree", "Track Sampled data");
    wave.Branch("event", &event, "event/I");
    wave.Branch("t", &time);
    wave.Branch("types", &types);
    wave.Branch("stripIDs", &stripIds);
    wave.Branch("waveforms", &waveforms);
    wave.Branch("waveforms_conv", &shapedWaveforms);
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
    endpoint.Branch("xe1", &xe);
    endpoint.Branch("ye1", &ye);
    endpoint.Branch("ze1", &ze);
    endpoint.Branch("te1", &te);
    endpoint.Branch("xe_stripid", &endStripX);
    endpoint.Branch("ye_stripid", &endStripY);

    std::vector<double> x0, y0, z0, t0, e0;
    std::vector<int> initialStripX, initialStripY, avalancheNe;
    std::vector<Long64_t> sourceEntry;
    TTree initial("tree3", "Electron initial ionization positions per event");
    initial.Branch("event", &event, "event/I");
    initial.Branch("xe0", &x0);
    initial.Branch("ye0", &y0);
    initial.Branch("ze0", &z0);
    initial.Branch("avalanche_ne", &avalancheNe);
    initial.Branch("source_entry", &sourceEntry);
    initial.Branch("te0", &t0);
    initial.Branch("ee0", &e0);
    initial.Branch("xe0_stripid", &initialStripX);
    initial.Branch("ye0_stripid", &initialStripY);

    Long64_t nPrimary = 0, nDriftSuccess = 0, nReadoutInRange = 0;
    Long64_t nLibraryOutOfRange = 0, nEmptyRegion = 0, nSampledElectrons = 0;
    double driftSeconds = 0., sampleSeconds = 0.;
    const auto start = std::chrono::steady_clock::now();

    // ===== 4. 产生电离电子、漂移查库并按条叠加 =====
    const auto sampleElectron = [&](double x, double y, double z, double arrival, double energy) {
        ++nPrimary;
        x0.push_back(cmToMm * x);
        y0.push_back(cmToMm * y);
        z0.push_back(cmToMm * z);
        t0.push_back(arrival);
        e0.push_back(energy);
        initialStripX.push_back(int(x / pitch));
        initialStripY.push_back(int(y / pitch));
        avalancheNe.push_back(0);
        sourceEntry.push_back(-1);

        const auto driftStart = std::chrono::steady_clock::now();
        const bool ok = drift.DriftElectron(x, y, z, arrival, 1);
        driftSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - driftStart).count();
        if (!ok || drift.GetNumberOfElectronEndpoints() == 0)
            return;
        int status;
        double endX, endY, endZ, endTime;
        drift.GetElectronEndpoint(0, x, y, z, arrival, endX, endY, endZ, endTime, status);
        if (status != -1 || std::abs(endZ - zBottom) > 1.e-4)
            return;
        ++nDriftSuccess;

        const int xStrip = std::floor(endX / pitch);
        const int yStrip = std::floor(endY / pitch);
        if (xStrip < 0 || xStrip >= nStrips || yStrip < 0 || yStrip >= nStrips)
            return;
        ++nReadoutInRange;
        xe.push_back(cmToMm * endX);
        ye.push_back(cmToMm * endY);
        ze.push_back(cmToMm * endZ);
        te.push_back(endTime);
        endStripX.push_back(xStrip);
        endStripY.push_back(yStrip);

        const auto sampleStart = std::chrono::steady_clock::now();
        // 按漂移落点查库，同一雪崩的原始和预整形波形按到达时间时移。
        const int phase = static_cast<int>(std::floor(endX / (pitch / 4.))) % 4;
        const bool isCenter = phase == 1 || phase == 2;
        const bool isLeft = phase == 0;
        double referenceX = std::fmod(endX, pitch) + .5 * (xmax - xmin);
        if (isCenter)
            referenceX -= .5 * pitch;
        else if (phase == 3)
            referenceX -= pitch;
        const int ix = std::floor(referenceX / binWidthX);
        const int iy = std::floor(std::fmod(endY, pitch) / binWidthY);
        if (ix < 0 || ix >= bins || iy < 0 || iy >= bins) {
            ++nLibraryOutOfRange;
            return;
        }
        auto& sample = regions[ix][iy];
        if (!sample.tree || sample.entries == 0) {
            ++nEmptyRegion;
            return;
        }
        if (sample.tree->GetEntry(random.Integer(sample.entries)) <= 0)
            throw std::runtime_error("Cannot read sampled avalanche");
        for (int c = 0; c < 8; ++c)
            if (!sample.raw[c] || !sample.shaped[c] ||
                sample.raw[c]->size() != static_cast<size_t>(nTime) ||
                sample.shaped[c]->size() != static_cast<size_t>(nTime))
                throw std::runtime_error("Invalid avalanche time grid");

        const double shift = endTime / dt;
        const int begin = std::floor(shift);
        const double alpha = shift - begin;
        if (begin < 0 || begin >= nTime)
            return;
        if (sample.ne < 0)
            throw std::runtime_error("Negative avalanche ne");

        const int firstStrip[]{xStrip - (isCenter ? 1 : isLeft), yStrip - 1};
        const int stripCount[]{isCenter ? 3 : 2, 3};
        const int firstChannel[]{isCenter ? 2 : 0, 5};
        for (int d = 0; d < 2; ++d)
            for (int k = 0; k < stripCount[d]; ++k) {
                const int strip = firstStrip[d] + k;
                if (strip < 0 || strip >= nStrips)
                    continue;
                const int channel = firstChannel[d] + k;
                for (int bin = begin; bin < nTime; ++bin) {
                    const int j = bin - begin;
                    raw[d][strip][bin] += (1. - alpha) * sample.raw[channel]->at(j);
                    shaped[d][strip][bin] += (1. - alpha) * sample.shaped[channel]->at(j);
                    if (j > 0) {
                        raw[d][strip][bin] += alpha * sample.raw[channel]->at(j - 1);
                        shaped[d][strip][bin] += alpha * sample.shaped[channel]->at(j - 1);
                    }
                }
            }

        ++nSampledElectrons;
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
        sampleSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - sampleStart).count();
    };

    const double halfSpan = 0.5 * config.simulation.uniformPitchSpan * pitch;
    const auto outside = [&](double x, double y) {
        return x < 0. || x >= nStrips * pitch || y < 0. || y >= nStrips * pitch;
    };
    for (unsigned int i = 0; i < config.simulation.nEvents; ++i) {
        event = i + config.simulation.runid * config.simulation.nEvents;
        if (i % 100 == 0)
            std::cout << "Event: " << i << "/" << config.simulation.nEvents << '\n';
        sensor.ClearSignal();
        for (auto* v : {&x0, &y0, &z0, &t0, &e0, &xe, &ye, &ze, &te})
            v->clear();
        for (auto* v : {&initialStripX, &initialStripY, &endStripX, &endStripY, &avalancheNe,
                        &types, &stripIds})
            v->clear();
        sourceEntry.clear();
        waveforms.clear();
        shapedWaveforms.clear();
        std::fill(tierNe.begin(), tierNe.end(), 0);
        for (int d = 0; d < 2; ++d)
            for (int strip = 0; strip < nStrips; ++strip) {
                raw[d][strip].assign(nTime, 0.);
                shaped[d][strip].assign(nTime, 0.);
            }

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

        const double photonZ = .49;
        const auto cluster = track.TransportPhoton(midX + kx * (photonZ - zMid),
            midY + ky * (photonZ - zMid), photonZ, 0., photonEnergy, dx, dy, trackDz);
        for (const auto& electron : cluster.electrons)
            sampleElectron(electron.x, electron.y, electron.z, electron.t, electron.e);

        const auto nonzero = [](double value) { return value != 0.; };
        for (int d = 0; d < 2; ++d)
            for (int strip = 0; strip < nStrips; ++strip) {
                const auto& sig = raw[d][strip];
                const auto& conv = shaped[d][strip];
                if (!std::any_of(sig.begin(), sig.end(), nonzero) &&
                    !std::any_of(conv.begin(), conv.end(), nonzero))
                    continue;
                types.push_back(d);
                stripIds.push_back(strip);
                waveforms.push_back(sig);
                shapedWaveforms.push_back(conv);
            }
        endpoint.Fill();
        initial.Fill();
        wave.Fill();
    }

    // ===== 5. 保存事例、真值和运行条件 =====
    wave.Write();
    endpoint.Write();
    initial.Write();
    TParameter<double>("photon_energy_ev", photonEnergy).Write();
    TTree metadata("simulation_metadata", "Angle-scan simulation configuration");
    int metadataNStrips = nStrips;
    double metadataGap = gap * cmToMm;
    double metadataPitch = pitch * cmToMm;
    for (auto* limits : {&tierLower, &tierUpper, &tierCenter})
        for (double& z : *limits)
            z *= cmToMm;
    std::string metadataLibrary = libraryFile;
    metadata.Branch("theta", &config.simulation.theta);
    metadata.Branch("phi", &config.simulation.phi);
    metadata.Branch("seed", &config.simulation.seed);
    metadata.Branch("nEvents", &config.simulation.nEvents);
    metadata.Branch("runid", &config.simulation.runid);
    metadata.Branch("mode", &config.simulation.mode);
    metadata.Branch("uniformPitchSpan", &config.simulation.uniformPitchSpan);
    metadata.Branch("deltaElectron", &config.simulation.deltaElectron);
    metadata.Branch("detectorDir", &config.simulation.detectorDir);
    metadata.Branch("gasFile", &config.simulation.gasFile);
    metadata.Branch("fieldFile", &config.simulation.fieldFile);
    metadata.Branch("simulationSampleInterval", &config.simulation.sampleInterval);
    metadata.Branch("electronicsSampleInterval", &config.electronics.sampleInterval);
    metadata.Branch("totalTime", &config.totalTime);
    metadata.Branch("outputDir", &config.outputDir);
    metadata.Branch("gap", &metadataGap);
    metadata.Branch("tierLower", &tierLower);
    metadata.Branch("tierUpper", &tierUpper);
    metadata.Branch("tierCenter", &tierCenter);
    metadata.Branch("nStrips", &metadataNStrips);
    metadata.Branch("pitch", &metadataPitch);
    metadata.Branch("sampleLibrary", &metadataLibrary);
    metadata.Branch("primaryElectrons", &nPrimary);
    metadata.Branch("driftSuccess", &nDriftSuccess);
    metadata.Branch("readoutInRange", &nReadoutInRange);
    metadata.Branch("libraryOutOfRange", &nLibraryOutOfRange);
    metadata.Branch("emptyLibraryRegion", &nEmptyRegion);
    metadata.Branch("sampledElectrons", &nSampledElectrons);
    metadata.Fill();
    metadata.Write();
    TNamed("signal_coordinates", "physical_strip").Write();
    TNamed("lengthUnit", "mm").Write();
    TNamed("timeUnit", "ns").Write();
    TNamed("energyUnit", "eV").Write();
    TNamed("shaped_waveform_source", "DLC 560 V; library n=1, tau=50 ns; 5 ns linear drift shift").Write();

    for (auto* tree : {&wave, &endpoint, &initial, &metadata})
        tree->SetDirectory(nullptr);
    output.Close();
    std::filesystem::rename(partialFile, outputFile);
    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::cout << "Sample-library acceptance: " << nSampledElectrons << " / " << nPrimary << '\n'
              << "Timing (event loop): " << elapsed << " s, drift: " << driftSeconds
              << " s, library and accumulation: " << sampleSeconds << " s\n"
              << "Done! Output written to " << outputFile << '\n';
    return 0;
} catch (const std::exception& error) {
    std::cerr << "Error: " << error.what() << '\n';
    return 1;
}
