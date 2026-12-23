#include <TFile.h>
#include <TNamed.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

#include "Garfield/ComponentComsol.hh"
#include "Garfield/Medium.hh"
#include "Garfield/MediumMagboltz.hh"

#include "Config.h"

using namespace Garfield;

int main(int argc, char* argv[]) {
    const std::string configFile = argc >= 2
        ? argv[1] : "config/reference/original/experiment_apv25.jsonc";
    if (!std::filesystem::is_regular_file(configFile)) {
        std::cerr << "Missing experiment configuration: " << configFile << std::endl;
        return 1;
    }
    Config config = ReadConfig(configFile);

    constexpr int nStrips = 20;
    constexpr double zBottom = 0.01; // cm
    constexpr double cmToMm = 10.;
    const double z0 = config.simulation.gap;
    const double zMid = 0.5 * z0;

    if (config.simulation.pitch <= 0. || z0 <= zBottom ||
        config.simulation.sampleInterval <= 0. ||
        config.electronics.sampleInterval <= 0. || config.totalTime <= 0.) {
        std::cerr << "Error: invalid experiment response configuration."
                  << std::endl;
        return 1;
    }

    MediumMagboltz gas;
    if (!gas.LoadGasFile(config.simulation.detectorDir + "/" +
                         config.simulation.gasFile)) {
        std::cerr << "Error: cannot load gas file." << std::endl;
        return 1;
    }
    gas.SetMaxElectronEnergy(200.);

    ComponentComsol fm;
    if (!fm.Initialise(
            (config.simulation.detectorDir + "/mesh.mphtxt").c_str(),
            (config.simulation.detectorDir + "/mplist.txt").c_str(),
            (config.simulation.detectorDir + "/" +
             config.simulation.fieldFile).c_str(),
            "mm")) {
        std::cerr << "Error: cannot initialise the COMSOL field." << std::endl;
        return 1;
    }
    fm.EnablePeriodicityX();
    fm.EnablePeriodicityY();
    fm.SetGas(&gas);

    double ex = 0., ey = 0., ez = 0.;
    double vx = 0., vy = 0., vz = 0.;
    int fieldStatus = 0;
    Medium* medium = nullptr;
    fm.ElectricField(0.5 * nStrips * config.simulation.pitch,
                     0.5 * nStrips * config.simulation.pitch, zMid,
                     ex, ey, ez, medium, fieldStatus);
    if (fieldStatus != 0 || medium != &gas ||
        !gas.ElectronVelocity(ex, ey, ez, 0., 0., 0., vx, vy, vz)) {
        std::cerr << "Error: cannot calculate the drift velocity at the "
                     "center of the drift region."
                  << std::endl;
        return 1;
    }

    const double driftVelocity = std::abs(vz); // cm/ns
    const double dz = driftVelocity * config.electronics.sampleInterval;
    if (dz <= 0.) {
        std::cerr << "Error: the z drift velocity is zero." << std::endl;
        return 1;
    }

    std::vector<double> tierLower;
    std::vector<double> tierUpper;
    std::vector<double> tierCenter;
    for (unsigned int tier = 0; tier * dz < z0; ++tier) {
        const double lower = std::max(zBottom, tier * dz);
        const double upper = std::min((tier + 1) * dz, z0);
        if (upper > lower) {
            tierLower.push_back(lower * cmToMm);
            tierUpper.push_back(upper * cmToMm);
            tierCenter.push_back(0.5 * (lower + upper) * cmToMm);
        }
    }
    if (tierCenter.empty()) {
        std::cerr << "Error: no response tiers were generated." << std::endl;
        return 1;
    }

    std::filesystem::create_directories(config.outputDir);
    const std::string outputFile = config.outputDir + "/events.root";
    TFile output(outputFile.c_str(), "CREATE");
    if (output.IsZombie()) {
        std::cerr << "Error: cannot create " << outputFile << std::endl;
        return 1;
    }

    double metadataDriftVelocity = driftVelocity * cmToMm; // mm/ns
    double metadataDz = dz * cmToMm;
    double metadataGap = config.simulation.gap * cmToMm;
    double metadataPitch = config.simulation.pitch * cmToMm;
    int metadataNStrips = nStrips;
    TTree metadata("simulation_metadata", "Experiment response configuration");
    metadata.Branch("detectorDir", &config.simulation.detectorDir);
    metadata.Branch("gasFile", &config.simulation.gasFile);
    metadata.Branch("fieldFile", &config.simulation.fieldFile);
    metadata.Branch("simulationSampleInterval",
                    &config.simulation.sampleInterval);
    metadata.Branch("electronicsSampleInterval",
                    &config.electronics.sampleInterval);
    metadata.Branch("totalTime", &config.totalTime);
    metadata.Branch("outputDir", &config.outputDir);
    metadata.Branch("gap", &metadataGap);
    metadata.Branch("pitch", &metadataPitch);
    metadata.Branch("nStrips", &metadataNStrips);
    metadata.Branch("driftVelocity", &metadataDriftVelocity);
    metadata.Branch("dz", &metadataDz);
    metadata.Branch("tierLower", &tierLower);
    metadata.Branch("tierUpper", &tierUpper);
    metadata.Branch("tierCenter", &tierCenter);
    metadata.Fill();
    metadata.Write();

    TNamed lengthUnit("lengthUnit", "mm");
    TNamed timeUnit("timeUnit", "ns");
    lengthUnit.Write();
    timeUnit.Write();
    output.Close();

    std::cout << "Drift velocity z: " << metadataDriftVelocity << " mm/ns\n"
              << "Tier thickness: " << metadataDz << " mm\n"
              << "Number of tiers: " << tierCenter.size() << "\n"
              << "Output written to " << outputFile << std::endl;
    return 0;
}
