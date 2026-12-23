// ============================================================
// microTPCsimulationtime.C — 在已有模拟波形上加入 event 全局时间晃动
//
// 每个 event 抽取一个 Uniform(0, jitterWidth) 时间偏移，同一 event 内
// waveforms 和 waveforms_conv 的所有 X/Y strip 使用同一个偏移。其他树和
// 真值不变，因此适合与原模拟做单变量对照。
// ============================================================

#include <TBranch.h>
#include <TFile.h>
#include <TKey.h>
#include <TObject.h>
#include <TRandom3.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

namespace {
using Waveforms = std::vector<std::vector<double>>;

std::vector<double> ShiftWaveform(const std::vector<double>& input,
                                  const double shiftBins) {
    std::vector<double> output(input.size(), 0.);
    for (size_t sample = 0; sample < output.size(); ++sample) {
        const double source = static_cast<double>(sample) - shiftBins;
        if (source < 0. || source > static_cast<double>(input.size() - 1))
            continue;
        const size_t lower = static_cast<size_t>(std::floor(source));
        const size_t upper = std::min(lower + 1, input.size() - 1);
        const double fraction = source - lower;
        output[sample] = (1. - fraction) * input[lower] + fraction * input[upper];
    }
    return output;
}

void ShiftAllWaveforms(Waveforms& waveforms, const double shiftBins) {
    for (auto& waveform : waveforms)
        waveform = ShiftWaveform(waveform, shiftBins);
}
} // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0]
                  << " <input-events.root> <output-events.root>"
                     " [jitter-width-ns=25] [seed=42]"
                  << std::endl;
        return 1;
    }

    const std::string inputFile = argv[1];
    const std::string outputFile = argv[2];
    const double jitterWidth = argc > 3 ? std::stod(argv[3]) : 25.;
    const unsigned int seed = argc > 4 ? std::stoul(argv[4]) : 42U;
    if (!std::isfinite(jitterWidth) || jitterWidth < 0.) {
        std::cerr << "Error: jitter width must be finite and non-negative."
                  << std::endl;
        return 1;
    }

    TFile input(inputFile.c_str(), "READ");
    auto* inputTree = input.Get<TTree>("tree");
    if (input.IsZombie() || !inputTree) {
        std::cerr << "Error: cannot read tree from " << inputFile << std::endl;
        return 1;
    }

    std::vector<double>* time = nullptr;
    Waveforms* waveforms = nullptr;
    Waveforms* waveformsConv = nullptr;
    if (inputTree->SetBranchAddress("t", &time) < 0 ||
        inputTree->SetBranchAddress("waveforms", &waveforms) < 0 ||
        inputTree->SetBranchAddress("waveforms_conv", &waveformsConv) < 0) {
        std::cerr << "Expected nested waveforms and waveforms_conv on the same time grid" << std::endl;
        return 1;
    }

    const auto outputParent = std::filesystem::path(outputFile).parent_path();
    if (!outputParent.empty())
        std::filesystem::create_directories(outputParent);
    TFile output(outputFile.c_str(), "CREATE");
    if (output.IsZombie()) {
        std::cerr << "Error: cannot create " << outputFile << std::endl;
        return 1;
    }

    output.cd();
    auto* outputTree = inputTree->CloneTree(0);
    double eventTimeOffset = 0.;
    outputTree->Branch("eventTimeOffset", &eventTimeOffset,
                       "eventTimeOffset/D");

    TRandom3 random(seed);
    for (Long64_t entry = 0; entry < inputTree->GetEntries(); ++entry) {
        inputTree->GetEntry(entry);
        if (!time || time->size() < 2 || !waveforms || !waveformsConv) {
            std::cerr << "Error: invalid waveform data at entry " << entry
                      << std::endl;
            return 1;
        }
        const double sampleInterval = time->at(1) - time->at(0);
        if (!std::isfinite(sampleInterval) || sampleInterval <= 0.) {
            std::cerr << "Error: invalid time axis at entry " << entry
                      << std::endl;
            return 1;
        }

        eventTimeOffset = jitterWidth > 0. ? random.Uniform(0., jitterWidth) : 0.;
        const double shiftBins = eventTimeOffset / sampleInterval;
        ShiftAllWaveforms(*waveforms, shiftBins);
        ShiftAllWaveforms(*waveformsConv, shiftBins);
        outputTree->Fill();

        if (entry % 1000 == 0)
            std::cout << "Processing " << entry << "/"
                      << inputTree->GetEntries() << std::endl;
    }
    outputTree->Write("tree", TObject::kOverwrite);

    // 除主波形树外，其余真值树和顶层对象原样复制。
    TIter next(input.GetListOfKeys());
    while (auto* key = static_cast<TKey*>(next())) {
        const std::string name = key->GetName();
        if (name == "tree" || name == "simulation_metadata")
            continue;
        output.cd();
        auto* object = key->ReadObj();
        object->Write(name.c_str());
        delete object;
    }

    if (auto* inputMetadata = input.Get<TTree>("simulation_metadata")) {
        output.cd();
        auto* metadata = inputMetadata->CloneTree(-1, "fast");
        double eventTimeJitterWidth = jitterWidth;
        std::string eventTimeJitterDistribution = "uniform_0_width";
        std::string eventTimeJitterSource = inputFile;
        metadata->Branch("eventTimeJitterWidth", &eventTimeJitterWidth)
            ->Fill();
        metadata->Branch("eventTimeJitterDistribution",
                         &eventTimeJitterDistribution)
            ->Fill();
        metadata->Branch("eventTimeJitterSource", &eventTimeJitterSource)
            ->Fill();
        metadata->Write("simulation_metadata", TObject::kOverwrite);
    }

    output.Close();
    input.Close();
    std::cout << "Done! Time-jittered waveforms written to " << outputFile
              << std::endl;
    return 0;
}
