#ifndef MICROTPC_CONFIG_H
#define MICROTPC_CONFIG_H

#include <TFile.h>
#include <TNamed.h>

#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

struct Simulation {
    int runid = 0;
    unsigned int nEvents = 5000;
    std::string detectorDir = "microTPC5mmone"; // 探测器网格和电场文件所在目录
    std::string gasFile = "ar_45_cf4_40_co2_15100-100000.gas"; // 气体文件，相对于 detectorDir
    std::string fieldFile = "field.txt"; // 电场文件，相对于 detectorDir
    double theta = 20.;            // 极角，单位 degree
    double phi = 90.;              // 方位角，单位 degree
    unsigned int seed = 42;
    std::string mode = "uniform";  // 入射位置模式："center" 或 "uniform"
    double uniformPitchSpan = 1.;  // uniform 总抽样宽度，单位 pitch
    bool deltaElectron = false;    // 是否启用 delta 电子输运
    double sampleInterval = 5.;    // 模拟波形采样间隔，单位 ns
    double pitch = 0.04;           // 读出通道间距，单位 cm
    double gap = 0.5;              // 漂移区上边界z坐标，单位 cm
};

struct ShaperComponent {
    unsigned int n = 1;
    double tau = 50.;              // ns
    double weight = 1.;
};

struct Electronics {
    unsigned int n = 1;            // 成形阶数
    double tau = 50.;              // 成形时间常数，单位 ns
    double sampleInterval = 25.;   // 电子学采样间隔，单位 ns
    std::vector<ShaperComponent> shapers; // 非空时使用加权成形函数
};

struct Config {
    std::string outputDir = "result/default";
    double totalTime = 700.;       // 波形总时间，单位 ns
    Simulation simulation;
    Electronics electronics;
};

inline Config ReadConfig(const std::string& filename) {
    Config config;
    std::ifstream file(filename);
    if (!file) {
        std::cout << "Config file " << filename
                  << " not found; using default values." << std::endl;
        return config;
    }

    // 最后一个 true 表示允许配置文件中使用注释。
    const nlohmann::json j = nlohmann::json::parse(
        file, nullptr, true, true);
    config.outputDir = j.value("outputDir", config.outputDir);
    config.totalTime = j.value("totalTime", config.totalTime);

    if (j.contains("simulation")) {
        const auto& simulation = j["simulation"];
        config.simulation.runid = simulation.value("runid", config.simulation.runid);
        config.simulation.nEvents = simulation.value("nEvents", config.simulation.nEvents);
        config.simulation.detectorDir = simulation.value(
            "detectorDir", config.simulation.detectorDir);
        config.simulation.gasFile = simulation.value(
            "gasFile", config.simulation.gasFile);
        config.simulation.fieldFile = simulation.value(
            "fieldFile", config.simulation.fieldFile);
        config.simulation.theta = simulation.value("theta", config.simulation.theta);
        config.simulation.phi = simulation.value("phi", config.simulation.phi);
        config.simulation.seed = simulation.value("seed", config.simulation.seed);
        config.simulation.mode = simulation.value("mode", config.simulation.mode);
        config.simulation.uniformPitchSpan = simulation.value(
            "uniformPitchSpan", config.simulation.uniformPitchSpan);
        config.simulation.deltaElectron = simulation.value(
            "deltaElectron", config.simulation.deltaElectron);
        config.simulation.sampleInterval = simulation.value(
            "sampleInterval", config.simulation.sampleInterval);
        config.simulation.pitch = simulation.value("pitch", config.simulation.pitch);
        config.simulation.gap = simulation.value("gap", config.simulation.gap);
    }

    if (j.contains("electronics")) {
        const auto& electronics = j["electronics"];
        config.electronics.n = electronics.value("n", config.electronics.n);
        config.electronics.tau = electronics.value("tau", config.electronics.tau);
        config.electronics.sampleInterval = electronics.value(
            "sampleInterval", config.electronics.sampleInterval);
        if (electronics.contains("shapers") &&
            electronics["shapers"].is_array()) {
            config.electronics.shapers.clear();
            for (const auto& item : electronics["shapers"]) {
                ShaperComponent component;
                component.n = item.value("n", component.n);
                component.tau = item.value("tau", component.tau);
                component.weight = item.value("weight", component.weight);
                config.electronics.shapers.push_back(component);
            }
        }
    }

    return config;
}

inline nlohmann::json ConfigToJson(const Config& config) {
    nlohmann::json shapers = nlohmann::json::array();
    for (const auto& component : config.electronics.shapers) {
        shapers.push_back({
            {"n", component.n},
            {"tau", component.tau},
            {"weight", component.weight}
        });
    }
    nlohmann::json electronics = {
        {"n", config.electronics.n},
        {"tau", config.electronics.tau},
        {"sampleInterval", config.electronics.sampleInterval}
    };
    if (!shapers.empty())
        electronics["shapers"] = shapers;

    return {
        {"outputDir", config.outputDir},
        {"totalTime", config.totalTime},
        {"simulation", {
            {"runid", config.simulation.runid},
            {"nEvents", config.simulation.nEvents},
            {"detectorDir", config.simulation.detectorDir},
            {"gasFile", config.simulation.gasFile},
            {"fieldFile", config.simulation.fieldFile},
            {"theta", config.simulation.theta},
            {"phi", config.simulation.phi},
            {"seed", config.simulation.seed},
            {"mode", config.simulation.mode},
            {"uniformPitchSpan", config.simulation.uniformPitchSpan},
            {"deltaElectron", config.simulation.deltaElectron},
            {"sampleInterval", config.simulation.sampleInterval},
            {"pitch", config.simulation.pitch},
            {"gap", config.simulation.gap}
        }},
        {"electronics", electronics}
    };
}

inline void WriteRootMetadata(TFile& file, const nlohmann::json& data) {
    if (!file.cd())
        throw std::runtime_error("Cannot select ROOT file for metadata");
    TNamed("metadata_json", data.dump(2).c_str()).Write();
}

inline nlohmann::json ReadRootMetadata(TFile& file) {
    auto* meta = file.Get<TNamed>("metadata_json");
    if (!meta)
        throw std::runtime_error(std::string("Missing metadata_json in ") + file.GetName());
    return nlohmann::json::parse(meta->GetTitle());
}

#endif
