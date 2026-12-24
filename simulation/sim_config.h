#ifndef MICROTPC_SIM_CONFIG_H
#define MICROTPC_SIM_CONFIG_H

#include <TFile.h>
#include <TNamed.h>

#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

namespace sim_config {

// 全项目默认长度单位为 mm；Garfield++ 接口使用 cm，统一经以下换算函数转换。
inline constexpr double kMmToCm = 0.1;
inline constexpr double kCmToMm = 10.0;

inline constexpr double mm_to_cm(double val_mm) { return val_mm * kMmToCm; }
inline constexpr double cm_to_mm(double val_cm) { return val_cm * kCmToMm; }

// 运行时配置结构体（字段与 JSON 键名保持 1 对 1 一致；默认单位：mm、ns、deg、fC）。
struct SimulationParams {
    int run_id = 0;
    unsigned int n_events = 5000;
    std::string detector_dir = "microTPC5mmsmall_dlc"; // 探测器网格和电场文件所在目录
    std::string gas_file = "ar_45_cf4_40_co2_15100-100000.gas"; // 气体文件，相对 detector_dir
    std::string field_file = "dlc560.txt";             // 电场文件，相对 detector_dir
    double theta = 20.0;                               // 极角（deg）
    double phi = 90.0;                                 // 方位角（deg）
    unsigned int seed = 42;
    std::string mode = "uniform";                      // 入射位置模式："center" 或 "uniform"
    double uniform_pitch_span = 1.0;                   // uniform 抽样宽度（以 pitch 为单位）
    bool use_delta_electron = false;                   // 是否启用 delta 电子输运
    double sample_interval = 0.5;                      // 原始电流采样间隔（ns）
    double pitch = 0.4;                                // 读出条间距（mm）
    double gap = 5.0;                                  // 漂移区上边界 z（mm）
};

struct ShaperComponent {
    unsigned int n = 1;
    double tau = 50.0; // ns
    double weight = 1.0;
};

struct ElectronicsParams {
    unsigned int n = 1;                  // 成形阶数
    double tau = 50.0;                   // 成形时间常数（ns）
    double sample_interval = 25.0;       // 电子学采样间隔（ns）
    std::vector<ShaperComponent> shapers; // 非空时使用加权成形函数
};

struct SimConfig {
    std::string output_dir = "result/default";
    double total_time = 700.0; // 波形总时间窗（ns）
    SimulationParams simulation;
    ElectronicsParams electronics;
};

inline SimConfig read_sim_config(const std::string& filename) {
    SimConfig cfg;
    std::ifstream file_in(filename);
    if (!file_in) {
        std::cout << "Config file " << filename << " not found; using default values.\n";
        return cfg;
    }

    // 允许配置文件中使用 JSONC 注释。
    const nlohmann::json j = nlohmann::json::parse(file_in, nullptr, true, true);
    cfg.output_dir = j.value("output_dir", cfg.output_dir);
    cfg.total_time = j.value("total_time", cfg.total_time);

    if (j.contains("simulation")) {
        const auto& sim = j["simulation"];
        cfg.simulation.run_id = sim.value("run_id", cfg.simulation.run_id);
        cfg.simulation.n_events = sim.value("n_events", cfg.simulation.n_events);
        cfg.simulation.detector_dir = sim.value("detector_dir", cfg.simulation.detector_dir);
        cfg.simulation.gas_file = sim.value("gas_file", cfg.simulation.gas_file);
        cfg.simulation.field_file = sim.value("field_file", cfg.simulation.field_file);
        cfg.simulation.theta = sim.value("theta", cfg.simulation.theta);
        cfg.simulation.phi = sim.value("phi", cfg.simulation.phi);
        cfg.simulation.seed = sim.value("seed", cfg.simulation.seed);
        cfg.simulation.mode = sim.value("mode", cfg.simulation.mode);
        cfg.simulation.uniform_pitch_span = sim.value("uniform_pitch_span", cfg.simulation.uniform_pitch_span);
        cfg.simulation.use_delta_electron = sim.value("use_delta_electron", cfg.simulation.use_delta_electron);
        cfg.simulation.sample_interval = sim.value("sample_interval", cfg.simulation.sample_interval);
        cfg.simulation.pitch = sim.value("pitch", cfg.simulation.pitch);
        cfg.simulation.gap = sim.value("gap", cfg.simulation.gap);
    }

    if (j.contains("electronics")) {
        const auto& elec = j["electronics"];
        cfg.electronics.n = elec.value("n", cfg.electronics.n);
        cfg.electronics.tau = elec.value("tau", cfg.electronics.tau);
        cfg.electronics.sample_interval = elec.value("sample_interval", cfg.electronics.sample_interval);
        if (elec.contains("shapers") && elec["shapers"].is_array()) {
            cfg.electronics.shapers.clear();
            for (const auto& item : elec["shapers"]) {
                ShaperComponent comp;
                comp.n = item.value("n", comp.n);
                comp.tau = item.value("tau", comp.tau);
                comp.weight = item.value("weight", comp.weight);
                cfg.electronics.shapers.push_back(comp);
            }
        }
    }

    return cfg;
}

inline nlohmann::json sim_config_to_json(const SimConfig& cfg) {
    nlohmann::json shapers = nlohmann::json::array();
    for (const auto& comp : cfg.electronics.shapers) {
        shapers.push_back({{"n", comp.n}, {"tau", comp.tau}, {"weight", comp.weight}});
    }
    nlohmann::json elec = {
        {"n", cfg.electronics.n},
        {"tau", cfg.electronics.tau},
        {"sample_interval", cfg.electronics.sample_interval}
    };
    if (!shapers.empty())
        elec["shapers"] = shapers;

    return {
        {"output_dir", cfg.output_dir},
        {"total_time", cfg.total_time},
        {"simulation", {
            {"run_id", cfg.simulation.run_id},
            {"n_events", cfg.simulation.n_events},
            {"detector_dir", cfg.simulation.detector_dir},
            {"gas_file", cfg.simulation.gas_file},
            {"field_file", cfg.simulation.field_file},
            {"theta", cfg.simulation.theta},
            {"phi", cfg.simulation.phi},
            {"seed", cfg.simulation.seed},
            {"mode", cfg.simulation.mode},
            {"uniform_pitch_span", cfg.simulation.uniform_pitch_span},
            {"use_delta_electron", cfg.simulation.use_delta_electron},
            {"sample_interval", cfg.simulation.sample_interval},
            {"pitch", cfg.simulation.pitch},
            {"gap", cfg.simulation.gap}
        }},
        {"electronics", elec}
    };
}

inline void write_root_metadata(TFile& file_out, const nlohmann::json& data) {
    if (!file_out.cd())
        throw std::runtime_error("Cannot select ROOT file for metadata");
    TNamed("metadata_json", data.dump(2).c_str()).Write();
}

inline nlohmann::json read_root_metadata(TFile& file_in) {
    auto* meta = file_in.Get<TNamed>("metadata_json");
    if (!meta)
        throw std::runtime_error(std::string("Missing metadata_json in ") + file_in.GetName());
    return nlohmann::json::parse(meta->GetTitle());
}

}  // namespace sim_config

#endif
