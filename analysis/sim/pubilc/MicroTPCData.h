#pragma once

#include "../beamlib/include/Event/DataModel.h"

#include <TFile.h>
#include <TTree.h>

#include <stdexcept>

// 历史版参数树格式及读取，保留旧结果的字典支持；新版分析和比较宏不依赖此结构。
namespace MicroTPCResolution {
struct AnalysisSettings {
    int version = 2;
    bool complete = false;
    double sample_dt_ns = 0.;
    double adc_sigma = 0.;
    double waveform_scale = 0.;
    double strip_peak_cut = 0.;
    double pitch_mm = 0.;
    double reference_z_mm = 0.;
    double theta_deg = 0.;
    double phi_deg = 0.;
    int training_events = 0;
    int validation_events = 0;
    bool equal_area = false;
    int cluster_min_strips = 2;
    int cluster_min_layers = 3;
    int example_event_limit = 0;
    std::string source_events;
    std::string template_directory;
    std::string analysis_configuration;
    Long64_t strips_considered[2]{}, strips_accepted[2]{}, nnls_failures[2]{};
    unsigned long long noise_seed[2]{};
};

// 直接读取整条配置记录，不再逐项绑定成员。
// 要求：文件按历史参数树格式保存一条 settings 记录，且 complete=true。
inline AnalysisSettings ReadAnalysisSettings(TFile& file_in) {
    auto* t_settings = file_in.Get<TTree>("analysis_settings");
    if (!t_settings)
        throw std::runtime_error("Missing analysis settings object");
    AnalysisSettings* settings_entry = nullptr;
    if (t_settings->SetBranchAddress("settings", &settings_entry) < 0)
        throw std::runtime_error("Cannot bind analysis settings");
    if (t_settings->GetEntry(0) <= 0)
        throw std::runtime_error("Cannot read analysis settings");
    AnalysisSettings settings = *settings_entry;
    t_settings->ResetBranchAddresses();
    delete settings_entry;
    return settings;
}

} // namespace MicroTPCResolution
