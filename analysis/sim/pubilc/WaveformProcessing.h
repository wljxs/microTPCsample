#ifndef MICROTPC_SIM_WAVEFORM_PROCESSING_H
#define MICROTPC_SIM_WAVEFORM_PROCESSING_H

// 波形基础处理：模板读取、峰值、积分及卷积采样矩阵，不固定层数和原始采样网格。
#include "MatrixUtils.h"

#include <TSystem.h>

#include <string>

namespace SimAnalysis {
// 矩阵行对应时间、列对应层；幅度缩放和 Y 极性由读取参数 scale/is_flip_y 指定。
// 中心条模板没有增益和单位雪崩电子响应，相应字段留空。
struct TemplateData {
    std::vector<double> time;
    TMatrixD A[2], Aconv[2];
    TMatrixD Aunit[2], AunitConv[2];
    std::vector<double> gain;
};

// is_total=true 读取全条模板，false 读取 mean.C 选定的中心条模板。
// 从 first_layer 开始读取 layers 个文件；layers=0 时发现连续编号文件。
// scale 为幅度缩放，is_flip_y 控制 Y 反号。各层波形长度和时间网格须一致。
// 全条模板按 ne>0 生成，gain>0，平均响应=单位雪崩响应×gain；文件格式见 README。
inline TemplateData ReadMeanTemplates(const std::string& simulation_dir, int layers = 0,
                                      bool is_total = true, double scale = 4200., bool is_flip_y = true,
                                      int first_layer = 0) {
    TDirectory::TContext context;
    if (layers < 0 || first_layer < 0)
        throw std::runtime_error("Invalid template layer range");
    const std::string template_prefix =
        simulation_dir + (is_total ? "/mean_total/mean_total" : "/mean/mean");
    if (!layers) {
        while (!gSystem->AccessPathName(
                    (template_prefix + std::to_string(first_layer + layers) + ".root").c_str()))
            ++layers;
    }
    if (!layers)
        throw std::runtime_error("No mean template files: " + template_prefix +
                                 std::to_string(first_layer) + ".root");
    TemplateData templates;
    if (is_total)
        templates.gain.resize(layers);
    for (int i_layer = 0; i_layer < layers; ++i_layer) {
        const std::string file_path =
            template_prefix + std::to_string(first_layer + i_layer) + ".root";
        TFile file_in(file_path.c_str(), "READ");
        auto* t_mean = file_in.Get<TTree>(is_total ? "tree_mean_total" : "tree_mean");
        if (file_in.IsZombie() || !t_mean)
            throw std::runtime_error("Missing mean template tree: " + file_path);
        std::vector<double>* vec_time = nullptr;
        std::vector<double>* vec_mean[2]{};
        std::vector<double>* vec_conv[2]{};
        std::vector<double>* vec_unit[2]{};
        std::vector<double>* vec_unit_conv[2]{};
        double gain_value = 0.;
        t_mean->SetBranchAddress("t", &vec_time);
        t_mean->SetBranchAddress(is_total ? "sigx_raw" : "sigzero_ori", &vec_mean[0]);
        t_mean->SetBranchAddress(is_total ? "sigy_raw" : "sigy_ori", &vec_mean[1]);
        t_mean->SetBranchAddress(is_total ? "sigx_conv" : "sigzero", &vec_conv[0]);
        t_mean->SetBranchAddress(is_total ? "sigy_conv" : "sigy", &vec_conv[1]);
        if (is_total) {
            t_mean->SetBranchAddress("unitx_raw", &vec_unit[0]);
            t_mean->SetBranchAddress("unity_raw", &vec_unit[1]);
            t_mean->SetBranchAddress("unitx_conv", &vec_unit_conv[0]);
            t_mean->SetBranchAddress("unity_conv", &vec_unit_conv[1]);
            t_mean->SetBranchAddress("mean_gain", &gain_value);
        }
        if (t_mean->GetEntry(0) <= 0)
            throw std::runtime_error("Cannot read mean template: " + file_path);
        if (!i_layer) {
            templates.time = *vec_time;
            for (int i_axis = 0; i_axis < 2; ++i_axis) {
                templates.A[i_axis].ResizeTo(vec_time->size(), layers);
                templates.Aconv[i_axis].ResizeTo(vec_time->size(), layers);
                if (is_total) {
                    templates.Aunit[i_axis].ResizeTo(vec_time->size(), layers);
                    templates.AunitConv[i_axis].ResizeTo(vec_time->size(), layers);
                }
            }
        } else if (templates.time != *vec_time)
            throw std::runtime_error("Inconsistent mean template time grid: " + file_path);
        if (is_total)
            templates.gain[i_layer] = gain_value;
        for (int i_axis = 0; i_axis < 2; ++i_axis) {
            const double amp_factor = scale * (i_axis == 1 && is_flip_y ? -1. : 1.);
            for (int i_t = 0; i_t < int(templates.time.size()); ++i_t) {
                templates.A[i_axis](i_t, i_layer) = vec_mean[i_axis]->at(i_t) * amp_factor;
                templates.Aconv[i_axis](i_t, i_layer) = vec_conv[i_axis]->at(i_t) * amp_factor;
                if (is_total) {
                    templates.Aunit[i_axis](i_t, i_layer) = vec_unit[i_axis]->at(i_t) * amp_factor;
                    templates.AunitConv[i_axis](i_t, i_layer) =
                        vec_unit_conv[i_axis]->at(i_t) * amp_factor;
                }
            }
        }
    }
    return templates;
}

// 返回带符号的最大采样值，不取绝对值；波形极性和基线由调用者处理。
// 要求：waveform 指向 samples>=1 个有限采样值。
inline double WaveformPeak(const double* waveform, size_t samples) {
    return *std::max_element(waveform, waveform + samples);
}

inline double WaveformPeak(const TVectorD& vec_waveform) {
    return WaveformPeak(vec_waveform.GetMatrixArray(), vec_waveform.GetNrows());
}

inline double WaveformPeak(const std::vector<double>& vec_waveform) {
    return WaveformPeak(vec_waveform.data(), vec_waveform.size());
}

// 等间隔矩形积分 sum(sample_dt*sample)，保留符号，端点与其他采样点权重相同。
// 保持整形研究原有累加顺序，不改成梯形积分。
// 要求：waveform 指向 samples>=1 个有限采样值，sample_dt 有限且大于零，积分结果可表示。
inline double WaveformIntegral(const double* waveform, size_t samples, double sample_dt) {
    double integral = 0.;
    for (size_t i_sample = 0; i_sample < samples; ++i_sample) {
        integral += sample_dt * waveform[i_sample];
    }
    return integral;
}

inline double WaveformIntegral(const TVectorD& vec_waveform, double sample_dt) {
    return WaveformIntegral(vec_waveform.GetMatrixArray(), vec_waveform.GetNrows(), sample_dt);
}

inline double WaveformIntegral(const std::vector<double>& vec_waveform, double sample_dt) {
    return WaveformIntegral(vec_waveform.data(), vec_waveform.size(), sample_dt);
}

// kernel 定义在原始时间网格上；离散卷积包含积分步长 raw_dt。
// 要求：kernel 非空且有限，raw_dt 有限且大于零，sample_dt 有限且>=raw_dt 且为 raw_dt 的整数倍，单位均为 ns。
inline TMatrixD BuildSamplingResponse(const std::vector<double>& vec_kernel, double raw_dt,
                                      double sample_dt) {
    int step = std::lround(sample_dt / raw_dt);
    int n_samples = (int(vec_kernel.size()) - 1) / step + 1;
    TMatrixD mat_h(n_samples, vec_kernel.size());
    for (int i_t = 0; i_t < n_samples; ++i_t)
        for (int j_t = 0; j_t <= i_t * step; ++j_t)
            mat_h(i_t, j_t) = raw_dt * vec_kernel[i_t * step - j_t];
    return mat_h;
}
} // namespace SimAnalysis
#endif
