#pragma once

// 五层、5 ns 原始模拟波形的模板、整形响应和残差计算；文件与分支由各宏管理。
#include "WaveformProcessing.h"

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace SimWaveform {
using namespace SimAnalysis;
// 以下常量按模拟网格约定固定，名称沿用对外接口。
constexpr int nLayers = 5;
constexpr int nRawPoints = 140;
constexpr double rawDt = 5.;
constexpr double rawDuration = nRawPoints * rawDt;
constexpr double waveformScale = 4200.;
constexpr double adcSigmaDefault = 5.;
constexpr double adcVariance = adcSigmaDefault * adcSigmaDefault;
constexpr unsigned long long noiseSeed = 20261016;

enum Direction { X, Y };
enum NoiseCase { NoADC, WithADC };

using LayerCharges = std::array<double, nLayers>;
using NegativeLayers = std::array<bool, nLayers>;

// 核分量阶数 n，时间参数 tau [ns]，无量纲权重 weight；达峰时间为 n*tau。
struct Component {
    int n;
    double tau, weight;
};

inline const std::vector<Component> baselineComponents{
    {1, 64.9575835591, .456068652987}, {2, 10.6229493583, .543931347013}};

struct ShapingSetting {
    double sampleDt; // ADC 采样间隔，ns。
    std::vector<Component> components;
    std::string name;
};

// 设整形后的采样点数为 N，方向 d=0/1 分别表示 X/Y：
// H：N×140，将一条原始波形做电子学卷积和采样，observed = H * raw；X/Y 共用。
// A[d]：N×5，每列为一层的整形采样响应，由 H * templates.A[d] 得到；
//       A[d] * 五层电荷给出预计观测波形，用于反推各层电荷。
// Vwave[d]：N×N，整形采样后的波形残差协方差；是否加入 ADC 方差由调用者决定。
// M[d]：5×N，GLS 电荷重建矩阵，五层重建电荷 = M[d] * observed。
struct ResponseModel {
    ShapingSetting setting;
    std::vector<double> kernel;
    TMatrixD H, A[2], Vwave[2], M[2];
};

// 预整形波形的 ADC 采样矩阵，行对应采样时刻，列对应 5 ns 波形格点。
inline TMatrixD BuildShapedSampling(double sample_dt) {
    const int stride = std::lround(sample_dt / rawDt);
    if (stride < 1 || stride > nRawPoints || std::abs(sample_dt - stride * rawDt) > 1e-9)
        throw std::runtime_error("Sampling interval must be an integer multiple of the shaped waveform step");
    TMatrixD mat_sampling((nRawPoints - 1) / stride + 1, nRawPoints);
    for (int i_bin = 0; i_bin < mat_sampling.GetNrows(); ++i_bin)
        mat_sampling(i_bin, stride * i_bin) = 1.;
    return mat_sampling;
}

// 要求：模板为 140×5、5 ns 原始网格；sample_dt 为 5 ns 的正整数倍且不超过 700 ns。
// components 非空，n>=1、tau 有限且大于零、weight 有限，核采样值有限。
inline ResponseModel BuildResponse(const ShapingSetting& setting, const TemplateData& templates) {
    ResponseModel response;
    response.setting = setting;
    response.kernel.resize(nRawPoints);
    // t<=0 时响应为零；直接使用配置定义的核幅度。
    for (int i_t = 1; i_t < nRawPoints; ++i_t) {
        double t = i_t * rawDt;
        for (const auto& component : setting.components)
            response.kernel[i_t] += component.weight * std::exp(component.n) *
                                    std::pow(t / (component.n * component.tau), component.n) *
                                    std::exp(-t / component.tau);
    }
    // 采样点数取整形采样矩阵的行数。
    const TMatrixD mat_sampling_response = BuildSamplingResponse(response.kernel, rawDt, setting.sampleDt);
    response.H.ResizeTo(mat_sampling_response);
    response.H = mat_sampling_response;
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        response.A[i_axis].ResizeTo(response.H.GetNrows(), nLayers);
        response.A[i_axis] = response.H * templates.A[i_axis];
    }
    return response;
}

// 读取前 n_events 个事件：全条波形和减去逐层雪崩真值加权的单位响应。
// 返回矩阵每行一个事件、每列一个原始采样点；读取完成后解除本阶段的分支绑定。
// 要求：有效事件树含 types/waveforms/tier_avalanche_ne，2<=n_events<=事件总数，scale 有限。
// types 与 waveforms 条数一致，方向为 0/1，每条 140 点，雪崩真值为五层；模板单位响应为 140×5。
inline std::array<TMatrixD, 2> ReadWaveformResiduals(TTree* tree, const TemplateData& templates,
                                                     int n_events, double scale = waveformScale) {
    std::vector<int>* vec_types = nullptr;
    std::vector<std::vector<double>>* vec_waveforms = nullptr;
    std::vector<Long64_t>* vec_avalanche = nullptr;
    tree->SetBranchStatus("*", 0);
    for (const char* branch_name : {"types", "waveforms", "tier_avalanche_ne"}) {
        tree->SetBranchStatus(branch_name, 1);
    }
    tree->SetBranchAddress("types", &vec_types);
    tree->SetBranchAddress("waveforms", &vec_waveforms);
    tree->SetBranchAddress("tier_avalanche_ne", &vec_avalanche);
    std::array<TMatrixD, 2> mat_residual{TMatrixD(n_events, nRawPoints),
                                         TMatrixD(n_events, nRawPoints)};
    TVectorD vec_waveform[2] = {TVectorD(nRawPoints), TVectorD(nRawPoints)};
    for (int i_entry = 0; i_entry < n_events; ++i_entry) {
        if (tree->GetEntry(i_entry) <= 0)
            throw std::runtime_error("Cannot read waveform event");
        for (auto& vec_wave : vec_waveform)
            vec_wave.Zero();
        for (size_t i_strip = 0; i_strip < vec_types->size(); ++i_strip) {
            const int i_axis = vec_types->at(i_strip);
            for (int i_t = 0; i_t < nRawPoints; ++i_t)
                vec_waveform[i_axis](i_t) += vec_waveforms->at(i_strip)[i_t] * scale *
                                             (i_axis ? -1. : 1.);
        }
        for (int i_axis = 0; i_axis < 2; ++i_axis)
            for (int i_t = 0; i_t < nRawPoints; ++i_t) {
                mat_residual[i_axis](i_entry, i_t) = vec_waveform[i_axis](i_t);
                for (int i_layer = 0; i_layer < nLayers; ++i_layer)
                    mat_residual[i_axis](i_entry, i_t) -=
                        templates.Aunit[i_axis](i_t, i_layer) * vec_avalanche->at(i_layer);
            }
    }
    // 此函数只负责残差读取阶段；下一阶段由调用者绑定自己的分支变量。
    tree->ResetBranchAddresses();
    delete vec_types;
    delete vec_waveforms;
    delete vec_avalanche;
    return mat_residual;
}

// 多组整形研究复用同一份残差；单组分析可直接读取残差后显式构造 V。
// 要求：输入树和模板满足 ReadWaveformResiduals 约定，每个 model.H 为相应的整形采样矩阵。
inline std::array<TMatrixD, 2> EstimateWaveformCovariance(TTree* tree, const TemplateData& templates,
                                                          std::vector<ResponseModel>& models,
                                                          double scale = waveformScale) {
    auto mat_residual = ReadWaveformResiduals(tree, templates, tree->GetEntries(), scale);
    // 先整形各残差样本，再统计协方差，保持已有数值顺序。
    for (auto& response : models)
        for (int i_axis = 0; i_axis < 2; ++i_axis) {
            const TMatrixD mat_v_wave =
                Covariance(mat_residual[i_axis] * TMatrixD(TMatrixD::kTransposed, response.H));
            response.Vwave[i_axis].ResizeTo(mat_v_wave);
            response.Vwave[i_axis] = mat_v_wave;
        }
    return mat_residual;
}

} // namespace SimWaveform
