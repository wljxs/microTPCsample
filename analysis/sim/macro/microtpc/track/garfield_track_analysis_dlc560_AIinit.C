/*
 * 模拟 microTPC：一份配置、一组电子学、四种层位置方法、两种径迹拟合。
 * 前三种方法按 garfield_track_analysis.C 保存有效单簇；第四种保存电离位置重心。
 * 前半事件统计层位置误差，后半验证。
 * 位置 method：0=GLS 保留负值，1=GLS 截零，2=NNLS，3=电离位置的雪崩电子数加权重心。
 * 径迹 fit：0=完整位置协方差，1=L/Q 扩散权重；只保留基准的一套均值处理结果。
 * 位置 mm、时间 ns；Y 波形反号，乘 waveformScale 后整形采样，再加独立 ADC 噪声。
 */
#include <Rtypes.h>
// clang-format off
R__ADD_INCLUDE_PATH(analysis/sim/beamlib/include)
R__ADD_INCLUDE_PATH(analysis/sim/beamlib/include/Algorithm)
R__LOAD_LIBRARY(analysis/sim/beamlib/build/libBeamAnalysisLib.so)
// clang-format on
#include "../../../beamlib/include/Algorithm/AnalysisUtils.h"
#include "../../../beamlib/include/Algorithm/DeconvCuts.h"
#include "../../../beamlib/include/Algorithm/WaveformAnalysis.h"
#include "../../../pubilc/SimulationResponse.h"
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TTree.h>
#include <array>
#include <fstream>
#include <iostream>
#include <nlohmann/json.hpp>
#include <random>

namespace {
constexpr int kWaveformMethods = 3, kMethods = 4;
// 字段名与 JSON 配置键名一一对应，保持现有命名以便直接解析。
struct AnalysisConfig {
    std::string inputFile, templateDirectory, outputFile;
    int nEvents = 10000;
    double peakCut = 0.;
    double waveformScale = SimWaveform::waveformScale;
    double adcSigma = SimWaveform::adcSigmaDefault;
    std::array<unsigned long long, 2> noiseSeed{20261019, 20261020};
    SimWaveform::ShapingSetting electronics;
    DeconvCuts cuts;
};

// 要求：配置字段齐全且类型匹配；nEvents>=0（0 读全部），peakCut/adcSigma 有限且非负，
// waveformScale 有限且为正，clusterMinTierCharge 在 1～5；电子学参数满足 BuildResponse 约定。
AnalysisConfig read_config(const char* config_file) {
    std::ifstream file_in(config_file);
    if (!file_in)
        throw std::runtime_error(std::string("Cannot open config: ") + config_file);
    const auto json = nlohmann::json::parse(file_in, nullptr, true, true);
    AnalysisConfig config;
    config.inputFile = json.at("inputFile").get<std::string>();
    config.templateDirectory = json.at("templateDirectory").get<std::string>();
    config.outputFile = json.at("outputFile").get<std::string>();
    config.nEvents = json.value("nEvents", config.nEvents);
    config.peakCut = json.value("peakCut", config.peakCut);
    config.waveformScale = json.value("waveformScale", config.waveformScale);
    config.adcSigma = json.value("adcSigma", config.adcSigma);
    config.noiseSeed = json.value("noiseSeed", config.noiseSeed);
    config.cuts.clusterMinEnergy[0] = config.cuts.clusterMinEnergy[1] = 0;
    config.cuts.clusterMinMaxAmp = 0;
    config.cuts.LoadFromJson(json);
    const auto& setting = json.at("electronics");
    config.electronics.sampleDt = setting.at("sampleInterval").get<double>();
    for (const auto& component : setting.at("components"))
        config.electronics.components.push_back({component.at("n").get<int>(), component.at("tau").get<double>(),
                                                component.at("weight").get<double>()});
    return config;
}
} // namespace

// 要求：输入使用 physical_strip 坐标；五层、140 点、5 ns 网格，总时长 700 ns。
// metadata 含五层 tierLower/tierUpper/tierCenter；tree3 的 event 唯一，位置和 avalanche_ne 向量一一对应。
// 初始电离位置单位 mm，avalanche_ne 为实际参与波形的非负雪崩电子数；pitch/gap 有限且为正。
// 预整形输入为 n=1、τ=50 ns 的 waveforms_conv，模板也使用同口径的已整形响应。
// 事件分支及模板格式见同目录 README；实际读取至少四个事件，前半用于协方差统计。
void garfield_track_analysis_dlc560_AIinit(const char* config_file) {
    using namespace SimAnalysis;
    using SimWaveform::nLayers;
    using SimWaveform::nRawPoints;
    // ===== 1. 读取配置、几何、模板和事件分支 =====
    AnalysisConfig config = read_config(config_file);

    // 读取几何；位置单位 mm，reference_z 取漂移间隙中面。
    TFile file_in(config.inputFile.c_str(), "READ");
    auto* t_tree = file_in.Get<TTree>("tree");
    auto* t_tree3 = file_in.Get<TTree>("tree3");
    auto* t_metadata = file_in.Get<TTree>("simulation_metadata");
    if (file_in.IsZombie() || !t_tree || !t_tree3 || !t_metadata)
        throw std::runtime_error("Missing events or simulation metadata");
    std::vector<double>* vec_centers = nullptr;
    std::vector<double>* vec_lower = nullptr;
    std::vector<double>* vec_upper = nullptr;
    double pitch = 0., gap = 0., theta = 0., phi = 0.;
    double total_time = 0.;
    bool is_delta_electron = false;
    t_metadata->SetBranchAddress("tierCenter", &vec_centers);
    t_metadata->SetBranchAddress("tierLower", &vec_lower);
    t_metadata->SetBranchAddress("tierUpper", &vec_upper);
    t_metadata->SetBranchAddress("pitch", &pitch);
    t_metadata->SetBranchAddress("gap", &gap);
    t_metadata->SetBranchAddress("theta", &theta);
    t_metadata->SetBranchAddress("phi", &phi);
    t_metadata->SetBranchAddress("totalTime", &total_time);
    t_metadata->SetBranchAddress("deltaElectron", &is_delta_electron);
    if (t_metadata->GetEntry(0) <= 0)
        throw std::runtime_error("Cannot read simulation metadata");
    TVectorD vec_layer_z(nLayers);
    for (int i_layer = 0; i_layer < nLayers; ++i_layer)
        vec_layer_z(i_layer) = vec_centers->at(i_layer);
    const std::vector<double> vec_layer_lower = *vec_lower, vec_layer_upper = *vec_upper;
    t_metadata->ResetBranchAddresses();
    const double reference_z = .5 * gap;
    const int n_entries = config.nEvents > 0 ? std::min<Long64_t>(config.nEvents, t_tree->GetEntries())
                                          : t_tree->GetEntries(),
              n_covariance = n_entries / 2;

    // 读取模板：A/Aunit 是原始响应，Aconv/AunitConv 是文件中已卷积的响应。
    // 用全条单位响应构造残差，用中心条平均响应构建重建矩阵。
    const auto templates_total = ReadMeanTemplates(config.templateDirectory, nLayers, true, config.waveformScale, true);
    const auto templates_central = ReadMeanTemplates(config.templateDirectory, nLayers, false, config.waveformScale, true);

    const char* waveform_branch = "waveforms_conv";
    const auto& components = config.electronics.components;
    if (!file_in.Get<TNamed>("shaped_waveform_source") || !t_tree->GetBranch(waveform_branch) ||
         components.size() != 1 || components.front().n != 1 || components.front().tau != 50. ||
         components.front().weight != 1.)
        throw std::runtime_error("Pre-shaped track input requires replayed n=1, tau=50 ns waveforms");
    const auto& mat_unit_ne_total_response = templates_total.AunitConv;

    // 绑定条波形、雪崩电子数和真实径迹。X/Y 分别为方向 0/1。
    int event_id = 0;
    std::vector<int>* vec_types = nullptr;
    std::vector<int>* vec_strip_ids = nullptr;
    std::vector<std::vector<double>>* mat_waveforms = nullptr;
    std::vector<Long64_t>* vec_avalanche = nullptr;
    double true_b[2]{}, true_k[2]{};
    t_tree->SetBranchStatus("*", 0);
    for (const char* name : {"event", "types", "stripIDs", waveform_branch, "tier_avalanche_ne",
                             "bx", "by", "kx", "ky"}) {
        t_tree->SetBranchStatus(name, 1);
    }
    t_tree->SetBranchAddress("event", &event_id);
    t_tree->SetBranchAddress("types", &vec_types);
    t_tree->SetBranchAddress("stripIDs", &vec_strip_ids);
    t_tree->SetBranchAddress(waveform_branch, &mat_waveforms);
    t_tree->SetBranchAddress("tier_avalanche_ne", &vec_avalanche);
    t_tree->SetBranchAddress("bx", &true_b[0]);
    t_tree->SetBranchAddress("by", &true_b[1]);
    t_tree->SetBranchAddress("kx", &true_k[0]);
    t_tree->SetBranchAddress("ky", &true_k[1]);

    // 按事件号匹配初始电离电子；不依赖 tree 与 tree3 的条目顺序。
    std::vector<double>* vec_initial_x = nullptr;
    std::vector<double>* vec_initial_y = nullptr;
    std::vector<double>* vec_initial_z = nullptr;
    std::vector<Long64_t>* vec_initial_avalanche = nullptr;
    t_tree3->SetBranchStatus("*", 0);
    for (const char* name : {"event", "xe0", "ye0", "ze0", "avalanche_ne"})
        t_tree3->SetBranchStatus(name, 1);
    t_tree3->SetBranchAddress("xe0", &vec_initial_x);
    t_tree3->SetBranchAddress("ye0", &vec_initial_y);
    t_tree3->SetBranchAddress("ze0", &vec_initial_z);
    t_tree3->SetBranchAddress("avalanche_ne", &vec_initial_avalanche);
    t_tree3->BuildIndex("event");

    // ===== 2. 构建响应矩阵和波形权重 =====
    // mat_waveform_sampling 将 140 点预整形波形直接取到 ADC 时刻，A 为 Nsample×5 中心条响应。
    SimWaveform::ResponseModel response;
    const TMatrixD mat_waveform_sampling = SimWaveform::BuildShapedSampling(config.electronics.sampleDt);
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        response.A[i_dir].ResizeTo(mat_waveform_sampling.GetNrows(), nLayers);
        response.A[i_dir] = mat_waveform_sampling * templates_central.Aconv[i_dir];
    }

    // 前半事件：全条输入波形和减去雪崩真值加权的全条单位响应。
    TMatrixD mat_waveform_residuals[2] = {TMatrixD(n_covariance, nRawPoints), TMatrixD(n_covariance, nRawPoints)};
    TVectorD vec_waveform_sum[2] = {TVectorD(nRawPoints), TVectorD(nRawPoints)};
    for (int i_evt = 0; i_evt < n_covariance; ++i_evt) {
        if (t_tree->GetEntry(i_evt) <= 0)
            throw std::runtime_error("Cannot read waveform covariance event");
        for (auto& waveform : vec_waveform_sum) waveform.Zero();
        for (size_t i_strip = 0; i_strip < vec_types->size(); ++i_strip) {
            const int i_dir = vec_types->at(i_strip);
            for (int i_t = 0; i_t < nRawPoints; ++i_t)
                vec_waveform_sum[i_dir](i_t) += mat_waveforms->at(i_strip)[i_t] * config.waveformScale * (i_dir ? -1. : 1.);
        }
        // 逐层扣除预计信号，得到输入网格上的总波形残差。
        for (int i_dir = 0; i_dir < 2; ++i_dir)
            for (int i_t = 0; i_t < nRawPoints; ++i_t) {
                mat_waveform_residuals[i_dir](i_evt, i_t) = vec_waveform_sum[i_dir](i_t);
                for (int i_layer = 0; i_layer < nLayers; ++i_layer)
                    mat_waveform_residuals[i_dir](i_evt, i_t) -= mat_unit_ne_total_response[i_dir](i_t, i_layer) * vec_avalanche->at(i_layer);
            }
    }

    // 将残差映射到 ADC 网格后统计 Vwave，求 GLS 时加 ADC 方差。
    // 全条波形和的 Vwave 复用为逐条权重模型，不等同于实测逐条噪声协方差。
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        const TMatrixD mat_v_wave_residual = Covariance(mat_waveform_residuals[i_dir] * TMatrixD(TMatrixD::kTransposed, mat_waveform_sampling));
        response.Vwave[i_dir].ResizeTo(mat_v_wave_residual);
        response.Vwave[i_dir] = mat_v_wave_residual;
        TMatrixD mat_v_wave = response.Vwave[i_dir];
        for (int i_sample = 0; i_sample < mat_v_wave.GetNrows(); ++i_sample)
            mat_v_wave(i_sample, i_sample) += config.adcSigma * config.adcSigma;
        // M 将观测波形映射为五层电荷；本宏不使用返回的 C 和 N。
        auto gls_result = StableWhiten(response.A[i_dir], mat_v_wave);
        response.M[i_dir].ResizeTo(gls_result.M);
        response.M[i_dir] = gls_result.M;
    }

    // 将模拟几何和实际采样点数传给聚类、径迹重建。
    config.cuts.n_tier = nLayers;
    config.cuts.apvsamples = mat_waveform_sampling.GetNrows();
    config.cuts.z_vec.assign(vec_layer_z.GetMatrixArray(), vec_layer_z.GetMatrixArray() + nLayers);
    config.cuts.thickness = gap;
    config.cuts.z_ref_position = reference_z;

    // 每种方法内残差和 cluster 一一对应；只追加有效簇。
    std::vector<ClusterResidual> vec_cluster_residuals[kMethods];
    std::vector<ClusterDeconv> vec_deconv_clusters[kMethods];
    std::vector<std::vector<int>> vec_layer_active_strips[kMethods];
    Long64_t n_strips_considered[2]{}, n_strips_accepted[2]{}, n_nnls_failures[2]{};
    std::array<std::mt19937_64, 2> vec_noise_random{
        {std::mt19937_64(config.noiseSeed[0]), std::mt19937_64(config.noiseSeed[1])}};
    std::normal_distribution<double> adc_noise[2];

    // ===== 3. 逐事件重建电荷、聚类和层位置 =====
    for (int i_evt = 0; i_evt < n_entries; ++i_evt) {
        if (i_evt % 1000 == 0)
            std::cout << "Reconstructing " << i_evt << "/" << n_entries << std::endl;
        if (t_tree->GetEntry(i_evt) <= 0)
            throw std::runtime_error("Cannot read reconstruction event");
        std::vector<StripHitDeconv> vec_hits[2][kWaveformMethods]; // [方向][电荷方法]
        bool is_nnls_failed[2]{};

        // 条波形映射到 ADC 时刻后加噪，按峰值筛选并记录积分。
        for (size_t i_strip = 0; i_strip < vec_types->size(); ++i_strip) {
            const int i_dir = vec_types->at(i_strip);
            TVectorD vec_input_waveform(nRawPoints);
            for (int i_t = 0; i_t < nRawPoints; ++i_t)
                vec_input_waveform(i_t) = mat_waveforms->at(i_strip)[i_t] * config.waveformScale * (i_dir ? -1. : 1.);
            TVectorD vec_observed = mat_waveform_sampling * vec_input_waveform;
            for (int i_t = 0; i_t < vec_observed.GetNrows(); ++i_t)
                vec_observed(i_t) += config.adcSigma * adc_noise[i_dir](vec_noise_random[i_dir]);
            ++n_strips_considered[i_dir];
            const double peak_amplitude = WaveformPeak(vec_observed);
            if (peak_amplitude < config.peakCut)
                continue;
            ++n_strips_accepted[i_dir];
            // 整形采样并加噪后的波形积分，单位为缩放后幅度×ns，未做电荷标定。
            const double integral_charge = WaveformIntegral(vec_observed, config.electronics.sampleDt);

            // 同一观测波形分别求 signed GLS、截零 GLS 和 NNLS 电荷。
            TVectorD vec_strip_charge[kWaveformMethods];
            vec_strip_charge[0].ResizeTo(nLayers);
            vec_strip_charge[0] = response.M[i_dir] * vec_observed;

            vec_strip_charge[1].ResizeTo(nLayers);
            vec_strip_charge[1] = vec_strip_charge[0];
            for (int i_t = 0; i_t < nLayers; ++i_t)
                vec_strip_charge[1](i_t) = std::max(0., vec_strip_charge[1](i_t)); // 负电荷截零。

            vec_strip_charge[2].ResizeTo(nLayers);
            bool is_solver_failed = false;
            try {
                auto nnls_result = SolveNNLSLawHanson(vec_observed, response.A[i_dir]);
                vec_strip_charge[2] = nnls_result.first;
            } catch (const std::runtime_error&) {
                is_nnls_failed[i_dir] = true;
                is_solver_failed = true;
                ++n_nnls_failures[i_dir];
            }
            // 记录每种方法的逐层电荷
            for (int i_method = 0; i_method < kWaveformMethods; ++i_method) {
                if (i_method == 2 && is_solver_failed)
                    continue;
                double total_charge = 0., absolute_charge = 0.;
                for (int i_t = 0; i_t < nLayers; ++i_t) {
                    total_charge += vec_strip_charge[i_method](i_t);
                    absolute_charge += std::abs(vec_strip_charge[i_method](i_t));
                }
                // NNLS/截零使用基准的正总电荷选条；signed 不因符号丢弃电荷。
                if ((i_method == 0 && absolute_charge == 0.) || (i_method != 0 && total_charge <= 0.))
                    continue;
                StripHitDeconv hit{};
                hit.ID = vec_strip_ids->at(i_strip);
                hit.type = i_dir;
                hit.amp = peak_amplitude;
                hit.Integral = integral_charge;
                hit.chargetier.assign(vec_strip_charge[i_method].GetMatrixArray(),
                                      vec_strip_charge[i_method].GetMatrixArray() + nLayers);
                vec_hits[i_dir][i_method].push_back(std::move(hit));
            }
        }

        // 按条号聚类；每个方向、每种方法只接受一个有效簇。
        for (int i_dir = 0; i_dir < 2; ++i_dir)
            for (int i_method = 0; i_method < kWaveformMethods; ++i_method) {
                if (i_method == 2 && is_nnls_failed[i_dir])
                    continue;
                auto& vec_selected_hits = vec_hits[i_dir][i_method];
                // 聚类按条号判断相邻关系，先排序。
                std::sort(vec_selected_hits.begin(), vec_selected_hits.end(),
                          [](const auto& x, const auto& y) { return x.ID < y.ID; });
                std::vector<ClusterDeconv> vec_clusters;
                int n_valid_clusters = 0;
                ClusterStripHits(vec_selected_hits, nullptr, config.cuts, event_id, i_dir, n_valid_clusters,
                                 vec_clusters);
                if (n_valid_clusters != 1)
                    continue;
                const auto selected_cluster = std::find_if(vec_clusters.begin(), vec_clusters.end(), [](const auto& c) { return c.isValid; });

                // 层重心由 strip 坐标换成 mm，并相对 MC 真值记录残差。
                ClusterResidual result;
                result.event = event_id;
                result.type = i_dir;
                result.n_tier = nLayers;
                result.calibration = i_evt < n_covariance;
                result.trueK = true_k[i_dir]; // 真值斜率。
                result.trueB = true_b[i_dir];
                result.z_vec = config.cuts.z_vec;
                result.position.assign(nLayers, std::numeric_limits<double>::quiet_NaN());
                result.residual.assign(nLayers, std::numeric_limits<double>::quiet_NaN());
                std::vector<int> vec_active_strips(nLayers, 0);
                for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                    const double total_charge = selected_cluster->chargetier[i_layer];
                    double absolute_charge = 0.;
                    for (int i_hit : selected_cluster->stripHitIndices)
                        absolute_charge += std::abs(vec_selected_hits[i_hit].chargetier[i_layer]);
                    if (absolute_charge > 0. && std::abs(total_charge) > 1.e-12 * absolute_charge &&
                        std::isfinite(selected_cluster->pos[i_layer]))
                        result.position[i_layer] = (selected_cluster->pos[i_layer] + .5) * pitch;
                    const double truth = result.trueB + result.trueK * vec_layer_z(i_layer);
                    result.residual[i_layer] = result.position[i_layer] - truth;
                    // 与旧版位置修正一致：只用正电荷，超过该层正电荷总和1%的条计为有效条。
                    // signed GLS 的负值只在此计数中忽略，重心及拟合仍使用原电荷。
                    double positive_charge = 0.;
                    for (int i_hit : selected_cluster->stripHitIndices)
                        positive_charge += std::max(0., vec_selected_hits[i_hit].chargetier[i_layer]);
                    for (int i_hit : selected_cluster->stripHitIndices)
                        if (vec_selected_hits[i_hit].chargetier[i_layer] > .01 * positive_charge)
                            ++vec_active_strips[i_layer];
                }
                vec_cluster_residuals[i_method].push_back(std::move(result));
                vec_deconv_clusters[i_method].push_back(*selected_cluster);
                vec_layer_active_strips[i_method].push_back(std::move(vec_active_strips));
            }

        // 第四种方法直接用初始电离坐标，按每个电子实际贡献的雪崩电子数加权。
        // 不做波形反演、条中心量化或聚类；层 z 仍取几何中心，与前三种方法一致。
        if (t_tree3->GetEntryWithIndex(event_id) <= 0)
            throw std::runtime_error("Cannot read initial ionization event");
        double vec_layer_charge[nLayers]{}, mat_weighted_position[2][nLayers]{};
        for (size_t i_electron = 0; i_electron < vec_initial_z->size(); ++i_electron) {
            const double charge = vec_initial_avalanche->at(i_electron);
            if (charge <= 0.) continue;
            for (int i_layer = 0; i_layer < nLayers; ++i_layer)
                if (vec_initial_z->at(i_electron) >= vec_layer_lower[i_layer] &&
                    (vec_initial_z->at(i_electron) < vec_layer_upper[i_layer] ||
                     (i_layer == nLayers - 1 && vec_initial_z->at(i_electron) <= vec_layer_upper[i_layer]))) {
                    vec_layer_charge[i_layer] += charge;
                    mat_weighted_position[0][i_layer] += charge * vec_initial_x->at(i_electron);
                    mat_weighted_position[1][i_layer] += charge * vec_initial_y->at(i_electron);
                    break;
                }
        }
        int n_charged_layers = 0;
        for (double charge : vec_layer_charge)
            if (charge > 0.) ++n_charged_layers;
        if (n_charged_layers < config.cuts.clusterMinTierCharge) continue;
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            ClusterResidual result;
            result.event = event_id;
            result.type = i_dir;
            result.n_tier = nLayers;
            result.calibration = i_evt < n_covariance;
            result.trueK = true_k[i_dir];
            result.trueB = true_b[i_dir];
            result.z_vec = config.cuts.z_vec;
            result.position.assign(nLayers, std::numeric_limits<double>::quiet_NaN());
            result.residual.assign(nLayers, std::numeric_limits<double>::quiet_NaN());
            // 复用输出结构保存五层位置与电子数；这里没有读出条，size=0，stripIDs 为空。
            ClusterDeconv cluster;
            cluster.event = event_id;
            cluster.type = i_dir;
            cluster.n_tier = nLayers;
            cluster.tier_hascharge = n_charged_layers;
            cluster.z_vec = config.cuts.z_vec;
            cluster.chargetier.assign(vec_layer_charge, vec_layer_charge + nLayers);
            cluster.pos.assign(nLayers, std::numeric_limits<double>::quiet_NaN());
            cluster.isValid = true;
            for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                cluster.energy += vec_layer_charge[i_layer];
                if (vec_layer_charge[i_layer] <= 0.) continue;
                result.position[i_layer] = mat_weighted_position[i_dir][i_layer] / vec_layer_charge[i_layer];
                result.residual[i_layer] = result.position[i_layer] - result.trueB - result.trueK * vec_layer_z(i_layer);
                cluster.pos[i_layer] = result.position[i_layer] / pitch - .5; // 保持 pos 的 strip 坐标约定。
            }
            vec_cluster_residuals[3].push_back(std::move(result));
            vec_deconv_clusters[3].push_back(std::move(cluster));
            vec_layer_active_strips[3].emplace_back(nLayers, -1); // 无读出条计数，不用于单条/多条统计。
        }
    }

    // ===== 4. 用训练事件统计位置偏差和协方差 =====
    // 默认至少三层残差有效；均值按有效层、协方差按共同有效层对累计。
    TVectorD vec_position_bias[2][kMethods], vec_position_layer_count[2][kMethods];
    TMatrixD mat_v_pos[2][kMethods], mat_position_pair_count[2][kMethods];
    for (int i_dir = 0; i_dir < 2; ++i_dir)
        for (int i_method = 0; i_method < kMethods; ++i_method) {
            auto& vec_bias = vec_position_bias[i_dir][i_method];
            auto& vec_layer_count = vec_position_layer_count[i_dir][i_method];
            vec_bias.ResizeTo(nLayers);
            vec_layer_count.ResizeTo(nLayers);

            // 先选训练样本并累计各层残差均值。
            std::vector<const ClusterResidual*> vec_samples;
            for (const auto& result : vec_cluster_residuals[i_method]) {
                if (result.type != i_dir || !result.calibration)
                    continue;
                int n_finite_layers = 0;
                for (double residual : result.residual)
                    if (std::isfinite(residual)) ++n_finite_layers;
                if (n_finite_layers < config.cuts.clusterMinTierCharge)
                    continue;
                vec_samples.push_back(&result);
                for (int i_layer = 0; i_layer < nLayers; ++i_layer)
                    if (std::isfinite(result.residual[i_layer])) {
                        vec_bias(i_layer) += result.residual[i_layer];
                        ++vec_layer_count(i_layer);
                    }
            }
            for (int i_layer = 0; i_layer < nLayers; ++i_layer)
                vec_bias(i_layer) = vec_layer_count(i_layer) ? vec_bias(i_layer) / vec_layer_count(i_layer) : std::numeric_limits<double>::quiet_NaN();

            // 扣除各层均值后累计协方差，分母为该层对样本数减一。
            auto& mat_v_pos_sample = mat_v_pos[i_dir][i_method];
            auto& mat_pair_count = mat_position_pair_count[i_dir][i_method];
            mat_v_pos_sample.ResizeTo(nLayers, nLayers);
            mat_pair_count.ResizeTo(nLayers, nLayers);
            for (const auto* result : vec_samples)
                for (int i_row = 0; i_row < nLayers; ++i_row) {
                    const double row_residual = result->position[i_row] - result->trueB - result->trueK * vec_layer_z(i_row);
                    if (!std::isfinite(row_residual)) continue;
                    for (int i_col = 0; i_col < nLayers; ++i_col) {
                        const double column_residual = result->position[i_col] - result->trueB - result->trueK * vec_layer_z(i_col);
                        if (!std::isfinite(column_residual)) continue;
                        mat_v_pos_sample(i_row, i_col) += (row_residual - vec_bias(i_row)) * (column_residual - vec_bias(i_col));
                        ++mat_pair_count(i_row, i_col);
                    }
                }
            for (int i_row = 0; i_row < nLayers; ++i_row)
                for (int i_col = 0; i_col < nLayers; ++i_col)
                    mat_v_pos_sample(i_row, i_col) = mat_pair_count(i_row, i_col) > 1
                        ? mat_v_pos_sample(i_row, i_col) / (mat_pair_count(i_row, i_col) - 1.)
                        : std::numeric_limits<double>::quiet_NaN();
        }

    // 第四方法：直入射方向若任一训练层的残差RMS只有舍入误差，跳过该方向的两种径迹拟合。
    // RMS²=(N-1)/N*mat_v_pos(k,k)，按去均值后的层残差展宽判断；阈值1e-12 mm只识别数值零。
    constexpr double kZeroLayerRms = 1.e-12;
    const double radians = std::acos(-1.) / 180.;
    const double vec_projected_slope[]{std::tan(theta * radians) * std::cos(phi * radians),
                                  std::tan(theta * radians) * std::sin(phi * radians)};
    bool is_avalanche_skipped[2]{};
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        if (std::abs(vec_projected_slope[i_dir]) > 1.e-12) continue;
        for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
            const double count = vec_position_layer_count[i_dir][3](i_layer);
            if (count <= 1.) continue;
            const double rms = std::sqrt((count - 1.) / count * mat_v_pos[i_dir][3](i_layer, i_layer));
            if (rms <= kZeroLayerRms) is_avalanche_skipped[i_dir] = true;
        }
    }

    // ===== 5. 用验证事件做两种径迹拟合 =====
    // 每个有效结果直接写入 tracks；位置误差 mm，角度误差 deg。
    gSystem->mkdir(gSystem->DirName(config.outputFile.c_str()), true);
    TFile file_out(config.outputFile.c_str(), "RECREATE");
    if (file_out.IsZombie()) throw std::runtime_error("Cannot create analysis output");
    TTree t_tracks("tracks", "Validation tracks: four layer position methods, two track fits");
    int i_evt = 0, i_dir = 0, i_method = 0, i_fit = 0;
    double microtpc_pos_res = 0., angle_res = 0.;
    ClusterTrack* track = nullptr;
    t_tracks.Branch("event", &i_evt);
    t_tracks.Branch("direction", &i_dir);
    t_tracks.Branch("method", &i_method);
    t_tracks.Branch("fit", &i_fit);
    t_tracks.Branch("microTPC_posRes_mm", &microtpc_pos_res);
    t_tracks.Branch("angleRes_deg", &angle_res);
    t_tracks.Branch("track", &track);
    constexpr double readout_plane_z = .1; // L=|z-z_readout|，单位 mm；L/Q 只定义相对权重。
    for (i_method = 0; i_method < kMethods; ++i_method)
        for (size_t i_cluster = 0; i_cluster < vec_cluster_residuals[i_method].size(); ++i_cluster) {
            const auto& residual = vec_cluster_residuals[i_method][i_cluster];
            auto& cluster = vec_deconv_clusters[i_method][i_cluster];
            if (residual.calibration || (i_method == 3 && is_avalanche_skipped[residual.type])) continue;
            i_evt = residual.event;
            i_dir = residual.type;
            for (i_fit = 0; i_fit < 2; ++i_fit) {
                ClusterResidual selected_cluster = residual;
                TMatrixD mat_v_pos_fit(mat_v_pos[i_dir][i_method]);
                // fit=0 使用训练得到的完整协方差；fit=1 使用对角 L/Q 权重。
                if (i_fit == 1) {
                    mat_v_pos_fit.Zero();
                    for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                        const double layer_charge = cluster.chargetier[i_layer];
                        const double drift_length = std::abs(vec_layer_z(i_layer) - readout_plane_z);
                        if (layer_charge > 0. && std::isfinite(layer_charge) && drift_length > 0.)
                            mat_v_pos_fit(i_layer, i_layer) = drift_length / layer_charge;
                        else
                            selected_cluster.position[i_layer] = std::numeric_limits<double>::quiet_NaN();
                    }
                }
                auto fit_result = AnalysisUtils::FitClusterTrack(selected_cluster, mat_v_pos_fit, vec_position_bias[i_dir][i_method],
                                                            reference_z);
                if (!fit_result.isValid) continue;
                if (i_fit == 0) cluster.track = fit_result;
                microtpc_pos_res = fit_result.microTPCposition - residual.trueB - residual.trueK * reference_z;
                angle_res = (std::atan(fit_result.k) - std::atan(residual.trueK)) * 180. / std::acos(-1.);
                track = &fit_result;
                t_tracks.Fill();
            }
        }
    t_tracks.Write();

    // ===== 6. 保存有效簇、模型矩阵和分析条件 =====
    // 每行对应一个方向、一种层位置方法；method=3 保存电离位置重心，不代表读出簇。
    TTree t_clusters("clusters", "Layer positions, one row per method and direction");
    ClusterResidual* result = nullptr;
    ClusterDeconv* cluster = nullptr;
    std::vector<int>* vec_active_strips = nullptr;
    t_clusters.Branch("method", &i_method);
    t_clusters.Branch("result", &result);
    t_clusters.Branch("cluster", &cluster);
    t_clusters.Branch("layer_active_strips", &vec_active_strips);
    for (i_method = 0; i_method < kMethods; ++i_method)
        for (size_t i_cluster = 0; i_cluster < vec_cluster_residuals[i_method].size(); ++i_cluster) {
            result = &vec_cluster_residuals[i_method][i_cluster];
            cluster = &vec_deconv_clusters[i_method][i_cluster];
            vec_active_strips = &vec_layer_active_strips[i_method][i_cluster];
            t_clusters.Fill();
        }
    t_clusters.Write();

    // 保存实际使用的几何、响应和协方差，以及训练样本计数。
    vec_layer_z.Write("layer_z_mm");
    mat_waveform_sampling.Write("shaped_sampling");
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        response.A[i_dir].Write(Form("A_%d", i_dir));
        response.M[i_dir].Write(Form("charge_GLS_M_%d", i_dir));
        response.Vwave[i_dir].Write(Form("waveform_residual_V_%d", i_dir));
        for (int i_method = 0; i_method < kMethods; ++i_method) {
            vec_position_bias[i_dir][i_method].Write(Form("position_bias_%d_%d", i_dir, i_method));
            mat_v_pos[i_dir][i_method].Write(Form("position_covariance_%d_%d", i_dir, i_method));
            vec_position_layer_count[i_dir][i_method].Write(Form("position_layer_count_%d_%d", i_dir, i_method));
            mat_position_pair_count[i_dir][i_method].Write(Form("position_pair_count_%d_%d", i_dir, i_method));
        }
        TParameter<int>(Form("avalanche_centroid_skipped_%d", i_dir), is_avalanche_skipped[i_dir]).Write();
        TParameter<Long64_t>(Form("strips_considered_%d",i_dir), n_strips_considered[i_dir]).Write();
        TParameter<Long64_t>(Form("strips_accepted_%d",i_dir), n_strips_accepted[i_dir]).Write();
        TParameter<Long64_t>(Form("nnls_failures_%d",i_dir), n_nnls_failures[i_dir]).Write();
    }
    TParameter<double>("zero_layer_rms_mm", kZeroLayerRms).Write();
    TNamed("zero_layer_rms_definition", "Method 3 only: straight projected direction (abs(slope)<=1e-12) and any centered training layer residual RMS<=1e-12 mm; skip both track fits; keep layer data; drawing Gaussian mean/sigma=0 with status=-3, not a fitted measurement").Write();
    TParameter<int>("n_methods", kMethods).Write();
    TNamed("methods", "0=GLS_signed; 1=GLS_clipped; 2=NNLS; 3=avalanche_centroid").Write();
    TNamed("avalanche_centroid_definition", "tree3 initial xe0/ye0 [mm], weighted by matched avalanche_ne; layers from ze0 and tier bounds; zero-charge layers omitted; fixed layer centers; no strip clustering; layer_active_strips=-1").Write();
    TParameter<int>("delta_electron_transport", is_delta_electron).Write();
    TParameter<int>("analyzed_events", n_entries).Write();
    TParameter<int>("covariance_events", n_covariance).Write();
    TParameter<double>("reference_z_mm", reference_z).Write();
    TParameter<double>("pitch_mm", pitch).Write();
    TParameter<double>("total_time_ns", total_time).Write();
    TParameter<double>("theta_deg", theta).Write();
    TParameter<double>("phi_deg", phi).Write();

    // 保存完整配置，记录电子学参数、筛选条件和噪声种子。
    std::ifstream file_config(config_file);
    TNamed("configuration", nlohmann::json::parse(file_config, nullptr, true, true).dump().c_str()).Write();
    file_out.Close();
    std::cout << "Saved " << config.outputFile << std::endl;
}
