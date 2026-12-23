#include "../../../../public/DeltaDiagnostics_AIinit.h"

#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>
#include <TSystem.h>

// 输入约定：baselineResultFiles/deltaResultFiles 分别为无 δ 与含 δ 同一组 20° 斜入射双条
// 方法结果（顺序为 global_nnls、seg_truth_layer_nnls、seg_iter_layer_nnls、
// seg_truth_subz_nnls、seg_iter_subz_nnls，方法名需一致；均含 data/solve_status、
// data/method_name、data/prepared_file、data/template_file、data/count、data/has_layers、
// data/has_charge、data/events 与可选 data/iter_unconverged_count）；baselineRawFile/
// deltaRawFile 为对应原始径迹文件（tree 含 event/kx/bx/ky/by，tree3 含 event/xe0/ye0/ze0）。
// 真值 track_mid_x/y（z_ref=2.5 mm）、kx/ky、tier_avalanche_ne 与 tierCenter 取自 prepared
// 的 data/events；本宏计算每事例 max_dr 并按 <50 μm、50..200 μm、>200 μm 三档分层，输出
// 无 δ/含 δ 位置与电荷抗长尾指标（p50/p68/p95、|residual|>200 占比、中位数±2×68% 分位核心
// 统计）与迭代未收敛数。
void garfield_track_strip_xy_seg_delta_diagnosis_AIinit(
    const std::vector<std::string>& baseline_result_files,
    const std::vector<std::string>& delta_result_files, const char* baseline_raw_file,
    const char* delta_raw_file, const char* output_file) {
    using namespace TrackDeltaDiagnostics;
    const int nLayers = 5;
    const int n_methods = static_cast<int>(baseline_result_files.size());
    const double z_ref = 2.5;
    if (n_methods == 0 || delta_result_files.size() != baseline_result_files.size()) {
        std::cerr << "无 δ 与含 δ 方法结果数量不一致或为空。\n";
        return;
    }
    struct MethodSet {
        std::vector<std::string> names;
        std::vector<std::string> files;
        std::string prepared_file;
        Long64_t count = 0;
        std::vector<int> has_iter;
        std::vector<Long64_t> iter_counts;
    };
    struct PreparedTruth {
        double layer_z[5]{};
        std::vector<double> track_mid_x;
        std::vector<double> track_mid_y;
        std::vector<double> kx;
        std::vector<double> ky;
        std::vector<Long64_t> truth;
    };
    struct PositionRow {
        int i_dataset = 0, i_tier = -1, i_method = 0, i_dir = 0, observable = 0, i_layer = -1;
        int unit = 0, tier_count = 0, count = 0, valid_count = 0;
        double bias = 0., stddev = 0., rmse = 0., median = 0.;
        double p50 = 0., p68 = 0., p95 = 0., tail_fraction = 0.;
        int core_count = 0;
        double core_bias = 0., core_std = 0., core_rmse = 0., core_q68 = 0.;
    };
    struct ChargeRow {
        int i_dataset = 0, i_tier = -1, i_method = 0, i_dir = 0, i_layer = -1;
        int count = 0;
        double bias = 0., stddev = 0., rmse = 0., p50 = 0., p68 = 0., p95 = 0.;
    };
    // ===== 1. 校验方法结果元数据与事例序列一致性 =====
    auto validate_methods = [&](const std::vector<std::string>& files, MethodSet& set) -> bool {
        set.names.clear();
        set.files = files;
        set.prepared_file.clear();
        set.count = 0;
        set.has_iter.assign(n_methods, 0);
        set.iter_counts.assign(n_methods, -1);
        for (int i_method = 0; i_method < n_methods; ++i_method) {
            TFile result(files[i_method].c_str(), "READ");
            const auto* status = result.Get<TNamed>("data/solve_status");
            const auto* method_key = result.Get<TNamed>("data/method_name");
            const auto* prepared_key = result.Get<TNamed>("data/prepared_file");
            const auto* template_key = result.Get<TNamed>("data/template_file");
            const auto* has_layers_param = result.Get<TParameter<int>>("data/has_layers");
            const auto* has_charge_param = result.Get<TParameter<int>>("data/has_charge");
            const auto* count_param = result.Get<TParameter<Long64_t>>("data/count");
            const auto* iter_param = result.Get<TParameter<Long64_t>>("data/iter_unconverged_count");
            auto* events = result.Get<TTree>("data/events");
            if (result.IsZombie() || !status || !method_key || !prepared_key || !template_key ||
                !has_layers_param || !has_charge_param || !count_param || !events ||
                std::string(status->GetTitle()) != "success") {
                std::cerr << "无法读取方法结果：" << files[i_method] << '\n';
                return false;
            }
            if (events->GetEntries() != count_param->GetVal()) {
                std::cerr << "方法 count 与 events 条目不一致：" << files[i_method] << '\n';
                return false;
            }
            if (i_method == 0) {
                set.prepared_file = prepared_key->GetTitle();
                set.count = count_param->GetVal();
            } else if (set.prepared_file != prepared_key->GetTitle() ||
                       set.count != count_param->GetVal()) {
                std::cerr << "方法结果 prepared_file 或 count 不一致：" << files[i_method] << '\n';
                return false;
            }
            set.names.push_back(method_key->GetTitle());
            if (iter_param) {
                set.has_iter[i_method] = 1;
                set.iter_counts[i_method] = iter_param->GetVal();
            }
        }
        return true;
    };
    MethodSet baseline_methods, delta_methods;
    if (!validate_methods(baseline_result_files, baseline_methods) ||
        !validate_methods(delta_result_files, delta_methods))
        return;
    if (baseline_methods.names != delta_methods.names ||
        baseline_methods.count != delta_methods.count) {
        std::cerr << "无 δ 与含 δ 方法名顺序或事例数不一致。\n";
        return;
    }
    // ===== 2. 读取原始 tree3 的 max_dr 与 prepared 真值 =====
    std::vector<MaxDrRecord> baseline_max_dr, delta_max_dr;
    std::string error;
    if (!load_max_dr(baseline_raw_file, baseline_max_dr, error) ||
        !load_max_dr(delta_raw_file, delta_max_dr, error)) {
        std::cerr << error << '\n';
        return;
    }
    if (static_cast<Long64_t>(baseline_max_dr.size()) != baseline_methods.count ||
        static_cast<Long64_t>(delta_max_dr.size()) != delta_methods.count) {
        std::cerr << "max_dr 事例数与方法结果 count 不一致。\n";
        return;
    }
    auto load_prepared = [&](const std::string& path, PreparedTruth& truth) -> bool {
        TFile prepared(path.c_str(), "READ");
        const auto* prepare_status = prepared.Get<TNamed>("data/prepare_status");
        auto* prepared_events = prepared.Get<TTree>("data/events");
        const auto* prepared_count = prepared.Get<TParameter<Long64_t>>("data/count");
        const auto* center_vec = prepared.Get<TVectorD>("data/tierCenter");
        if (prepared.IsZombie() || !prepare_status || !prepared_events || !prepared_count ||
            !center_vec || std::string(prepare_status->GetTitle()) != "success") {
            std::cerr << "无法读取准备文件：" << path << '\n';
            return false;
        }
        const Long64_t entries = prepared_events->GetEntries();
        if (prepared_count->GetVal() != entries || entries != baseline_methods.count) {
            std::cerr << "准备文件 count 与 events 或方法 count 不一致：" << path << '\n';
            return false;
        }
        for (int i_layer = 0; i_layer < nLayers; ++i_layer)
            truth.layer_z[i_layer] = (*center_vec)(i_layer);
        prepared_events->SetBranchStatus("*", 0);
        for (const char* name : {"track_mid_x", "track_mid_y", "kx", "ky",
                                 "tier_avalanche_ne"}) {
            if (!prepared_events->GetBranch(name)) {
                std::cerr << "准备文件 events 缺少分支 " << name << "：" << path << '\n';
                return false;
            }
            prepared_events->SetBranchStatus(name, 1);
        }
        double mid_x = 0., mid_y = 0., kx = 0., ky = 0.;
        Long64_t ne[5]{};
        prepared_events->SetBranchAddress("track_mid_x", &mid_x);
        prepared_events->SetBranchAddress("track_mid_y", &mid_y);
        prepared_events->SetBranchAddress("kx", &kx);
        prepared_events->SetBranchAddress("ky", &ky);
        prepared_events->SetBranchAddress("tier_avalanche_ne", ne);
        truth.track_mid_x.resize(entries);
        truth.track_mid_y.resize(entries);
        truth.kx.resize(entries);
        truth.ky.resize(entries);
        truth.truth.resize(static_cast<size_t>(entries) * nLayers);
        for (Long64_t i_entry = 0; i_entry < entries; ++i_entry) {
            if (prepared_events->GetEntry(i_entry) <= 0) {
                std::cerr << "读取准备事例失败：" << path << '\n';
                return false;
            }
            truth.track_mid_x[i_entry] = mid_x;
            truth.track_mid_y[i_entry] = mid_y;
            truth.kx[i_entry] = kx;
            truth.ky[i_entry] = ky;
            for (int i_layer = 0; i_layer < nLayers; ++i_layer)
                truth.truth[static_cast<size_t>(i_entry) * nLayers + i_layer] = ne[i_layer];
        }
        return true;
    };
    PreparedTruth baseline_truth, delta_truth;
    if (!load_prepared(baseline_methods.prepared_file, baseline_truth) ||
        !load_prepared(delta_methods.prepared_file, delta_truth))
        return;
    // ===== 3. 逐方法累加无 δ/含 δ 全样本与三档分层残差 =====
    std::vector<PositionRow> position_rows;
    std::vector<ChargeRow> charge_rows;
    auto process_dataset = [&](int i_dataset, const MethodSet& methods, const PreparedTruth& prep,
                              const std::vector<MaxDrRecord>& max_dr) -> bool {
        const Long64_t entries = static_cast<Long64_t>(prep.track_mid_x.size());
        for (int i_method = 0; i_method < n_methods; ++i_method) {
            TFile result(methods.files[i_method].c_str(), "READ");
            auto* events = result.Get<TTree>("data/events");
            const auto* has_layers_param = result.Get<TParameter<int>>("data/has_layers");
            const auto* has_charge_param = result.Get<TParameter<int>>("data/has_charge");
            if (!events || !has_layers_param || !has_charge_param ||
                events->GetEntries() != entries) {
                std::cerr << "无法读取方法事例：" << methods.files[i_method] << '\n';
                return false;
            }
            const int has_layers = has_layers_param->GetVal();
            const int has_charge = has_charge_param->GetVal();
            events->SetBranchStatus("*", 0);
            events->SetBranchStatus("event", 1);
            events->SetBranchStatus("x_track_mm", 1);
            events->SetBranchStatus("y_track_mm", 1);
            if (has_layers == 1) {
                events->SetBranchStatus("x_layer_mm", 1);
                events->SetBranchStatus("y_layer_mm", 1);
            }
            if (has_charge == 1) {
                events->SetBranchStatus("x_charge_layer", 1);
                events->SetBranchStatus("y_charge_layer", 1);
            }
            int event = 0;
            double layer_pos[2][5]{}, charge_layer[2][5]{}, track_pos[2]{};
            events->SetBranchAddress("event", &event);
            events->SetBranchAddress("x_track_mm", &track_pos[0]);
            events->SetBranchAddress("y_track_mm", &track_pos[1]);
            if (has_layers == 1) {
                events->SetBranchAddress("x_layer_mm", layer_pos[0]);
                events->SetBranchAddress("y_layer_mm", layer_pos[1]);
            }
            if (has_charge == 1) {
                events->SetBranchAddress("x_charge_layer", charge_layer[0]);
                events->SetBranchAddress("y_charge_layer", charge_layer[1]);
            }
            ResidualBucket layer_bucket[2][5], track_bucket[2], fit_bucket[2], slope_bucket[2];
            ResidualBucket slope_q_bucket[2];
            ResidualBucket charge_bucket[2][5], charge_total_bucket[2];
            Long64_t tier_event_count[3]{};
            Long64_t layer_truth_overall[5]{};
            Long64_t layer_truth_tier[3][5]{};
            for (Long64_t i_entry = 0; i_entry < entries; ++i_entry) {
                if (events->GetEntry(i_entry) <= 0) {
                    std::cerr << "读取方法事例失败：" << methods.files[i_method] << '\n';
                    return false;
                }
                if (event != max_dr[i_entry].event) {
                    std::cerr << "方法与原始树事例号不一致：" << methods.files[i_method]
                              << " entry=" << i_entry << '\n';
                    return false;
                }
                const int i_tier = tier_from_max_dr_mm(max_dr[i_entry].max_dr_mm);
                ++tier_event_count[i_tier];
                const double truth_mid_x = prep.track_mid_x[i_entry];
                const double truth_mid_y = prep.track_mid_y[i_entry];
                const double kx_true = prep.kx[i_entry];
                const double ky_true = prep.ky[i_entry];
                const Long64_t* truth = &prep.truth[static_cast<size_t>(i_entry) * nLayers];
                double truth_total = 0.;
                for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                    if (truth[i_layer] > 0) {
                        ++layer_truth_overall[i_layer];
                        ++layer_truth_tier[i_tier][i_layer];
                    }
                    truth_total += static_cast<double>(truth[i_layer]);
                }
                for (int i_dir = 0; i_dir < 2; ++i_dir) {
                    const double truth_mid = i_dir == 0 ? truth_mid_x : truth_mid_y;
                    const double kTrue = i_dir == 0 ? kx_true : ky_true;
                    const double truth_intercept = truth_mid - kTrue * z_ref;
                    const double* layers = layer_pos[i_dir];
                    const double* charges = charge_layer[i_dir];
                    if (has_layers == 1) {
                        for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                            if (truth[i_layer] <= 0)
                                continue;
                            const double value = layers[i_layer];
                            if (!std::isfinite(value))
                                continue;
                            const double truth_layer = kTrue * prep.layer_z[i_layer] + truth_intercept;
                            layer_bucket[i_dir][i_layer].add(i_tier,
                                                              (value - truth_layer) * 1000.);
                        }
                        int valid_layer_count = 0, valid_weighted_count = 0;
                        double sum_z = 0., sum_u = 0., sum_zz = 0., sum_zu = 0.;
                        double sum_w = 0., sum_wz = 0., sum_wu = 0., sum_wzz = 0., sum_wzu = 0.;
                        for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                            const double u = layers[i_layer];
                            if (!std::isfinite(u))
                                continue;
                            const double z = prep.layer_z[i_layer];
                            ++valid_layer_count;
                            sum_z += z;
                            sum_u += u;
                            sum_zz += z * z;
                            sum_zu += z * u;
                            if (has_charge == 1) {
                                const double weight = charges[i_layer];
                                if (weight > 0.) {
                                    ++valid_weighted_count;
                                    sum_w += weight;
                                    sum_wz += weight * z;
                                    sum_wu += weight * u;
                                    sum_wzz += weight * z * z;
                                    sum_wzu += weight * z * u;
                                }
                            }
                        }
                        const double szz = valid_layer_count * sum_zz - sum_z * sum_z;
                        if (valid_layer_count >= 2 && szz > 0.) {
                            const double slope =
                                (valid_layer_count * sum_zu - sum_z * sum_u) / szz;
                            const double intercept = (sum_u - slope * sum_z) / valid_layer_count;
                            const double fit_value = slope * z_ref + intercept;
                            fit_bucket[i_dir].add(i_tier, (fit_value - truth_mid) * 1000.);
                            slope_bucket[i_dir].add(i_tier, (slope - kTrue) * 1000.);
                        }
                        const double weighted_det = sum_w * sum_wzz - sum_wz * sum_wz;
                        if (valid_weighted_count >= 2 && weighted_det > 1e-12) {
                            const double slope_q =
                                (sum_w * sum_wzu - sum_wz * sum_wu) / weighted_det;
                            slope_q_bucket[i_dir].add(i_tier, (slope_q - kTrue) * 1000.);
                        }
                    }
                    const double track_value = track_pos[i_dir];
                    if (std::isfinite(track_value))
                        track_bucket[i_dir].add(i_tier, (track_value - truth_mid) * 1000.);
                    if (has_charge == 1) {
                        double charge_total = 0.;
                        for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                            charge_total += charges[i_layer];
                            charge_bucket[i_dir][i_layer].add(
                                i_tier, charges[i_layer] - static_cast<double>(truth[i_layer]));
                        }
                        charge_total_bucket[i_dir].add(i_tier, charge_total - truth_total);
                    }
                }
            }
            auto emit_position = [&](int i_dir, int observable, int i_layer, int unit,
                                    const ResidualBucket& bucket, int slice_tier,
                                    Long64_t slice_events, Long64_t sample_count,
                                    const std::vector<double>& residuals) {
                const ResidualStats stats = compute_residual_stats(residuals);
                PositionRow row;
                row.i_dataset = i_dataset;
                row.i_tier = slice_tier;
                row.i_method = i_method;
                row.i_dir = i_dir;
                row.observable = observable;
                row.i_layer = i_layer;
                row.unit = unit;
                row.tier_count = static_cast<int>(slice_events);
                row.count = static_cast<int>(sample_count);
                row.valid_count = static_cast<int>(residuals.size());
                row.bias = stats.bias;
                row.stddev = stats.stddev;
                row.rmse = stats.rmse;
                row.median = stats.median;
                row.p50 = stats.p50;
                row.p68 = stats.p68;
                row.p95 = stats.p95;
                row.tail_fraction = stats.tail_gt200_fraction;
                row.core_count = static_cast<int>(stats.core_count);
                row.core_bias = stats.core_bias;
                row.core_std = stats.core_std;
                row.core_rmse = stats.core_rmse;
                row.core_q68 = stats.core_q68;
                position_rows.push_back(row);
            };
            auto emit_position_bucket = [&](int i_dir, int observable, int i_layer, int unit,
                                          const ResidualBucket& bucket, Long64_t sample_overall,
                                          const Long64_t* sample_tier) {
                emit_position(i_dir, observable, i_layer, unit, bucket, -1, entries,
                             sample_overall, bucket.overall);
                for (int i_tier = 0; i_tier < 3; ++i_tier)
                    emit_position(i_dir, observable, i_layer, unit, bucket, i_tier,
                                 tier_event_count[i_tier], sample_tier[i_tier], bucket.tier[i_tier]);
            };
            auto emit_charge = [&](int i_dir, int i_layer, const ResidualBucket& bucket) {
                auto emit_slice = [&](int slice_tier, Long64_t slice_events,
                                     const std::vector<double>& residuals) {
                    const ResidualStats stats = compute_residual_stats(residuals);
                    ChargeRow row;
                    row.i_dataset = i_dataset;
                    row.i_tier = slice_tier;
                    row.i_method = i_method;
                    row.i_dir = i_dir;
                    row.i_layer = i_layer;
                    row.count = static_cast<int>(slice_events);
                    row.bias = stats.bias;
                    row.stddev = stats.stddev;
                    row.rmse = stats.rmse;
                    row.p50 = stats.p50;
                    row.p68 = stats.p68;
                    row.p95 = stats.p95;
                    charge_rows.push_back(row);
                };
                emit_slice(-1, entries, bucket.overall);
                for (int i_tier = 0; i_tier < 3; ++i_tier)
                    emit_slice(i_tier, tier_event_count[i_tier], bucket.tier[i_tier]);
            };
            const Long64_t all_tier_samples[3] = {tier_event_count[0], tier_event_count[1],
                                                tier_event_count[2]};
            for (int i_dir = 0; i_dir < 2; ++i_dir) {
                if (has_layers == 1) {
                    for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                        const Long64_t layer_tier_samples[3] = {layer_truth_tier[0][i_layer],
                                                              layer_truth_tier[1][i_layer],
                                                              layer_truth_tier[2][i_layer]};
                        emit_position_bucket(i_dir, 0, i_layer, 0, layer_bucket[i_dir][i_layer],
                                           layer_truth_overall[i_layer], layer_tier_samples);
                    }
                    emit_position_bucket(i_dir, 1, -1, 0, track_bucket[i_dir], entries,
                                       all_tier_samples);
                    emit_position_bucket(i_dir, 2, -1, 0, fit_bucket[i_dir], entries,
                                       all_tier_samples);
                    emit_position_bucket(i_dir, 3, -1, 1, slope_bucket[i_dir], entries,
                                       all_tier_samples);
                    emit_position_bucket(i_dir, 4, -1, 1, slope_q_bucket[i_dir], entries,
                                       all_tier_samples);
                } else {
                    emit_position_bucket(i_dir, 1, -1, 0, track_bucket[i_dir], entries,
                                       all_tier_samples);
                }
                if (has_charge == 1) {
                    for (int i_layer = 0; i_layer < nLayers; ++i_layer)
                        emit_charge(i_dir, i_layer, charge_bucket[i_dir][i_layer]);
                    emit_charge(i_dir, -1, charge_total_bucket[i_dir]);
                }
            }
        }
        return true;
    };
    if (!process_dataset(0, baseline_methods, baseline_truth, baseline_max_dr) ||
        !process_dataset(1, delta_methods, delta_truth, delta_max_dr))
        return;
    // ===== 4. 写出诊断输出 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建 delta 诊断输出：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("diagnosis_status", "failed").Write();
    TNamed("baseline_prepared_file", baseline_methods.prepared_file.c_str()).Write();
    TNamed("delta_prepared_file", delta_methods.prepared_file.c_str()).Write();
    TNamed("baseline_raw_file", baseline_raw_file).Write();
    TNamed("delta_raw_file", delta_raw_file).Write();
    TNamed("definition",
           "dataset 0=无 δ 基线、1=含 δ；tier=-1 为全样本，0=max_dr<50 μm、1=50..200 μm、"
           "2=>200 μm（max_dr=tree3 电子相对 μ 径迹线 x=kx*z+bx、y=ky*z+by 的最大二维距离，mm）。"
           "position_summary：direction 0=X、1=Y；observable 0=逐层 L0–L4（仅 tier_avalanche_ne>0 "
           "且位置有限；真值=k_true*tierCenter[l]+(track_mid-k_true*z_ref_mm)）、1=主 track"
           "（x/y_track_mm 对 track_mid）、2=track_fit（有限层等权 OLS 在 z_ref 处值对 track_mid）、"
           "3=slope（同一等权 OLS 斜率残差 mrad）、4=slope_q（层电荷 Q_l 加权斜率残差 mrad）；"
           "layer=-1 为非逐层行；unit 0=μm、1=mrad；residual=reco-truth；逐层仅统计 "
           "tier_avalanche_ne[layer]>0 且位置有限的事例，tier_count=该分层事例总数，count=参与"
           "统计的事例数（逐层为真值>0，非逐层等于 tier_count），valid_count=有限残差数；"
           "bias=均值、std=样本标准差(n-1)、rmse=sqrt(mean(res^2))；median=残差中位数；"
           "p50/p68/p95 为 |residual| 的 50/68/95% 分位；tail_gt200_frac 为 |residual|>200 占比；"
           "core 取 |residual-median|<=2*core_q68（core_q68 为 |residual-median| 的 68% 分位），"
           "core_count/core_bias/core_std/core_rmse 为核心子集统计。charge_summary：layer 0..4 "
           "与 -1=Total（Σ_l charge_layer[l]），residual=reco-truth（e），p50/p68/p95 为 "
           "|residual| 分位，count 为分层事例数。event_max_dr 逐事例保存 max_dr_mm 与 tier；"
           "max_dr_summary 保存两种样本 max_dr 分位与三档计数；iter_summary 保存各方法 has_iter "
           "与 iter_unconverged_count（无该分支的方法 has_iter=0、值=-1）。z_ref_mm=2.5。")
        .Write();
    TParameter<int>("method_count", n_methods).Write();
    TParameter<Long64_t>("count", baseline_methods.count).Write();
    TParameter<double>("z_ref_mm", z_ref).Write();
    for (int i_method = 0; i_method < n_methods; ++i_method)
        TNamed(TString::Format("method_%d", i_method).Data(),
               baseline_methods.names[i_method].c_str())
            .Write();
    TTree event_max_dr("event_max_dr", "逐事例 max_dr（tree3 相对 μ 径迹线）");
    int out_dataset = 0, out_entry = 0, out_event = 0, out_electrons = 0, out_tier = 0;
    double out_max_dr_mm = 0.;
    event_max_dr.Branch("dataset", &out_dataset, "dataset/I");
    event_max_dr.Branch("entry", &out_entry, "entry/I");
    event_max_dr.Branch("event", &out_event, "event/I");
    event_max_dr.Branch("n_electrons", &out_electrons, "n_electrons/I");
    event_max_dr.Branch("max_dr_mm", &out_max_dr_mm, "max_dr_mm/D");
    event_max_dr.Branch("tier", &out_tier, "tier/I");
    for (int i_dataset = 0; i_dataset < 2; ++i_dataset) {
        const auto& records = i_dataset == 0 ? baseline_max_dr : delta_max_dr;
        out_dataset = i_dataset;
        for (size_t i_entry = 0; i_entry < records.size(); ++i_entry) {
            out_entry = static_cast<int>(i_entry);
            out_event = records[i_entry].event;
            out_electrons = records[i_entry].n_electrons;
            out_max_dr_mm = records[i_entry].max_dr_mm;
            out_tier = tier_from_max_dr_mm(records[i_entry].max_dr_mm);
            event_max_dr.Fill();
        }
    }
    data->cd();
    event_max_dr.Write();
    data->cd();
    TTree max_dr_summary("max_dr_summary", "max_dr 分位与三档计数；单位 mm");
    int out_summary_dataset = 0;
    Long64_t out_count = 0, out_tier0 = 0, out_tier1 = 0, out_tier2 = 0;
    double out_min = 0., out_p50 = 0., out_p90 = 0., out_p95 = 0., out_p99 = 0., out_max = 0.;
    max_dr_summary.Branch("dataset", &out_summary_dataset, "dataset/I");
    max_dr_summary.Branch("count", &out_count, "count/L");
    max_dr_summary.Branch("min_mm", &out_min, "min_mm/D");
    max_dr_summary.Branch("p50_mm", &out_p50, "p50_mm/D");
    max_dr_summary.Branch("p90_mm", &out_p90, "p90_mm/D");
    max_dr_summary.Branch("p95_mm", &out_p95, "p95_mm/D");
    max_dr_summary.Branch("p99_mm", &out_p99, "p99_mm/D");
    max_dr_summary.Branch("max_mm", &out_max, "max_mm/D");
    max_dr_summary.Branch("tier0_count", &out_tier0, "tier0_count/L");
    max_dr_summary.Branch("tier1_count", &out_tier1, "tier1_count/L");
    max_dr_summary.Branch("tier2_count", &out_tier2, "tier2_count/L");
    for (int i_dataset = 0; i_dataset < 2; ++i_dataset) {
        const auto summary = summarize_max_dr(i_dataset == 0 ? baseline_max_dr : delta_max_dr);
        out_summary_dataset = i_dataset;
        out_count = summary.count;
        out_min = summary.min_mm;
        out_p50 = summary.p50Mm;
        out_p90 = summary.p90Mm;
        out_p95 = summary.p95Mm;
        out_p99 = summary.p99Mm;
        out_max = summary.max_mm;
        out_tier0 = summary.tier_count[0];
        out_tier1 = summary.tier_count[1];
        out_tier2 = summary.tier_count[2];
        max_dr_summary.Fill();
    }
    data->cd();
    max_dr_summary.Write();
    data->cd();
    TTree position_summary("position_summary",
                          "无 δ/含 δ 位置与斜率抗长尾汇总；单位见 unit（0=μm，1=mrad）");
    int pos_ints[11] = {0};
    double pos_doubles[12] = {0.};
    const char* pos_int_names[11] = {"dataset", "tier", "method", "direction", "observable",
                                   "layer", "unit", "tier_count", "count", "valid_count",
                                   "core_count"};
    for (int index = 0; index < 11; ++index)
        position_summary.Branch(pos_int_names[index], &pos_ints[index],
                               TString::Format("%s/I", pos_int_names[index]).Data());
    const char* pos_double_names[12] = {"bias", "std", "rmse", "median", "p50", "p68", "p95",
                                      "tail_gt200_frac", "core_bias", "core_std", "core_rmse",
                                      "core_q68"};
    for (int index = 0; index < 12; ++index)
        position_summary.Branch(pos_double_names[index], &pos_doubles[index],
                               TString::Format("%s/D", pos_double_names[index]).Data());
    for (const auto& row : position_rows) {
        pos_ints[0] = row.i_dataset;
        pos_ints[1] = row.i_tier;
        pos_ints[2] = row.i_method;
        pos_ints[3] = row.i_dir;
        pos_ints[4] = row.observable;
        pos_ints[5] = row.i_layer;
        pos_ints[6] = row.unit;
        pos_ints[7] = row.tier_count;
        pos_ints[8] = row.count;
        pos_ints[9] = row.valid_count;
        pos_ints[10] = row.core_count;
        pos_doubles[0] = row.bias;
        pos_doubles[1] = row.stddev;
        pos_doubles[2] = row.rmse;
        pos_doubles[3] = row.median;
        pos_doubles[4] = row.p50;
        pos_doubles[5] = row.p68;
        pos_doubles[6] = row.p95;
        pos_doubles[7] = row.tail_fraction;
        pos_doubles[8] = row.core_bias;
        pos_doubles[9] = row.core_std;
        pos_doubles[10] = row.core_rmse;
        pos_doubles[11] = row.core_q68;
        position_summary.Fill();
    }
    data->cd();
    position_summary.Write();
    data->cd();
    TTree charge_summary("charge_summary", "无 δ/含 δ 电荷抗长尾汇总；单位 e");
    int charge_ints[6] = {0};
    double charge_doubles[6] = {0.};
    const char* charge_int_names[6] = {"dataset", "tier", "method", "direction", "layer", "count"};
    for (int index = 0; index < 6; ++index)
        charge_summary.Branch(charge_int_names[index], &charge_ints[index],
                             TString::Format("%s/I", charge_int_names[index]).Data());
    const char* charge_double_names[6] = {"bias_e", "std_e", "rmse_e", "p50_e", "p68_e", "p95_e"};
    for (int index = 0; index < 6; ++index)
        charge_summary.Branch(charge_double_names[index], &charge_doubles[index],
                             TString::Format("%s/D", charge_double_names[index]).Data());
    for (const auto& row : charge_rows) {
        charge_ints[0] = row.i_dataset;
        charge_ints[1] = row.i_tier;
        charge_ints[2] = row.i_method;
        charge_ints[3] = row.i_dir;
        charge_ints[4] = row.i_layer;
        charge_ints[5] = row.count;
        charge_doubles[0] = row.bias;
        charge_doubles[1] = row.stddev;
        charge_doubles[2] = row.rmse;
        charge_doubles[3] = row.p50;
        charge_doubles[4] = row.p68;
        charge_doubles[5] = row.p95;
        charge_summary.Fill();
    }
    data->cd();
    charge_summary.Write();
    data->cd();
    TTree iter_summary("iter_summary", "按数据集与方法保存迭代未收敛数");
    int iter_dataset = 0, iter_method = 0, iter_has = 0;
    Long64_t iter_unconverged = -1, iter_count = 0;
    iter_summary.Branch("dataset", &iter_dataset, "dataset/I");
    iter_summary.Branch("method", &iter_method, "method/I");
    iter_summary.Branch("has_iter", &iter_has, "has_iter/I");
    iter_summary.Branch("unconverged_count", &iter_unconverged, "unconverged_count/L");
    iter_summary.Branch("count", &iter_count, "count/L");
    for (int i_dataset = 0; i_dataset < 2; ++i_dataset) {
        const auto& methods = i_dataset == 0 ? baseline_methods : delta_methods;
        iter_dataset = i_dataset;
        for (int i_method = 0; i_method < n_methods; ++i_method) {
            iter_method = i_method;
            iter_has = methods.has_iter[i_method];
            iter_unconverged = methods.iter_counts[i_method];
            iter_count = methods.count;
            iter_summary.Fill();
        }
    }
    data->cd();
    iter_summary.Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存 delta 诊断输出：" << output_file << '\n';
        return;
    }
    data->cd();
    TNamed("diagnosis_status", "success").Write("", TObject::kOverwrite);
}
