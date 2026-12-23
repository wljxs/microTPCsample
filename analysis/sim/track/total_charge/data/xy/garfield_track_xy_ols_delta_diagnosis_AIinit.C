#include "../../../../public/DeltaDiagnostics_AIinit.h"

#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>
#include <TSystem.h>

// 输入约定：baselineResultFiles/deltaResultFiles 分别为无 δ 与含 δ 同一组总波形方法结果
// （顺序为 global_ols、mid_cell_ols、seg_cell_ols、seg_cell_gain_ols、seg_cell_zcubic_ols、
// seg_cell_zbin_ols，方法名需一致；各含 data/solve_status、data/method_name、
// data/prepared_file、data/charges 与 data/summary）；baselineRawFile/deltaRawFile 为对应
// 原始径迹文件（tree 含 event/kx/bx/ky/by，tree3 含 event/xe0/ye0/ze0）。真值
// tier_avalanche_ne[5] 与 event 从 prepared_file 的 data/observations 读取；本宏计算每事例
// max_dr 并按 <50 μm、50..200 μm、>200 μm 三档分层，输出无 δ/含 δ 五层与总电荷抗长尾指标
// （p50/p68/p95、中位数±2×68% 分位核心统计）；总波形方法无盲迭代与位置重建，输出
// iter_summary 记 has_iter=0（未收敛数为 -1）仅作统一口径占位。
void garfield_track_xy_ols_delta_diagnosis_AIinit(
    const std::vector<std::string>& baseline_result_files,
    const std::vector<std::string>& delta_result_files, const char* baseline_raw_file,
    const char* delta_raw_file, const char* output_file) {
    using namespace TrackDeltaDiagnostics;
    const int nLayers = 5;
    const int n_methods = static_cast<int>(baseline_result_files.size());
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
        std::vector<int> events;
        std::vector<Long64_t> truth;
    };
    struct ChargeRow {
        int i_dataset = 0, i_tier = -1, i_method = 0, i_layer = -1;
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
            auto* charges = result.Get<TTree>("data/charges");
            if (result.IsZombie() || !status || !method_key || !prepared_key || !charges ||
                std::string(status->GetTitle()) != "success" ||
                std::string(prepared_key->GetTitle()).empty()) {
                std::cerr << "无法读取方法结果：" << files[i_method] << '\n';
                return false;
            }
            if (i_method == 0) {
                set.prepared_file = prepared_key->GetTitle();
                set.count = charges->GetEntries();
            } else if (set.prepared_file != prepared_key->GetTitle() ||
                       set.count != charges->GetEntries()) {
                std::cerr << "方法结果 prepared_file 或 charges 条目不一致：" << files[i_method]
                          << '\n';
                return false;
            }
            set.names.push_back(method_key->GetTitle());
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
        std::cerr << "max_dr 事例数与方法结果 charges 条目数不一致。\n";
        return;
    }
    auto load_prepared = [&](const std::string& path, PreparedTruth& truth) -> bool {
        TFile prepared(path.c_str(), "READ");
        const auto* prepare_status = prepared.Get<TNamed>("data/prepare_status");
        auto* observations = prepared.Get<TTree>("data/observations");
        const auto* prepared_count = prepared.Get<TParameter<Long64_t>>("data/count");
        if (prepared.IsZombie() || !prepare_status || !observations || !prepared_count ||
            std::string(prepare_status->GetTitle()) != "success") {
            std::cerr << "无法读取准备文件：" << path << '\n';
            return false;
        }
        const Long64_t entries = observations->GetEntries();
        if (prepared_count->GetVal() != entries || entries != baseline_methods.count) {
            std::cerr << "准备文件 count 与 observations 或方法 count 不一致：" << path << '\n';
            return false;
        }
        observations->SetBranchStatus("*", 0);
        for (const char* name : {"event", "tier_avalanche_ne"}) {
            if (!observations->GetBranch(name)) {
                std::cerr << "准备文件 observations 缺少分支 " << name << "：" << path << '\n';
                return false;
            }
            observations->SetBranchStatus(name, 1);
        }
        int event = 0;
        Long64_t ne[5]{};
        observations->SetBranchAddress("event", &event);
        observations->SetBranchAddress("tier_avalanche_ne", ne);
        truth.events.resize(entries);
        truth.truth.resize(static_cast<size_t>(entries) * nLayers);
        for (Long64_t i_entry = 0; i_entry < entries; ++i_entry) {
            if (observations->GetEntry(i_entry) <= 0) {
                std::cerr << "读取准备事例失败：" << path << '\n';
                return false;
            }
            truth.events[i_entry] = event;
            for (int i_layer = 0; i_layer < nLayers; ++i_layer)
                truth.truth[static_cast<size_t>(i_entry) * nLayers + i_layer] = ne[i_layer];
        }
        return true;
    };
    PreparedTruth baseline_truth, delta_truth;
    if (!load_prepared(baseline_methods.prepared_file, baseline_truth) ||
        !load_prepared(delta_methods.prepared_file, delta_truth))
        return;
    for (Long64_t i_entry = 0; i_entry < baseline_methods.count; ++i_entry) {
        if (baseline_truth.events[i_entry] != baseline_max_dr[i_entry].event ||
            delta_truth.events[i_entry] != delta_max_dr[i_entry].event) {
            std::cerr << "prepared 与原始 tree 事例号不一致（entry=" << i_entry << "）。\n";
            return;
        }
    }
    // ===== 3. 逐方法累加无 δ/含 δ 全样本与三档分层电荷残差 =====
    std::vector<ChargeRow> charge_rows;
    auto process_dataset = [&](int i_dataset, const MethodSet& methods,
                              const std::vector<MaxDrRecord>& max_dr) -> bool {
        const Long64_t entries = static_cast<Long64_t>(max_dr.size());
        for (int i_method = 0; i_method < n_methods; ++i_method) {
            TFile result(methods.files[i_method].c_str(), "READ");
            auto* charges = result.Get<TTree>("data/charges");
            if (!charges || charges->GetEntries() != entries) {
                std::cerr << "无法读取方法 charges：" << methods.files[i_method] << '\n';
                return false;
            }
            charges->SetBranchStatus("*", 0);
            for (const char* name : {"event", "q_true", "q_reco", "q_reco_total"})
                charges->SetBranchStatus(name, 1);
            int event = 0;
            double q_true[5]{}, q_reco[5]{}, q_reco_total = 0.;
            charges->SetBranchAddress("event", &event);
            charges->SetBranchAddress("q_true", q_true);
            charges->SetBranchAddress("q_reco", q_reco);
            charges->SetBranchAddress("q_reco_total", &q_reco_total);
            ResidualBucket charge_bucket[5], charge_total_bucket;
            Long64_t tier_event_count[3]{};
            for (Long64_t i_entry = 0; i_entry < entries; ++i_entry) {
                if (charges->GetEntry(i_entry) <= 0) {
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
                double truth_total = 0.;
                for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                    truth_total += q_true[i_layer];
                    charge_bucket[i_layer].add(i_tier, q_reco[i_layer] - q_true[i_layer]);
                }
                charge_total_bucket.add(i_tier, q_reco_total - truth_total);
            }
            auto emit_charge = [&](int i_layer, const ResidualBucket& bucket) {
                auto emit_slice = [&](int slice_tier, Long64_t slice_events,
                                     const std::vector<double>& residuals) {
                    const ResidualStats stats = compute_residual_stats(residuals);
                    ChargeRow row;
                    row.i_dataset = i_dataset;
                    row.i_tier = slice_tier;
                    row.i_method = i_method;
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
            for (int i_layer = 0; i_layer < nLayers; ++i_layer)
                emit_charge(i_layer, charge_bucket[i_layer]);
            emit_charge(-1, charge_total_bucket);
        }
        return true;
    };
    if (!process_dataset(0, baseline_methods, baseline_max_dr) ||
        !process_dataset(1, delta_methods, delta_max_dr))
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
           "charge_summary：method 为输入顺序编号；layer 0..4 与 -1=Total（q_reco_total-q_true_total；"
           "单层 q_reco[l]-q_true[l]，真值 q_true=tier_avalanche_ne[l]），单位 e；count 为分层事例数；"
           "bias=均值、std=样本标准差(n-1)、rmse=sqrt(mean(res^2))；p50/p68/p95 为 |residual| 的"
           "50/68/95% 分位。event_max_dr 逐事例保存 max_dr_mm 与 tier；max_dr_summary 保存两种"
           "样本 max_dr 分位与三档计数；总波形方法无盲迭代，iter_summary 全部 has_iter=0、"
           "unconverged_count=-1。")
        .Write();
    TParameter<int>("method_count", n_methods).Write();
    TParameter<Long64_t>("count", baseline_methods.count).Write();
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
    TTree charge_summary("charge_summary", "无 δ/含 δ 电荷抗长尾汇总；单位 e");
    int out_charge_dataset = 0, out_charge_tier = -1, out_charge_method = 0;
    int out_charge_layer = -1, out_charge_count = 0;
    double out_charge_bias = 0., out_charge_std = 0., out_charge_rmse = 0.;
    double out_charge_p50 = 0., out_charge_p68 = 0., out_charge_p95 = 0.;
    charge_summary.Branch("dataset", &out_charge_dataset, "dataset/I");
    charge_summary.Branch("tier", &out_charge_tier, "tier/I");
    charge_summary.Branch("method", &out_charge_method, "method/I");
    charge_summary.Branch("layer", &out_charge_layer, "layer/I");
    charge_summary.Branch("count", &out_charge_count, "count/I");
    charge_summary.Branch("bias_e", &out_charge_bias, "bias_e/D");
    charge_summary.Branch("std_e", &out_charge_std, "std_e/D");
    charge_summary.Branch("rmse_e", &out_charge_rmse, "rmse_e/D");
    charge_summary.Branch("p50_e", &out_charge_p50, "p50_e/D");
    charge_summary.Branch("p68_e", &out_charge_p68, "p68_e/D");
    charge_summary.Branch("p95_e", &out_charge_p95, "p95_e/D");
    for (const auto& row : charge_rows) {
        out_charge_dataset = row.i_dataset;
        out_charge_tier = row.i_tier;
        out_charge_method = row.i_method;
        out_charge_layer = row.i_layer;
        out_charge_count = row.count;
        out_charge_bias = row.bias;
        out_charge_std = row.stddev;
        out_charge_rmse = row.rmse;
        out_charge_p50 = row.p50;
        out_charge_p68 = row.p68;
        out_charge_p95 = row.p95;
        charge_summary.Fill();
    }
    data->cd();
    charge_summary.Write();
    data->cd();
    TTree iter_summary("iter_summary", "总波形方法无盲迭代，统一占位");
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
