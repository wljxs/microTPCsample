#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <iostream>
#include <string>
#include <vector>

// 输入：同一批验证事例的 2 个以上独立方法结果；各含 data/solve_status、data/method_name、
// data/prepared_file、data/events、data/summary（位置）、data/has_charge；有电荷的方法另含
// data/charge_summary 与 data/fit_summary。本宏按 prepared_file 与 event 序列核对一致，
// 汇总 data/summary（位置）、data/charge_summary（五层电荷，仅 has_charge=1 方法）和
// data/fit_summary（波形残差），并写 data/method_%d、data/method_count。
void garfield_se_strip_xy_ols_comparison_AIinit(const std::vector<std::string>& vec_result_files,
                                                const char* output_file) {
    const int n_methods = static_cast<int>(vec_result_files.size());
    if (n_methods < 2) {
        std::cerr << "至少需要两个独立方法结果。\n";
        return;
    }
    struct PositionRow {
        int i_method;
        int direction;
        int weight_mode;
        int truth_kind;
        int layer;
        int count;
        int valid_count;
        double bias;
        double std_dev;
        double rmse;
    };
    struct ChargeRow {
        int i_method;
        int direction;
        int metric;
        int count;
        double bias;
        double std_dev;
        double rmse;
    };
    struct FitRow {
        int i_method;
        int direction;
        long long strip_count;
        double relative_residual;
    };
    std::vector<std::string> vec_method_names(n_methods);
    std::vector<PositionRow> vec_position_rows;
    std::vector<ChargeRow> vec_charge_rows;
    std::vector<FitRow> vec_fit_rows;
    std::string prepared_file;
    std::vector<int> vec_reference_events;
    for (int i_method = 0; i_method < n_methods; ++i_method) {
        TFile file_in(vec_result_files[i_method].c_str(), "READ");
        const auto* p_status = file_in.Get<TNamed>("data/solve_status");
        const auto* p_method_name = file_in.Get<TNamed>("data/method_name");
        const auto* p_prepared_file = file_in.Get<TNamed>("data/prepared_file");
        auto* t_events = file_in.Get<TTree>("data/events");
        auto* t_summary = file_in.Get<TTree>("data/summary");
        const auto* p_has_charge = file_in.Get<TParameter<int>>("data/has_charge");
        if (file_in.IsZombie() || !p_status || !p_method_name || !p_prepared_file || !t_events || !t_summary ||
            !p_has_charge || std::string(p_status->GetTitle()) != "success") {
            std::cerr << "无法读取方法结果：" << vec_result_files[i_method] << '\n';
            return;
        }
        if (i_method == 0)
            prepared_file = p_prepared_file->GetTitle();
        else if (prepared_file != p_prepared_file->GetTitle()) {
            std::cerr << "方法结果对应的 prepared_file 不一致：" << vec_result_files[i_method] << '\n';
            return;
        }
        vec_method_names[i_method] = p_method_name->GetTitle();
        int event_id = 0;
        t_events->SetBranchAddress("event", &event_id);
        const Long64_t n_entries = t_events->GetEntries();
        std::vector<int> vec_events(n_entries);
        for (Long64_t i_entry = 0; i_entry < n_entries; ++i_entry) {
            t_events->GetEntry(i_entry);
            vec_events[i_entry] = event_id;
        }
        if (i_method == 0) {
            vec_reference_events = vec_events;
        } else if (vec_events != vec_reference_events) {
            std::cerr << "方法结果事例序列不一致：" << vec_result_files[i_method] << '\n';
            return;
        }
        int direction = 0;
        int weight_mode = 0;
        int truth_kind = 0;
        int layer = 0;
        int row_count = 0;
        int valid_count = 0;
        double bias = 0.;
        double std_dev = 0.;
        double rmse = 0.;
        t_summary->SetBranchAddress("direction", &direction);
        t_summary->SetBranchAddress("weight_mode", &weight_mode);
        t_summary->SetBranchAddress("truth_kind", &truth_kind);
        t_summary->SetBranchAddress("layer", &layer);
        t_summary->SetBranchAddress("count", &row_count);
        t_summary->SetBranchAddress("valid_count", &valid_count);
        t_summary->SetBranchAddress("bias_um", &bias);
        t_summary->SetBranchAddress("std_um", &std_dev);
        t_summary->SetBranchAddress("rmse_um", &rmse);
        const Long64_t n_summary_entries = t_summary->GetEntries();
        if (n_summary_entries <= 0) {
            std::cerr << "方法位置 summary 为空：" << vec_result_files[i_method] << '\n';
            return;
        }
        for (Long64_t i_entry = 0; i_entry < n_summary_entries; ++i_entry) {
            t_summary->GetEntry(i_entry);
            vec_position_rows.push_back(PositionRow{i_method, direction, weight_mode, truth_kind, layer,
                                               row_count, valid_count, bias, std_dev, rmse});
        }
        if (p_has_charge->GetVal() != 0) {
            auto* t_charge_summary = file_in.Get<TTree>("data/charge_summary");
            auto* t_fit_summary = file_in.Get<TTree>("data/fit_summary");
            if (!t_charge_summary || !t_fit_summary) {
                std::cerr << "缺少方法电荷或波形残差汇总：" << vec_result_files[i_method] << '\n';
                return;
            }
            int charge_direction = 0;
            int metric = 0;
            int charge_count = 0;
            double charge_bias = 0.;
            double charge_std = 0.;
            double charge_rmse = 0.;
            t_charge_summary->SetBranchAddress("direction", &charge_direction);
            t_charge_summary->SetBranchAddress("metric", &metric);
            t_charge_summary->SetBranchAddress("count", &charge_count);
            t_charge_summary->SetBranchAddress("bias_e", &charge_bias);
            t_charge_summary->SetBranchAddress("std_e", &charge_std);
            t_charge_summary->SetBranchAddress("rmse_e", &charge_rmse);
            const Long64_t n_charge_entries = t_charge_summary->GetEntries();
            if (n_charge_entries <= 0) {
                std::cerr << "方法电荷 summary 为空：" << vec_result_files[i_method] << '\n';
                return;
            }
            for (Long64_t i_entry = 0; i_entry < n_charge_entries; ++i_entry) {
                t_charge_summary->GetEntry(i_entry);
                vec_charge_rows.push_back(ChargeRow{i_method, charge_direction, metric, charge_count,
                                               charge_bias, charge_std, charge_rmse});
            }
            int fit_direction = 0;
            long long strip_count = 0;
            double relative_residual = 0.;
            t_fit_summary->SetBranchAddress("direction", &fit_direction);
            t_fit_summary->SetBranchAddress("strip_count", &strip_count);
            t_fit_summary->SetBranchAddress("relative_residual_rms", &relative_residual);
            const Long64_t n_fit_entries = t_fit_summary->GetEntries();
            if (n_fit_entries <= 0) {
                std::cerr << "方法波形残差 summary 为空：" << vec_result_files[i_method] << '\n';
                return;
            }
            for (Long64_t i_entry = 0; i_entry < n_fit_entries; ++i_entry) {
                t_fit_summary->GetEntry(i_entry);
                vec_fit_rows.push_back(FitRow{i_method, fit_direction, strip_count, relative_residual});
            }
        }
    }
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建单读出条方法比较输出：" << output_file << '\n';
        return;
    }
    auto* dir_data = file_out.mkdir("data");
    dir_data->cd();
    TNamed("compare_status", "failed").Write();
    TNamed("prepared_file", prepared_file.c_str()).Write();
    TNamed("definition",
           "按 prepared_file 与 event 序列核对各独立方法结果一致；summary 汇总 X/Y、signed/clipped、"
           "逐层 L0–L4 与 layer=-1 总计的位置 Bias/SD/RMSE（μm，truth_kind=0 对 x0/y0，1 对 xe1/ye1）；"
           "charge_summary 汇总 has_charge=1 方法的 Emit/Crosstalk/Total（e，metric 0/1/2）；"
           "fit_summary 汇总相对波形残差 RMS；method 为输入文件顺序编号，方法名见 data/method_%d。")
        .Write();
    TTree t_summary("summary", "四方法位置汇总；单位 μm");
    int out_method = 0;
    int out_direction = 0;
    int out_weight_mode = 0;
    int out_truth_kind = 0;
    int out_layer = 0;
    int out_count = 0;
    int out_valid_count = 0;
    double out_bias = 0.;
    double out_std = 0.;
    double out_rmse = 0.;
    t_summary.Branch("method", &out_method);
    t_summary.Branch("direction", &out_direction);
    t_summary.Branch("weight_mode", &out_weight_mode);
    t_summary.Branch("truth_kind", &out_truth_kind);
    t_summary.Branch("layer", &out_layer);
    t_summary.Branch("count", &out_count);
    t_summary.Branch("valid_count", &out_valid_count);
    t_summary.Branch("bias_um", &out_bias);
    t_summary.Branch("std_um", &out_std);
    t_summary.Branch("rmse_um", &out_rmse);
    for (const auto& row : vec_position_rows) {
        out_method = row.i_method;
        out_direction = row.direction;
        out_weight_mode = row.weight_mode;
        out_truth_kind = row.truth_kind;
        out_layer = row.layer;
        out_count = row.count;
        out_valid_count = row.valid_count;
        out_bias = row.bias;
        out_std = row.std_dev;
        out_rmse = row.rmse;
        t_summary.Fill();
    }
    t_summary.Write();
    dir_data->cd();
    TTree t_charge_summary("charge_summary", "解电荷方法汇总；单位 e；metric 0=Emit,1=Crosstalk,2=Total");
    int charge_method = 0;
    int charge_direction = 0;
    int charge_metric = 0;
    int charge_count = 0;
    double charge_bias = 0.;
    double charge_std = 0.;
    double charge_rmse = 0.;
    t_charge_summary.Branch("method", &charge_method);
    t_charge_summary.Branch("direction", &charge_direction);
    t_charge_summary.Branch("metric", &charge_metric);
    t_charge_summary.Branch("count", &charge_count);
    t_charge_summary.Branch("bias_e", &charge_bias);
    t_charge_summary.Branch("std_e", &charge_std);
    t_charge_summary.Branch("rmse_e", &charge_rmse);
    for (const auto& row : vec_charge_rows) {
        charge_method = row.i_method;
        charge_direction = row.direction;
        charge_metric = row.metric;
        charge_count = row.count;
        charge_bias = row.bias;
        charge_std = row.std_dev;
        charge_rmse = row.rmse;
        t_charge_summary.Fill();
    }
    t_charge_summary.Write();
    dir_data->cd();
    TTree t_fit_summary("fit_summary", "解电荷方法相对波形残差 RMS 汇总");
    int fit_method = 0;
    int fit_direction = 0;
    long long fit_strip_count = 0;
    double fit_relative = 0.;
    t_fit_summary.Branch("method", &fit_method);
    t_fit_summary.Branch("direction", &fit_direction);
    t_fit_summary.Branch("strip_count", &fit_strip_count);
    t_fit_summary.Branch("relative_residual_rms", &fit_relative);
    for (const auto& row : vec_fit_rows) {
        fit_method = row.i_method;
        fit_direction = row.direction;
        fit_strip_count = row.strip_count;
        fit_relative = row.relative_residual;
        t_fit_summary.Fill();
    }
    t_fit_summary.Write();
    dir_data->cd();
    for (int i_method = 0; i_method < n_methods; ++i_method)
        TNamed(TString::Format("method_%d", i_method).Data(), vec_method_names[i_method].c_str()).Write();
    TParameter<int>("method_count", n_methods).Write();
    if (file_out.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存单读出条方法比较输出：" << output_file << '\n';
        return;
    }
    dir_data->cd();
    TNamed("compare_status", "success").Write("", TObject::kOverwrite);
}
