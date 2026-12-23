#include "PositionChargeGlsUtils_AIinit.h"

#include <TSystem.h>

#include <iostream>
#include <map>

// 统一数值比较入口：接收同一 prepared.root 派生的任意两个或更多独立方法结果，
// 按事例号配对核对真值 ne，输出各方法在全验证/未见来源与各相位组的偏差、样本 SD 和 RMSE。
void garfield_position_charge_comparison_AIinit(const std::vector<std::string>& vec_method_files,
                                                const char* output_file) {
    using namespace PositionChargeGls;
    if (vec_method_files.size() < 2)
        throw std::runtime_error("比较入口至少需要两个方法结果文件");

    struct EventRecord {
        int ne = 0;
        int phase = 0;
        bool unseen = false;
        double residual = 0.;
    };
    struct MethodData {
        std::string name;
        std::string file;
        std::map<int, EventRecord> by_event;
    };

    std::string ref_prepared;
    std::vector<MethodData> vec_methods;
    vec_methods.reserve(vec_method_files.size());
    for (const auto& file_path : vec_method_files) {
        TFile f(file_path.c_str(), "READ");
        if (f.IsZombie())
            throw std::runtime_error("无法打开方法文件：" + file_path);
        const auto* p_status = f.Get<TNamed>("data/solve_status");
        const auto* name = f.Get<TNamed>("data/method_name");
        const auto* p_prepared = f.Get<TNamed>("data/prepared_file");
        auto* t_in_events = f.Get<TTree>("data/events");
        if (!p_status || TString(p_status->GetTitle()) != "success" || !name || !p_prepared || !t_in_events)
            throw std::runtime_error("方法文件缺少有效状态、名称、准备路径或事例树：" + file_path);
        if (ref_prepared.empty())
            ref_prepared = p_prepared->GetTitle();
        else if (ref_prepared != p_prepared->GetTitle())
            throw std::runtime_error("方法文件对应的 prepared_file 不一致：" + file_path);

        MethodData method_data;
        method_data.name = name->GetTitle();
        method_data.file = file_path;
        int event_key = 0, ne = 0, phase = 0;
        bool unseen = false;
        double charge_residual = 0.;
        t_in_events->SetBranchAddress("event", &event_key);
        t_in_events->SetBranchAddress("ne", &ne);
        t_in_events->SetBranchAddress("phase", &phase);
        t_in_events->SetBranchAddress("unseen_source", &unseen);
        t_in_events->SetBranchAddress("charge_residual", &charge_residual);
        for (Long64_t i_entry = 0; i_entry < t_in_events->GetEntries(); ++i_entry) {
            if (t_in_events->GetEntry(i_entry) <= 0)
                throw std::runtime_error("读取方法事例失败：" + file_path);
            method_data.by_event[event_key] = {ne, phase, unseen, charge_residual};
        }
        vec_methods.push_back(std::move(method_data));
    }

    // 取所有方法的共同验证事例并核对真值一致
    std::vector<int> vec_common_events;
    for (const auto& item : vec_methods[0].by_event) {
        const int event_id = item.first;
        const EventRecord& event_rec_ref = item.second;
        bool all_have = true;
        for (size_t i_method = 1; i_method < vec_methods.size(); ++i_method) {
            const auto it = vec_methods[i_method].by_event.find(event_id);
            if (it == vec_methods[i_method].by_event.end()) {
                all_have = false;
                break;
            }
            if (it->second.ne != event_rec_ref.ne || it->second.phase != event_rec_ref.phase || it->second.unseen != event_rec_ref.unseen)
                throw std::runtime_error("配对事例的真值或分组字段不一致，event=" + std::to_string(event_id));
        }
        if (all_have)
            vec_common_events.push_back(event_id);
    }
    if (vec_common_events.empty())
        throw std::runtime_error("所选方法没有共同验证事例");

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie())
        throw std::runtime_error(std::string("无法创建输出文件：") + output_file);
    auto* p_data = file_out.mkdir("data");
    p_data->cd();
    TNamed named_status("solve_status", "failed");
    named_status.Write();
    TNamed("prepared_file", ref_prepared.c_str()).Write();
    TParameter<Long64_t>("paired_event_count", static_cast<Long64_t>(vec_common_events.size())).Write();

    std::string out_method;
    int out_pop = 0;
    int out_pg = 0;
    Long64_t out_count = 0;
    double out_bias = 0.;
    double out_sd = 0.;
    double out_rmse = 0.;
    TTree t_summary("summary", "多方法配对电荷统计（population: 0=全验证,1=未见来源; phase_group: 0=全,1=中心侧,2=条间侧）");
    t_summary.Branch("method", &out_method);
    t_summary.Branch("population", &out_pop);
    t_summary.Branch("phase_group", &out_pg);
    t_summary.Branch("count", &out_count);
    t_summary.Branch("bias_e", &out_bias);
    t_summary.Branch("sd_e", &out_sd);
    t_summary.Branch("rmse_e", &out_rmse);

    for (const auto& method_data : vec_methods) {
        std::vector<double> arr_buckets[2][3];
        for (int event_id : vec_common_events) {
            const auto& event_rec = method_data.by_event.at(event_id);
            const int i_phase_group = (event_rec.phase == 1 || event_rec.phase == 2) ? 1 : 2;
            const int max_pop = event_rec.unseen ? 1 : 0;
            for (int i_pop = 0; i_pop <= max_pop; ++i_pop) {
                for (int i_group : {0, i_phase_group})
                    arr_buckets[i_pop][i_group].push_back(event_rec.residual);
            }
        }
        out_method = method_data.name;
        for (int i_pop = 0; i_pop < 2; ++i_pop) {
            for (int i_group = 0; i_group < 3; ++i_group) {
                out_pop = i_pop;
                out_pg = i_group;
                out_count = static_cast<Long64_t>(arr_buckets[i_pop][i_group].size());
                compute_stats(arr_buckets[i_pop][i_group], out_bias, out_sd, out_rmse);
                t_summary.Fill();
            }
        }
        double bias_all = 0., sd_all = 0., rmse_all = 0.;
        double bias_unseen = 0., sd_unseen = 0., rmse_unseen = 0.;
        compute_stats(arr_buckets[0][0], bias_all, sd_all, rmse_all);
        compute_stats(arr_buckets[1][0], bias_unseen, sd_unseen, rmse_unseen);
        std::cout << "  [" << method_data.name << "] paired=" << vec_common_events.size()
                  << " all RMSE=" << rmse_all << " e | unseen RMSE=" << rmse_unseen << " e\n";
    }

    p_data->cd();
    t_summary.Write();
    named_status.SetTitle("success");
    named_status.Write("", TObject::kOverwrite);
    file_out.Close();
}
