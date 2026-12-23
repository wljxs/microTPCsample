#include "ObservedYPhaseUtils_AIinit.h"

#include <iostream>
#include <map>
#include <TSystem.h>

// 统一数值比较入口：接收同一 prepared.root 派生的任意两个或更多独立方法结果，
// 按事例号和方向（X/Y）配对核对真值，输出五层（layer=0..4）与总电荷（layer=-1）的偏差、SD 和 RMSE。
void garfield_track1_obs_y_phase_comparison_AIinit(const std::vector<std::string>& method_files,
                                                   const char* output_file) {
    using namespace Track1ObsYPhase;
    if (method_files.size() < 2)
        throw std::runtime_error("比较入口至少需要两个方法文件");

    struct Row {
        double total_truth = 0.;
        double layer_res[kLayers]{};
        double total_res = 0.;
    };
    struct MethodData {
        std::string name;
        std::map<std::pair<int, int>, Row> by_key; // (event, direction)
    };

    std::string ref_prepared;
    std::vector<MethodData> methods;
    for (const auto& path : method_files) {
        TFile f(path.c_str(), "READ");
        if (f.IsZombie())
            throw std::runtime_error("无法打开方法文件：" + path);
        const auto* status = f.Get<TNamed>("data/solve_status");
        const auto* name = f.Get<TNamed>("data/method_name");
        const auto* prep = f.Get<TNamed>("data/prepared_file");
        auto* tree = f.Get<TTree>("data/events");
        if (!status || TString(status->GetTitle()) != "success" || !name || !prep || !tree)
            throw std::runtime_error("方法文件缺少有效元数据或事例树：" + path);
        if (ref_prepared.empty())
            ref_prepared = prep->GetTitle();
        else if (ref_prepared != prep->GetTitle())
            throw std::runtime_error("方法文件对应的 prepared_file 不一致：" + path);

        MethodData md;
        md.name = name->GetTitle();
        int ev = 0, dir = 0;
        double tot_truth = 0., tot_res = 0.;
        double l_res[kLayers]{};
        tree->SetBranchAddress("event", &ev);
        tree->SetBranchAddress("direction", &dir);
        tree->SetBranchAddress("total_truth", &tot_truth);
        tree->SetBranchAddress("charge_residual", l_res);
        tree->SetBranchAddress("total_residual", &tot_res);
        for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
            if (tree->GetEntry(i) <= 0)
                throw std::runtime_error("读取方法事例失败：" + path);
            Row r;
            r.total_truth = tot_truth;
            r.total_res = tot_res;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                r.layer_res[i_layer] = l_res[i_layer];
            md.by_key[{ev, dir}] = r;
        }
        methods.push_back(std::move(md));
    }

    std::vector<std::pair<int, int>> common_keys;
    for (const auto& item : methods[0].by_key) {
        const auto& key = item.first;
        const auto& row0 = item.second;
        bool are_all_present = true;
        for (size_t i_method = 1; i_method < methods.size(); ++i_method) {
            const auto it = methods[i_method].by_key.find(key);
            if (it == methods[i_method].by_key.end()) {
                are_all_present = false;
                break;
            }
            if (std::fabs(it->second.total_truth - row0.total_truth) > 1.e-9)
                throw std::runtime_error("配对事例总真值不一致");
        }
        if (are_all_present)
            common_keys.push_back(key);
    }
    if (common_keys.empty())
        throw std::runtime_error("没有共同配对事例");

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie())
        throw std::runtime_error(std::string("无法创建输出文件：") + output_file);
    auto* data = output.mkdir("data");
    data->cd();
    TNamed solve_status("solve_status", "failed");
    solve_status.Write();
    TNamed("prepared_file", ref_prepared.c_str()).Write();

    std::string out_method;
    int out_dir = 0;
    int out_layer = -1;
    Long64_t out_count = 0;
    double out_bias = 0.;
    double out_sd = 0.;
    double out_rmse = 0.;
    TTree summary("summary", "多方法配对统计（direction: 0=X,1=Y; layer: -1=总电荷, 0..4=物理层），单位电子");
    summary.Branch("method", &out_method);
    summary.Branch("direction", &out_dir);
    summary.Branch("layer", &out_layer);
    summary.Branch("count", &out_count);
    summary.Branch("bias_e", &out_bias);
    summary.Branch("sd_e", &out_sd);
    summary.Branch("rmse_e", &out_rmse);

    for (const auto& md : methods) {
        std::vector<double> tot_buf[kDirs];
        std::vector<double> layer_buf[kDirs][kLayers];
        for (const auto& key : common_keys) {
            const int i_dir = key.second;
            const auto& row = md.by_key.at(key);
            tot_buf[i_dir].push_back(row.total_res);
            for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                layer_buf[i_dir][i_layer].push_back(row.layer_res[i_layer]);
        }
        out_method = md.name;
        double rx_tot = 0., ry_tot = 0., rx_l0 = 0., rx_l2 = 0.;
        for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
            out_dir = i_dir;
            out_layer = -1;
            out_count = static_cast<Long64_t>(tot_buf[i_dir].size());
            compute_stats(tot_buf[i_dir], out_bias, out_sd, out_rmse);
            summary.Fill();
            if (i_dir == 0)
                rx_tot = out_rmse;
            else
                ry_tot = out_rmse;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                out_layer = i_layer;
                out_count = static_cast<Long64_t>(layer_buf[i_dir][i_layer].size());
                compute_stats(layer_buf[i_dir][i_layer], out_bias, out_sd, out_rmse);
                summary.Fill();
                if (i_dir == 0 && i_layer == 0)
                    rx_l0 = out_rmse;
                if (i_dir == 0 && i_layer == 2)
                    rx_l2 = out_rmse;
            }
        }
        std::cout << "  [" << md.name << "] total RMSE X=" << rx_tot << " / Y=" << ry_tot
                  << " e | X L0=" << rx_l0 << ", L2=" << rx_l2 << " e\n";
    }

    data->cd();
    summary.Write();
    solve_status.SetTitle("success");
    solve_status.Write("", TObject::kOverwrite);
    output.Close();
}
