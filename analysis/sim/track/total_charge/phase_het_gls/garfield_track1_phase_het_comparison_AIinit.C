#include "PhaseHetGlsUtils_AIinit.h"

#include <iomanip>
#include <iostream>
#include <map>
#include <TSystem.h>

// 统一配对比较入口：按 (event, direction) 配对所有独立方法，输出总电荷与五层（L0..L4）的偏差、SD 和 RMSE。
void garfield_track1_phase_het_comparison_AIinit(const std::vector<std::string>& method_files,
                                                 const char* output_file) {
    using namespace Track1PhaseHet;
    if (method_files.size() < 2)
        throw std::runtime_error("至少需要 2 个方法文件");

    struct EventRes {
        double tot_res = 0.;
        std::array<double, kLayers> layer_res{};
    };
    struct MethodData {
        std::string name;
        std::array<std::map<int, EventRes>, kDirs> by_event;
    };
    std::vector<MethodData> methods(method_files.size());

    for (std::size_t i = 0; i < method_files.size(); ++i) {
        TFile f(method_files[i].c_str(), "READ");
        if (f.IsZombie())
            throw std::runtime_error(std::string("无法打开方法文件：") + method_files[i]);
        const auto* st = f.Get<TNamed>("data/solve_status");
        const auto* mn = f.Get<TNamed>("data/method_name");
        auto* t = f.Get<TTree>("data/events");
        if (!st || TString(st->GetTitle()) != "success" || !mn || !t)
            throw std::runtime_error(std::string("方法文件无效：") + method_files[i]);
        methods[i].name = mn->GetTitle();

        int i_evt = 0, dir = 0;
        double tot_r = 0., lay_r[kLayers]{};
        t->SetBranchAddress("event", &i_evt);
        t->SetBranchAddress("direction", &dir);
        t->SetBranchAddress("total_residual", &tot_r);
        t->SetBranchAddress("charge_residual", lay_r);
        for (Long64_t r = 0; r < t->GetEntries(); ++r) {
            if (t->GetEntry(r) <= 0)
                throw std::runtime_error("读取方法事件树失败");
            if (dir < 0 || dir >= kDirs)
                continue;
            EventRes er;
            er.tot_res = tot_r;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                er.layer_res[i_layer] = lay_r[i_layer];
            methods[i].by_event[dir][i_evt] = er;
        }
        f.Close();
    }

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie())
        throw std::runtime_error(std::string("无法创建输出文件：") + output_file);
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("solve_status", "failed").Write();

    std::string out_method;
    int out_dir = 0, out_layer = -1; // -1 = total
    Long64_t out_n = 0;
    double out_bias = 0., out_sd = 0., out_rmse = 0.;
    TTree sum_tree("summary", "track1 直入射分相位异方差多方法五层与总电荷配对统计");
    sum_tree.Branch("method", &out_method);
    sum_tree.Branch("direction", &out_dir);
    sum_tree.Branch("layer", &out_layer);
    sum_tree.Branch("n_paired", &out_n);
    sum_tree.Branch("bias", &out_bias);
    sum_tree.Branch("sd", &out_sd);
    sum_tree.Branch("rmse", &out_rmse);

    const char* dir_names[kDirs] = {"X", "Y"};
    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        std::vector<int> common;
        for (const auto& kv : methods[0].by_event[i_dir]) {
            bool are_all_present = true;
            for (std::size_t i = 1; i < methods.size(); ++i)
                if (methods[i].by_event[i_dir].find(kv.first) == methods[i].by_event[i_dir].end()) {
                    are_all_present = false;
                    break;
                }
            if (are_all_present)
                common.push_back(kv.first);
        }

        std::cout << "\n===== track1 直入射 " << dir_names[i_dir] << " 方向（配对验证数 = " << common.size() << "，RMSE 单位：电子）=====\n";
        std::cout << std::left << std::setw(28) << "Method"
                  << std::right << std::setw(9) << "Total"
                  << std::setw(9) << "L0" << std::setw(9) << "L1"
                  << std::setw(9) << "L2" << std::setw(9) << "L3" << std::setw(9) << "L4" << "\n";

        for (std::size_t i = 0; i < methods.size(); ++i) {
            std::vector<double> tot;
            std::array<std::vector<double>, kLayers> lay;
            tot.reserve(common.size());
            for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                lay[i_layer].reserve(common.size());
            for (int i_evt : common) {
                const auto& er = methods[i].by_event[i_dir].at(i_evt);
                tot.push_back(er.tot_res);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    lay[i_layer].push_back(er.layer_res[i_layer]);
            }
            out_method = methods[i].name;
            out_dir = i_dir;
            out_n = static_cast<Long64_t>(common.size());

            double b_tot = 0., s_tot = 0., r_tot = 0.;
            compute_stats(tot, b_tot, s_tot, r_tot);
            out_layer = -1;
            out_bias = b_tot;
            out_sd = s_tot;
            out_rmse = r_tot;
            sum_tree.Fill();

            std::array<double, kLayers> r_lay{};
            for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                double bl = 0., sl = 0., rl = 0.;
                compute_stats(lay[i_layer], bl, sl, rl);
                r_lay[i_layer] = rl;
                out_layer = i_layer;
                out_bias = bl;
                out_sd = sl;
                out_rmse = rl;
                sum_tree.Fill();
            }

            std::cout << std::left << std::setw(28) << out_method
                      << std::right << std::fixed << std::setprecision(2)
                      << std::setw(9) << r_tot
                      << std::setw(9) << r_lay[0] << std::setw(9) << r_lay[1]
                      << std::setw(9) << r_lay[2] << std::setw(9) << r_lay[3] << std::setw(9) << r_lay[4] << "\n";
        }
    }

    data->cd();
    sum_tree.Write();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
    output.Close();
}
