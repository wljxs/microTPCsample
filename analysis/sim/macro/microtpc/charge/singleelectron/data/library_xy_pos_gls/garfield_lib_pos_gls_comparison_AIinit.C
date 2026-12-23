#include "LibraryPosGlsUtils_AIinit.h"

#include <TFile.h>
#include <TNamed.h>
#include <TSystem.h>
#include <TTree.h>

#include <array>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

// 跨方法配对汇总：接收同一准备文件与噪声口径生成的多个独立方法 ROOT，
// 按 (source_entry, mode) 在共同成功事例上统计位置（um）与电荷（电子）的偏差、SD 和 RMSE。
void garfield_lib_pos_gls_comparison_AIinit(const std::vector<std::string>& method_files,
                                            const char* output_file) {
    using namespace LibraryPosGls;
    if (method_files.size() < 2)
        throw std::runtime_error("比较至少需要 2 个方法文件");

    struct MethodData {
        std::string name;
        std::array<std::map<Long64_t, std::pair<double, double>>, kModes> res_by_event; // (pos_res_um, charge_res)
        std::array<Long64_t, kModes> n_total{};
        std::array<Long64_t, kModes> n_ok{};
    };
    std::vector<MethodData> methods(method_files.size());

    for (std::size_t i_method = 0; i_method < method_files.size(); ++i_method) {
        TFile file_in(method_files[i_method].c_str(), "READ");
        if (file_in.IsZombie())
            throw std::runtime_error(std::string("无法打开方法文件：") + method_files[i_method]);
        const auto* p_status = file_in.Get<TNamed>("data/solve_status");
        const auto* p_method = file_in.Get<TNamed>("data/method_name");
        auto* t_events = file_in.Get<TTree>("data/events");
        if (!p_status || TString(p_status->GetTitle()) != "success" || !p_method || !t_events)
            throw std::runtime_error(std::string("方法文件无效：") + method_files[i_method]);
        methods[i_method].name = p_method->GetTitle();

        Long64_t source_entry = -1;
        int mode = 0, event_status = 0;
        double pos_res_um = 0., charge_res = 0.;
        t_events->SetBranchAddress("source_entry", &source_entry);
        t_events->SetBranchAddress("mode", &mode);
        t_events->SetBranchAddress("coord_res_um", &pos_res_um);
        t_events->SetBranchAddress("charge_res", &charge_res);
        t_events->SetBranchAddress("status", &event_status);
        for (Long64_t i_entry = 0; i_entry < t_events->GetEntries(); ++i_entry) {
            if (t_events->GetEntry(i_entry) <= 0)
                throw std::runtime_error("读取方法事件树失败");
            if (mode < 0 || mode >= kModes)
                continue;
            methods[i_method].n_total[mode]++;
            if (event_status == 0) {
                methods[i_method].n_ok[mode]++;
                methods[i_method].res_by_event[mode][source_entry] = {pos_res_um, charge_res};
            }
        }
        file_in.Close();
    }

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie())
        throw std::runtime_error(std::string("无法创建比较文件：") + output_file);
    auto* dir_data = file_out.mkdir("data");
    dir_data->cd();
    TNamed("solve_status", "failed").Write();

    std::string out_method;
    int out_mode = 0;
    Long64_t out_n_paired = 0, out_n_ok = 0, out_n_total = 0;
    double out_pos_bias = 0., out_pos_sd = 0., out_pos_rmse = 0.;
    double out_q_bias = 0., out_q_sd = 0., out_q_rmse = 0.;

    TTree t_summary("summary", "多方法共同成功验证事例的位置(um)与电荷(e)配对统计");
    t_summary.Branch("method", &out_method);
    t_summary.Branch("mode", &out_mode);
    t_summary.Branch("n_total", &out_n_total);
    t_summary.Branch("n_ok", &out_n_ok);
    t_summary.Branch("n_paired", &out_n_paired);
    t_summary.Branch("pos_bias_um", &out_pos_bias);
    t_summary.Branch("pos_sd_um", &out_pos_sd);
    t_summary.Branch("pos_rmse_um", &out_pos_rmse);
    t_summary.Branch("charge_bias_e", &out_q_bias);
    t_summary.Branch("charge_sd_e", &out_q_sd);
    t_summary.Branch("charge_rmse_e", &out_q_rmse);

    for (int i_mode = 0; i_mode < kModes; ++i_mode) {
        std::vector<Long64_t> vec_common_keys;
        for (const auto& item : methods[0].res_by_event[i_mode]) {
            bool all_have = true;
            for (std::size_t i_method = 1; i_method < methods.size(); ++i_method) {
                if (methods[i_method].res_by_event[i_mode].find(item.first) ==
                    methods[i_method].res_by_event[i_mode].end()) {
                    all_have = false;
                    break;
                }
            }
            if (all_have)
                vec_common_keys.push_back(item.first);
        }

        std::cout << "\n===== " << kModeNames[i_mode] << "（配对共同成功验证数 = " << vec_common_keys.size()
                  << "）=====\n";
        std::cout << std::left << std::setw(26) << "Method"
                  << std::right << std::setw(10) << "PosBias"
                  << std::setw(10) << "PosSD"
                  << std::setw(10) << "PosRMSE"
                  << std::setw(10) << "QBias"
                  << std::setw(10) << "QSD"
                  << std::setw(10) << "QRMSE" << "\n";

        for (std::size_t i_method = 0; i_method < methods.size(); ++i_method) {
            std::vector<double> vec_pos_res, vec_charge_res;
            vec_pos_res.reserve(vec_common_keys.size());
            vec_charge_res.reserve(vec_common_keys.size());
            for (Long64_t source_entry : vec_common_keys) {
                const auto& res_pair = methods[i_method].res_by_event[i_mode].at(source_entry);
                vec_pos_res.push_back(res_pair.first);
                vec_charge_res.push_back(res_pair.second);
            }
            const auto stats_pos = compute_basic_stats(vec_pos_res);
            const auto stats_q = compute_basic_stats(vec_charge_res);
            out_method = methods[i_method].name;
            out_mode = i_mode;
            out_n_total = methods[i_method].n_total[i_mode];
            out_n_ok = methods[i_method].n_ok[i_mode];
            out_n_paired = static_cast<Long64_t>(vec_common_keys.size());
            out_pos_bias = stats_pos.bias;
            out_pos_sd = stats_pos.sd;
            out_pos_rmse = stats_pos.rmse;
            out_q_bias = stats_q.bias;
            out_q_sd = stats_q.sd;
            out_q_rmse = stats_q.rmse;
            t_summary.Fill();

            std::cout << std::left << std::setw(26) << out_method
                      << std::right << std::fixed << std::setprecision(2)
                      << std::setw(10) << out_pos_bias
                      << std::setw(10) << out_pos_sd
                      << std::setw(10) << out_pos_rmse
                      << std::setw(10) << out_q_bias
                      << std::setw(10) << out_q_sd
                      << std::setw(10) << out_q_rmse << "\n";
        }
    }

    dir_data->cd();
    t_summary.Write();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
    file_out.Close();
}
