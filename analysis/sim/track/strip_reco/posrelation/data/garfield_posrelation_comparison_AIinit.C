// 统一配对比较入口：读取多个方法的逐事例 .root 文件，按 (angle_deg, event) 共同有效样本配对，
// 计算中点位置残差（um）与相对电荷残差（%）、两轮 ROOT 高斯核心拟合，输出 comparison.root 与 summary.json。
//
// 运行：
//   root -l -b -q 'analysis/sim/track/strip_reco/posrelation/data/garfield_posrelation_comparison_AIinit.C+({"result/sim/microtpc/posrelation/blind_weighted.root","result/sim/microtpc/posrelation/blind_unweighted.root"},"result/sim/microtpc/posrelation/comparison.root")'

#include "PosRelationUtils_AIinit.h"

#include <set>

void garfield_posrelation_comparison_AIinit(
    const std::vector<std::string>& method_files,
    const char* output_file = "result/sim/microtpc/posrelation/comparison.root") {
    using namespace PosRelation;

    if (method_files.empty()) throw std::invalid_argument("No method ROOT files provided");

    struct MethodData {
        std::string name;
        std::map<std::pair<int, int>, RecoRow> rows;  // (angle_deg, event) -> RecoRow
    };
    std::vector<MethodData> vec_methods;
    std::set<int> angles;

    for (const auto& path : method_files) {
        TFile file_in(path.c_str(), "READ");
        auto* t_reco = file_in.Get<TTree>("reco");
        if (file_in.IsZombie() || !t_reco) throw std::runtime_error("Invalid reco file: " + path);
        auto* n_method = file_in.Get<TNamed>("method");
        MethodData method;
        if (n_method) {
            method.name = n_method->GetTitle();
        } else {
            TString stem(gSystem->BaseName(path.c_str()));
            const int dot = stem.Last('.');
            if (dot > 0) stem.Remove(dot);
            method.name = stem.Data();
        }
        RecoRow row;
        set_reco_addresses(*t_reco, row);
        for (Long64_t i_entry = 0; i_entry < t_reco->GetEntries(); ++i_entry) {
            t_reco->GetEntry(i_entry);
            method.rows[{row.angle_deg, row.event}] = row;
            angles.insert(row.angle_deg);
        }
        vec_methods.push_back(std::move(method));
    }

    const TString out_path(output_file);
    gSystem->mkdir(gSystem->DirName(out_path.Data()), true);
    TFile file_out(out_path.Data(), "RECREATE");
    if (file_out.IsZombie()) throw std::runtime_error("Cannot create " + std::string(out_path.Data()));

    TTree t_metrics("metrics", "Paired per-method/angle/axis/quantity statistics");
    std::string name_method, name_quantity;
    int angle = 0, i_axis = 0, n_events = 0;
    double bias = 0, sd = 0, rmse = 0, abs_p99 = 0;
    double core_mu = 0, core_sigma = 0, core_se = 0, core_s68 = 0;
    int core_status = -1, core_cov = -1;
    t_metrics.Branch("method", &name_method);
    t_metrics.Branch("quantity", &name_quantity);
    t_metrics.Branch("angle_deg", &angle);
    t_metrics.Branch("axis", &i_axis);
    t_metrics.Branch("n", &n_events);
    t_metrics.Branch("bias", &bias);
    t_metrics.Branch("sd", &sd);
    t_metrics.Branch("rmse", &rmse);
    t_metrics.Branch("abs_p99", &abs_p99);
    t_metrics.Branch("core_mu", &core_mu);
    t_metrics.Branch("core_sigma", &core_sigma);
    t_metrics.Branch("core_se", &core_se);
    t_metrics.Branch("core_s68", &core_s68);
    t_metrics.Branch("core_status", &core_status);
    t_metrics.Branch("core_cov", &core_cov);

    nlohmann::json summary = nlohmann::json::array();

    for (int angle_value : angles) {
        // 仅在全部方法均非 invalid_initial 且有限的共同事例上配对
        std::vector<std::pair<int, int>> vec_paired_keys;
        for (const auto& kv : vec_methods[0].rows) {
            if (kv.first.first != angle_value) continue;
            bool is_ok = true;
            for (const auto& method : vec_methods) {
                auto it = method.rows.find(kv.first);
                if (it == method.rows.end() || it->second.status == 2) {
                    is_ok = false;
                    break;
                }
            }
            if (is_ok) vec_paired_keys.push_back(kv.first);
        }

        for (const auto& method : vec_methods) {
            for (int i_axis_value = 0; i_axis_value < kAxes; ++i_axis_value) {
                std::vector<double> vec_pos_um, vec_rel_pct;
                vec_pos_um.reserve(vec_paired_keys.size());
                vec_rel_pct.reserve(vec_paired_keys.size());
                for (const auto& key : vec_paired_keys) {
                    const auto& row = method.rows.at(key);
                    if (std::isfinite(row.mid[i_axis_value]) && std::isfinite(row.true_mid[i_axis_value])) {
                        vec_pos_um.push_back((row.mid[i_axis_value] - row.true_mid[i_axis_value]) * 1000.0);
                    }
                    if (std::isfinite(row.charge[i_axis_value]) && row.true_charge[i_axis_value] > 0.0) {
                        vec_rel_pct.push_back(100.0 * (row.charge[i_axis_value] - row.true_charge[i_axis_value]) /
                                              row.true_charge[i_axis_value]);
                    }
                }

                auto fill_quantity = [&](const std::string& quantity, const std::vector<double>& vec_vals) {
                    const auto stats = compute_stats(vec_vals);
                    const auto core_fit = fit_residual_core(vec_vals);
                    name_method = method.name;
                    name_quantity = quantity;
                    angle = angle_value;
                    i_axis = i_axis_value;
                    n_events = static_cast<int>(stats.n);
                    bias = stats.bias;
                    sd = stats.sd;
                    rmse = stats.rmse;
                    abs_p99 = stats.abs_p99;
                    core_mu = core_fit.mu;
                    core_sigma = core_fit.sigma;
                    core_se = core_fit.se;
                    core_s68 = core_fit.s68;
                    core_status = core_fit.status;
                    core_cov = core_fit.cov;
                    t_metrics.Fill();

                    summary.push_back({
                        {"method", name_method},
                        {"quantity", name_quantity},
                        {"angle_deg", angle},
                        {"axis", i_axis == 0 ? "X" : "Y"},
                        {"n", n_events},
                        {"bias", bias},
                        {"sd", sd},
                        {"rmse", rmse},
                        {"abs_p99", abs_p99},
                        {"core_mu", core_mu},
                        {"core_sigma", core_sigma},
                        {"core_se", core_se},
                        {"core_status", core_status},
                    });
                };

                fill_quantity("pos_um", vec_pos_um);
                fill_quantity("charge_rel_pct", vec_rel_pct);
            }
        }
    }

    t_metrics.Write();
    TNamed("compare_status", "success").Write();
    file_out.Close();

    const TString json_path = TString::Format("%s/summary.json", gSystem->DirName(out_path.Data()));
    std::ofstream file_json(json_path.Data());
    file_json << summary.dump(2) << '\n';
    std::cout << "[garfield_posrelation_comparison_AIinit] wrote " << out_path.Data() << " and " << json_path.Data()
              << std::endl;
}
