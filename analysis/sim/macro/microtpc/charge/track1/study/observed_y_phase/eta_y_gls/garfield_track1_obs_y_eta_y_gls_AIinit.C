#include "../ObservedYPhaseUtils_AIinit.h"

#include <iostream>
#include <TSystem.h>

// 独立方法：用训练集观测 Y 重心十分位数（无真值 eta 算法）拉直 S 曲线选 10 档 A(g) + 原 GLS 残差协方差。
void garfield_track1_obs_y_eta_y_gls_AIinit(const char* prepared_file,
                                            const char* output_file,
                                            Long64_t max_events = 0) {
    using namespace Track1ObsYPhase;
    const auto ds = load_prepared_dataset(prepared_file, max_events);
    std::array<TMatrixD, kDirs> mat_fixed_m;
    std::array<std::array<TMatrixD, kBins>, kDirs> phase_m;
    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        const auto s_fixed = SimAnalysis::WhitenWithExactConstraints(ds.mat_fixed_a[i_dir], ds.mat_vwave[i_dir]);
        mat_fixed_m[i_dir].ResizeTo(s_fixed.M);
        mat_fixed_m[i_dir] = s_fixed.M;
        for (int i_bin = 0; i_bin < kBins; ++i_bin) {
            const auto solved = SimAnalysis::WhitenWithExactConstraints(ds.mat_phase_a[i_dir][i_bin], ds.mat_vwave[i_dir]);
            phase_m[i_dir][i_bin].ResizeTo(solved.M);
            phase_m[i_dir][i_bin] = solved.M;
        }
    }

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie())
        throw std::runtime_error(std::string("无法创建输出文件：") + output_file);
    auto* data = output.mkdir("data");
    data->cd();
    TNamed solve_status("solve_status", "failed");
    solve_status.Write();
    TNamed("method_name", "eta_y_gls").Write();
    TNamed("prepared_file", prepared_file).Write();

    int out_event = 0;
    int out_dir = 0;
    int out_bin = -1;
    double out_truth[kLayers]{};
    double out_charge[kLayers]{};
    double out_residual[kLayers]{};
    double out_total_truth = 0.;
    double out_total_charge = 0.;
    double out_total_residual = 0.;
    TTree out_tree("events", "eta 拉直观测 Y 选 10 档模板 GLS 五层与总电荷重建，单位电子");
    out_tree.Branch("event", &out_event);
    out_tree.Branch("direction", &out_dir);
    out_tree.Branch("selected_bin", &out_bin);
    out_tree.Branch("truth_ne", out_truth, "truth_ne[5]/D");
    out_tree.Branch("charge", out_charge, "charge[5]/D");
    out_tree.Branch("charge_residual", out_residual, "charge_residual[5]/D");
    out_tree.Branch("total_truth", &out_total_truth);
    out_tree.Branch("total_charge", &out_total_charge);
    out_tree.Branch("total_residual", &out_total_residual);

    std::array<std::vector<double>, kDirs> tot_res;
    for (const auto& ev : ds.events) {
        out_event = ev.event;
        out_bin = (ev.reco_status == 0) ? ev.eta_bin : -1;
        out_total_truth = 0.;
        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
            out_truth[i_layer] = ev.truth_ne[i_layer];
            out_total_truth += out_truth[i_layer];
        }
        for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
            out_dir = i_dir;
            const TVectorD q = (out_bin >= 0) ? (phase_m[i_dir][out_bin] * ev.observed[i_dir])
                                             : (mat_fixed_m[i_dir] * ev.observed[i_dir]);
            out_total_charge = 0.;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                out_charge[i_layer] = q[i_layer];
                out_residual[i_layer] = q[i_layer] - out_truth[i_layer];
                out_total_charge += q[i_layer];
            }
            out_total_residual = out_total_charge - out_total_truth;
            out_tree.Fill();
            tot_res[i_dir].push_back(out_total_residual);
        }
    }

    double bx, sx, rx, by, sy, ry;
    compute_stats(tot_res[0], bx, sx, rx);
    compute_stats(tot_res[1], by, sy, ry);
    data->cd();
    out_tree.Write();
    solve_status.SetTitle("success");
    solve_status.Write("", TObject::kOverwrite);
    output.Close();
    std::cout << "[eta_y_gls] val=" << ds.events.size() << " total RMSE X=" << rx << " / Y=" << ry << " e\n";
}
