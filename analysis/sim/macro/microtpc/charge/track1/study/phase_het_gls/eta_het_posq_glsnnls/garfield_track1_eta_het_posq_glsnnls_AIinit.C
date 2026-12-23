#include "../PhaseHetGlsUtils_AIinit.h"

#include <iostream>

// 独立方法：eta 拉直选 10 档 A(g) + 逐事例电荷异方差协方差 V(g, Q_tot) = 25*I + Q_tot^2 * V2(g) 白化 GLSNNLS。
// 先用分相位 V_phase(g) 得初值 Q_tot，再按 V(g, Q_tot) 特征基免求逆更新一次五层电荷。
void garfield_track1_eta_het_posq_glsnnls_AIinit(const char* prepared_file,
                                                 const char* output_file,
                                                 bool use_subtract_bias = false,
                                                 Long64_t max_events = 0) {
    using namespace Track1PhaseHet;
    const auto ds = load_prepared_dataset(prepared_file, max_events);
    std::array<CholWhitener, kDirs> fixed_w;
    std::array<std::array<CholWhitener, kBins>, kDirs> phase_w;
    std::array<std::array<EigenHetCache, kBins>, kDirs> het_cache;
    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        fixed_w[i_dir] = build_chol_whitener(ds.mat_fixed_a[i_dir], ds.mat_global_v[i_dir]);
        for (int i_bin = 0; i_bin < kBins; ++i_bin) {
            phase_w[i_dir][i_bin] = build_chol_whitener(ds.mat_phase_a[i_dir][i_bin], ds.mat_phase_v[i_dir][i_bin]);
            het_cache[i_dir][i_bin] = build_eigen_het_cache(ds.mat_phase_a[i_dir][i_bin], ds.mat_phase_v2[i_dir][i_bin]);
        }
    }

    const std::string name = use_subtract_bias ? "eta_het_posq_bias_glsnnls" : "eta_het_posq_glsnnls";
    MethodOutput out;
    out.open(output_file, name.c_str(), prepared_file);
    std::array<std::vector<double>, kDirs> tot_res;
    for (const auto& ev : ds.events) {
        const int i_bin = (ev.reco_status == 0) ? ev.eta_bin : -1;
        for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
            TVectorD y = ev.observed[i_dir];
            if (i_bin >= 0 && use_subtract_bias)
                y -= ds.vec_phase_bias[i_dir][i_bin];
            TVectorD q(kLayers);
            if (i_bin >= 0) {
                const TVectorD q0 = solve_gls_nnls(phase_w[i_dir][i_bin], y);
                double q_tot = 0.;
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    q_tot += q0(i_layer);
                q = solve_het_gls_nnls(het_cache[i_dir][i_bin], y, q_tot);
            } else {
                q = solve_gls_nnls(fixed_w[i_dir], y);
            }
            out.Fill(ev.event, i_dir, i_bin, ev.truth_ne, q);
            tot_res[i_dir].push_back(out.out_tot_res);
        }
    }
    out.finalize();
    double bx, sx, rx, by, sy, ry;
    compute_stats(tot_res[0], bx, sx, rx);
    compute_stats(tot_res[1], by, sy, ry);
    std::cout << "[" << name << "] val=" << ds.events.size() << " total RMSE X=" << rx << " / Y=" << ry << " e\n";
}
