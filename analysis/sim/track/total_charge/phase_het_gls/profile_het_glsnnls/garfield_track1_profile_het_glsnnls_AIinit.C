#include "../PhaseHetGlsUtils_AIinit.h"

#include <iostream>

// 独立方法：X+Y 联合异方差 Profile GLSNNLS，最小化 NLL_X(g) + NLL_Y(g) 选 Y 相位档 g*：
// - localWindow < 0：全局遍历全部 10 档（完全不依赖逐条 Y 重心！）；
// - localWindow = 1：仅在观测 eta_bin 的环形邻域 [eta-1, eta, eta+1] 内用总波形似然精化选档。
void garfield_track1_profile_het_glsnnls_AIinit(const char* prepared_file,
                                                const char* output_file,
                                                int local_window = 1,
                                                bool use_subtract_bias = false,
                                                Long64_t max_events = 0) {
    using namespace Track1PhaseHet;
    const auto ds = load_prepared_dataset(prepared_file, max_events);
    std::array<std::array<CholWhitener, kBins>, kDirs> phase_w;
    std::array<std::array<EigenHetCache, kBins>, kDirs> het_cache;
    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        for (int i_bin = 0; i_bin < kBins; ++i_bin) {
            phase_w[i_dir][i_bin] = build_chol_whitener(ds.mat_phase_a[i_dir][i_bin], ds.mat_phase_v[i_dir][i_bin]);
            het_cache[i_dir][i_bin] = build_eigen_het_cache(ds.mat_phase_a[i_dir][i_bin], ds.mat_phase_v2[i_dir][i_bin]);
        }
    }

    const std::string name = (local_window < 0) ? "profile_het_global_glsnnls" : "profile_het_refine1_glsnnls";
    MethodOutput out;
    out.open(output_file, name.c_str(), prepared_file);
    std::array<std::vector<double>, kDirs> tot_res;
    Long64_t n_exact = 0, n_within1 = 0;

    for (const auto& ev : ds.events) {
        std::vector<int> cand_bins;
        if (local_window < 0 || ev.reco_status != 0) {
            for (int i_bin = 0; i_bin < kBins; ++i_bin)
                cand_bins.push_back(i_bin);
        } else {
            for (int delta = -local_window; delta <= local_window; ++delta)
                cand_bins.push_back((ev.eta_bin + delta + kBins) % kBins);
        }

        int best_g = cand_bins.front();
        double best_nll = std::numeric_limits<double>::infinity();
        std::array<TVectorD, kDirs> best_q = {TVectorD(kLayers), TVectorD(kLayers)};

        for (int i_bin : cand_bins) {
            double joint_nll = 0.;
            std::array<TVectorD, kDirs> q_cand = {TVectorD(kLayers), TVectorD(kLayers)};
            for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
                TVectorD y = ev.observed[i_dir];
                if (use_subtract_bias)
                    y -= ds.vec_phase_bias[i_dir][i_bin];
                const TVectorD q0 = solve_gls_nnls(phase_w[i_dir][i_bin], y);
                double q_tot = 0.;
                for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                    q_tot += q0(i_layer);
                double nll_d = 0.;
                q_cand[i_dir] = solve_het_gls_nnls(het_cache[i_dir][i_bin], y, q_tot, &nll_d);
                joint_nll += nll_d;
            }
            if (joint_nll < best_nll) {
                best_nll = joint_nll;
                best_g = i_bin;
                best_q[0] = q_cand[0];
                best_q[1] = q_cand[1];
            }
        }

        int diff = std::abs(best_g - ev.truth_bin);
        diff = std::min(diff, kBins - diff);
        if (diff == 0)
            ++n_exact;
        if (diff <= 1)
            ++n_within1;

        for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
            out.Fill(ev.event, i_dir, best_g, ev.truth_ne, best_q[i_dir]);
            tot_res[i_dir].push_back(out.out_tot_res);
        }
    }
    out.finalize();
    double bx, sx, rx, by, sy, ry;
    compute_stats(tot_res[0], bx, sx, rx);
    compute_stats(tot_res[1], by, sy, ry);
    std::cout << "[" << name << "] val=" << ds.events.size()
              << " exactBin=" << (100. * n_exact / ds.events.size()) << "%"
              << " within1=" << (100. * n_within1 / ds.events.size()) << "%"
              << " | total RMSE X=" << rx << " / Y=" << ry << " e\n";
}
