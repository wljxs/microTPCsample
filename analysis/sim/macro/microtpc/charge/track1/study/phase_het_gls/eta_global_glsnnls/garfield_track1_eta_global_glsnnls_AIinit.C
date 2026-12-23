#include "../PhaseHetGlsUtils_AIinit.h"

#include <iostream>

// 基线复现：eta 拉直选 10 档 A(g) + 全局 Vwave 白化 GLSNNLS（不扣均值，应逐值复现 observed_y_phase/eta_y_glsnnls）。
void garfield_track1_eta_global_glsnnls_AIinit(const char* prepared_file,
                                               const char* output_file,
                                               Long64_t max_events = 0) {
    using namespace Track1PhaseHet;
    const auto ds = load_prepared_dataset(prepared_file, max_events);
    std::array<CholWhitener, kDirs> fixed_w;
    std::array<std::array<CholWhitener, kBins>, kDirs> phase_w;
    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        fixed_w[i_dir] = build_chol_whitener(ds.mat_fixed_a[i_dir], ds.mat_global_v[i_dir]);
        for (int i_bin = 0; i_bin < kBins; ++i_bin)
            phase_w[i_dir][i_bin] = build_chol_whitener(ds.mat_phase_a[i_dir][i_bin], ds.mat_global_v[i_dir]);
    }

    MethodOutput out;
    out.open(output_file, "eta_global_glsnnls", prepared_file);
    std::array<std::vector<double>, kDirs> tot_res;
    for (const auto& ev : ds.events) {
        const int i_bin = (ev.reco_status == 0) ? ev.eta_bin : -1;
        for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
            const TVectorD q = (i_bin >= 0) ? solve_gls_nnls(phase_w[i_dir][i_bin], ev.observed[i_dir])
                                        : solve_gls_nnls(fixed_w[i_dir], ev.observed[i_dir]);
            out.Fill(ev.event, i_dir, i_bin, ev.truth_ne, q);
            tot_res[i_dir].push_back(out.out_tot_res);
        }
    }
    out.finalize();
    double bx, sx, rx, by, sy, ry;
    compute_stats(tot_res[0], bx, sx, rx);
    compute_stats(tot_res[1], by, sy, ry);
    std::cout << "[eta_global_glsnnls] val=" << ds.events.size() << " total RMSE X=" << rx << " / Y=" << ry << " e\n";
}
