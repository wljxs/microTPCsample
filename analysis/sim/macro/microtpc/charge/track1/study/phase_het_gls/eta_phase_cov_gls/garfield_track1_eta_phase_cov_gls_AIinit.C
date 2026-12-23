#include "../PhaseHetGlsUtils_AIinit.h"

#include <iostream>

// 独立方法：eta 拉直选 10 档 A(g) + 分相位残差协方差 V_phase(g) 带符号 GLS（可选扣分相位均值 b_phase(g)）。
void garfield_track1_eta_phase_cov_gls_AIinit(const char* prepared_file,
                                              const char* output_file,
                                              bool use_subtract_bias = false,
                                              Long64_t max_events = 0) {
    using namespace Track1PhaseHet;
    const auto ds = load_prepared_dataset(prepared_file, max_events);
    std::array<TMatrixD, kDirs> mat_fixed_m;
    std::array<std::array<TMatrixD, kBins>, kDirs> phase_m;
    for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
        mat_fixed_m[i_dir].ResizeTo(kLayers, kSamples);
        mat_fixed_m[i_dir] = SimAnalysis::WhitenWithExactConstraints(ds.mat_fixed_a[i_dir], ds.mat_global_v[i_dir]).M;
        for (int i_bin = 0; i_bin < kBins; ++i_bin) {
            phase_m[i_dir][i_bin].ResizeTo(kLayers, kSamples);
            phase_m[i_dir][i_bin] = SimAnalysis::WhitenWithExactConstraints(ds.mat_phase_a[i_dir][i_bin], ds.mat_phase_v[i_dir][i_bin]).M;
        }
    }

    const std::string name = use_subtract_bias ? "eta_phase_cov_bias_gls" : "eta_phase_cov_gls";
    MethodOutput out;
    out.open(output_file, name.c_str(), prepared_file);
    std::array<std::vector<double>, kDirs> tot_res;
    for (const auto& ev : ds.events) {
        const int i_bin = (ev.reco_status == 0) ? ev.eta_bin : -1;
        for (int i_dir = 0; i_dir < kDirs; ++i_dir) {
            TVectorD y = ev.observed[i_dir];
            if (i_bin >= 0 && use_subtract_bias)
                y -= ds.vec_phase_bias[i_dir][i_bin];
            const TVectorD q = (i_bin >= 0) ? (phase_m[i_dir][i_bin] * y) : (mat_fixed_m[i_dir] * y);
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
