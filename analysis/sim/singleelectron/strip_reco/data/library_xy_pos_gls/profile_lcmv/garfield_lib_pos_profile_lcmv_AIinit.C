#include "../LibraryPosGlsUtils_AIinit.h"

#include <algorithm>
#include <array>
#include <iomanip>
#include <iostream>
#include <vector>

// 独立方法：40 档多条拼接模板 Profile LCMV（使用训练集观测波形协方差 V_obs = Cov(y) 白化，
// 协方差构造不依赖真值 ne），最小化 ||W_obs*(y - Q*a(b))||_2^2（Q >= 0）并做 3 点抛物线亚档插值。
void garfield_lib_pos_profile_lcmv_AIinit(
    const char* prepared_strip_file,
    const char* output_file,
    int n_grid_bins = 40,
    double waveform_scale = 1.0,
    double adc_sigma = 0.0,
    unsigned int noise_seed = 20261209u,
    Long64_t max_val_events = 0) {
    using namespace LibraryPosGls;
    const auto dataset = load_strip_dataset(prepared_strip_file, waveform_scale, adc_sigma, noise_seed, max_val_events);

    struct ModeModel {
        double c_min = 0., c_max = 0., step = 0.;
        SymWhitener whitener;
        std::vector<TVectorD> vec_w_tpl;
        std::vector<double> vec_w_norm2;
    };
    std::array<ModeModel, kModes> arr_models;

    // 1. 训练集：标定 40 档多条单位电子模板 + 观测波形协方差 V_obs = Cov(y)
    for (int i_mode = 0; i_mode < kModes; ++i_mode) {
        const int dim = mode_active_dim(i_mode);
        arr_models[i_mode].c_min = dataset.target_min(i_mode);
        arr_models[i_mode].c_max = dataset.target_max(i_mode);
        arr_models[i_mode].step = (arr_models[i_mode].c_max - arr_models[i_mode].c_min) / n_grid_bins;

        std::vector<TVectorD> vec_tpl(n_grid_bins, TVectorD(dim));
        std::vector<double> vec_sum_ne(n_grid_bins, 0.);
        for (int i_bin = 0; i_bin < n_grid_bins; ++i_bin)
            vec_tpl[i_bin].Zero();

        TVectorD vec_mean_y(dim), vec_y(dim);
        vec_mean_y.Zero();
        for (const auto& event_row : dataset.train) {
            const int i_bin = std::clamp(
                static_cast<int>(std::floor((event_row.target_coord(i_mode) - arr_models[i_mode].c_min) /
                                            arr_models[i_mode].step)),
                0, n_grid_bins - 1);
            extract_mode_concat(event_row, i_mode, vec_y);
            vec_tpl[i_bin] += vec_y;
            vec_sum_ne[i_bin] += event_row.ne;
            vec_mean_y += vec_y;
        }
        for (int i_bin = 0; i_bin < n_grid_bins; ++i_bin)
            if (vec_sum_ne[i_bin] > 0.)
                vec_tpl[i_bin] *= 1. / vec_sum_ne[i_bin];
        vec_mean_y *= 1. / static_cast<double>(dataset.train.size());

        // 观测波形协方差 V_obs = Cov(y)，不使用真值 ne
        TMatrixD mat_V_obs(dim, dim);
        mat_V_obs.Zero();
        for (const auto& event_row : dataset.train) {
            extract_mode_concat(event_row, i_mode, vec_y);
            TVectorD vec_centered = vec_y - vec_mean_y;
            mat_V_obs.Rank1Update(vec_centered, 1.);
        }
        mat_V_obs *= 1. / static_cast<double>(dataset.train.size() - 1);

        arr_models[i_mode].whitener = build_sym_whitener(mat_V_obs);
        if (!arr_models[i_mode].whitener.valid)
            throw std::runtime_error("Profile LCMV 白化失败");

        arr_models[i_mode].vec_w_tpl.resize(n_grid_bins);
        arr_models[i_mode].vec_w_norm2.assign(n_grid_bins, 0.);
        for (int i_bin = 0; i_bin < n_grid_bins; ++i_bin) {
            arr_models[i_mode].vec_w_tpl[i_bin].ResizeTo(arr_models[i_mode].whitener.rank);
            arr_models[i_mode].vec_w_tpl[i_bin] = arr_models[i_mode].whitener.mat_W * vec_tpl[i_bin];
            arr_models[i_mode].vec_w_norm2[i_bin] =
                arr_models[i_mode].vec_w_tpl[i_bin] * arr_models[i_mode].vec_w_tpl[i_bin];
        }
    }

    // 2. 独立验证：Profile LCMV + 3 点抛物线亚档插值
    MethodOutputWriter writer;
    writer.open(output_file, "profile_lcmv", dataset);
    std::array<std::vector<double>, kModes> arr_pos_res, arr_q_res;

    for (const auto& event_row : dataset.val) {
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            const int dim = mode_active_dim(i_mode);
            TVectorD vec_y(dim);
            extract_mode_concat(event_row, i_mode, vec_y);
            const TVectorD vec_wy = arr_models[i_mode].whitener.mat_W * vec_y;
            const double wy2 = vec_wy * vec_wy;

            int best_bin = 0;
            double best_chi2 = std::numeric_limits<double>::infinity();
            std::vector<double> vec_chi2(n_grid_bins, 0.), vec_q_hat(n_grid_bins, 0.);
            for (int i_bin = 0; i_bin < n_grid_bins; ++i_bin) {
                const double dot = arr_models[i_mode].vec_w_tpl[i_bin] * vec_wy;
                const double q = (arr_models[i_mode].vec_w_norm2[i_bin] > kTiny)
                    ? std::max(0., dot / arr_models[i_mode].vec_w_norm2[i_bin]) : 0.;
                vec_q_hat[i_bin] = q;
                vec_chi2[i_bin] = std::max(0., wy2 - q * q * arr_models[i_mode].vec_w_norm2[i_bin]);
                if (vec_chi2[i_bin] < best_chi2) {
                    best_chi2 = vec_chi2[i_bin];
                    best_bin = i_bin;
                }
            }
            double bin_cont = best_bin + 0.5;
            double q_cont = vec_q_hat[best_bin];
            if (best_bin > 0 && best_bin < n_grid_bins - 1) {
                const double chi2_m = vec_chi2[best_bin - 1], chi2_0 = vec_chi2[best_bin],
                             chi2_p = vec_chi2[best_bin + 1];
                const double denom = chi2_m - 2. * chi2_0 + chi2_p;
                if (denom > kTiny) {
                    const double delta = std::clamp(0.5 * (chi2_m - chi2_p) / denom, -0.5, 0.5);
                    bin_cont = best_bin + 0.5 + delta;
                    q_cont = (delta >= 0.)
                        ? ((1. - delta) * vec_q_hat[best_bin] + delta * vec_q_hat[best_bin + 1])
                        : ((1. + delta) * vec_q_hat[best_bin] - delta * vec_q_hat[best_bin - 1]);
                }
            }
            const double coord_reco = std::clamp(arr_models[i_mode].c_min + bin_cont * arr_models[i_mode].step,
                                                 arr_models[i_mode].c_min, arr_models[i_mode].c_max);
            writer.fill(event_row.source_entry, i_mode, event_row.ne, event_row.target_coord(i_mode),
                        coord_reco, q_cont, 0);
            arr_pos_res[i_mode].push_back((coord_reco - event_row.target_coord(i_mode)) * 1000.0);
            arr_q_res[i_mode].push_back(q_cont - event_row.ne);
        }
    }
    writer.finalize();

    std::cout << "[profile_lcmv] sigma=" << adc_sigma << " val=" << dataset.val.size();
    for (int i_mode = 0; i_mode < kModes; ++i_mode) {
        const auto stats_pos = compute_basic_stats(arr_pos_res[i_mode]);
        const auto stats_q = compute_basic_stats(arr_q_res[i_mode]);
        std::cout << " | " << kModeNames[i_mode] << ": pos=" << std::fixed << std::setprecision(2)
                  << stats_pos.rmse << "um q=" << stats_q.rmse << "e";
    }
    std::cout << "\n";
}
