#include "../LibraryPosGlsUtils_AIinit.h"

#include <algorithm>
#include <array>
#include <iomanip>
#include <iostream>
#include <vector>

namespace {

bool solve_2col_ls(const TVectorD& vec_wa0, const TVectorD& vec_wa1, const TVectorD& vec_wy,
                   double& p0, double& p1) {
    const double g00 = vec_wa0 * vec_wa0;
    const double g01 = vec_wa0 * vec_wa1;
    const double g11 = vec_wa1 * vec_wa1;
    const double rhs0 = vec_wa0 * vec_wy;
    const double rhs1 = vec_wa1 * vec_wy;
    const double det = g00 * g11 - g01 * g01;
    if (!(det > 1e-18 * g00 * g11) || !std::isfinite(det))
        return false;
    p0 = (g11 * rhs0 - g01 * rhs1) / det;
    p1 = (-g01 * rhs0 + g00 * rhs1) / det;
    return std::isfinite(p0) && std::isfinite(p1);
}

} // namespace

// 独立方法：两约束线性联合展开 LCMV（A = [a0, a1]，使用观测波形协方差 V_obs = Cov(y) 白化，
// 协方差构造不依赖真值 ne），一步线性解出 [Q, Q*dtheta]。
void garfield_lib_pos_linear_expand_lcmv_AIinit(
    const char* prepared_strip_file,
    const char* output_file,
    double waveform_scale = 1.0,
    double adc_sigma = 0.0,
    unsigned int noise_seed = 20261209u,
    Long64_t max_val_events = 0) {
    using namespace LibraryPosGls;
    const auto dataset = load_strip_dataset(prepared_strip_file, waveform_scale, adc_sigma, noise_seed, max_val_events);

    struct ModeModel {
        double c_min = 0., c_max = 0., c_mid = 0.;
        SymWhitener w_obs;
        TVectorD vec_wa0, vec_wa1;
    };
    std::array<ModeModel, kModes> arr_models;

    // 1. 训练集：标定 [a0, a1] 与观测协方差 V_obs = Cov(y)
    for (int i_mode = 0; i_mode < kModes; ++i_mode) {
        const int dim = mode_active_dim(i_mode);
        arr_models[i_mode].c_min = dataset.target_min(i_mode);
        arr_models[i_mode].c_max = dataset.target_max(i_mode);
        arr_models[i_mode].c_mid = 0.5 * (arr_models[i_mode].c_min + arr_models[i_mode].c_max);

        double s00 = 0., s01 = 0., s11 = 0.;
        TVectorD vec_sy0(dim), vec_sy1(dim), vec_mean_y(dim), vec_y(dim);
        vec_sy0.Zero();
        vec_sy1.Zero();
        vec_mean_y.Zero();
        for (const auto& event_row : dataset.train) {
            const double q = static_cast<double>(event_row.ne);
            const double qd = q * (event_row.target_coord(i_mode) - arr_models[i_mode].c_mid);
            extract_mode_concat(event_row, i_mode, vec_y);
            s00 += q * q;
            s01 += q * qd;
            s11 += qd * qd;
            vec_sy0 += q * vec_y;
            vec_sy1 += qd * vec_y;
            vec_mean_y += vec_y;
        }
        const double det = s00 * s11 - s01 * s01;
        TVectorD vec_a0 = (1. / det) * (s11 * vec_sy0 - s01 * vec_sy1);
        TVectorD vec_a1 = (1. / det) * (-s01 * vec_sy0 + s00 * vec_sy1);
        vec_mean_y *= 1. / static_cast<double>(dataset.train.size());

        TMatrixD mat_V_obs(dim, dim);
        mat_V_obs.Zero();
        for (const auto& event_row : dataset.train) {
            extract_mode_concat(event_row, i_mode, vec_y);
            TVectorD vec_centered = vec_y - vec_mean_y;
            mat_V_obs.Rank1Update(vec_centered, 1.);
        }
        mat_V_obs *= 1. / static_cast<double>(dataset.train.size() - 1);

        arr_models[i_mode].w_obs = build_sym_whitener(mat_V_obs);
        if (!arr_models[i_mode].w_obs.valid)
            throw std::runtime_error("Linear Expand LCMV 白化失败");
        arr_models[i_mode].vec_wa0.ResizeTo(arr_models[i_mode].w_obs.rank);
        arr_models[i_mode].vec_wa1.ResizeTo(arr_models[i_mode].w_obs.rank);
        arr_models[i_mode].vec_wa0 = arr_models[i_mode].w_obs.mat_W * vec_a0;
        arr_models[i_mode].vec_wa1 = arr_models[i_mode].w_obs.mat_W * vec_a1;
    }

    // 2. 独立验证
    MethodOutputWriter writer;
    writer.open(output_file, "linear_expand_1shot_lcmv", dataset);
    std::array<std::vector<double>, kModes> arr_pos_res, arr_q_res;

    for (const auto& event_row : dataset.val) {
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            const int dim = mode_active_dim(i_mode);
            TVectorD vec_y(dim);
            extract_mode_concat(event_row, i_mode, vec_y);
            const TVectorD vec_wy = arr_models[i_mode].w_obs.mat_W * vec_y;
            double q_hat = 0., qd_hat = 0.;
            const bool is_ok = solve_2col_ls(arr_models[i_mode].vec_wa0, arr_models[i_mode].vec_wa1,
                                             vec_wy, q_hat, qd_hat) && q_hat > kTiny;
            double coord_reco = arr_models[i_mode].c_mid;
            if (is_ok)
                coord_reco = std::clamp(arr_models[i_mode].c_mid + qd_hat / q_hat,
                                        arr_models[i_mode].c_min, arr_models[i_mode].c_max);
            writer.fill(event_row.source_entry, i_mode, event_row.ne, event_row.target_coord(i_mode),
                        coord_reco, q_hat, is_ok ? 0 : 1);
            if (is_ok) {
                arr_pos_res[i_mode].push_back((coord_reco - event_row.target_coord(i_mode)) * 1000.0);
                arr_q_res[i_mode].push_back(q_hat - event_row.ne);
            }
        }
    }
    writer.finalize();

    std::cout << "[linear_expand_1shot_lcmv] sigma=" << adc_sigma << " val=" << dataset.val.size();
    for (int i_mode = 0; i_mode < kModes; ++i_mode) {
        const auto stats_pos = compute_basic_stats(arr_pos_res[i_mode]);
        const auto stats_q = compute_basic_stats(arr_q_res[i_mode]);
        std::cout << " | " << kModeNames[i_mode] << ": pos=" << std::fixed << std::setprecision(2)
                  << stats_pos.rmse << "um q=" << stats_q.rmse << "e";
    }
    std::cout << "\n";
}
