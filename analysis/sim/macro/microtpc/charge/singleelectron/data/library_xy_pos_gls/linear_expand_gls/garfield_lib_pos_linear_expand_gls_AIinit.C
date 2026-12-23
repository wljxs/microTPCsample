#include "../LibraryPosGlsUtils_AIinit.h"

#include <algorithm>
#include <array>
#include <iomanip>
#include <iostream>
#include <vector>

namespace {

// 求解 2 列白化最小二乘 min ||wy - (wa0 * p0 + wa1 * p1)||_2^2，返回 (p0, p1)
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

// 独立方法：线性联合展开 GLS（y ≈ Q * a0 + (Q * dtheta) * a1），
// n_refine_steps = 0 为纯一步线性联合展开（无迭代、无网格搜索）；
// n_refine_steps >= 1 时在当前估计位置处用 40 档局部模板与导数做 Gauss-Newton 线性联合 GLS 精化。
void garfield_lib_pos_linear_expand_gls_AIinit(
    const char* prepared_strip_file,
    const char* output_file,
    int n_refine_steps = 0,
    int n_grid_bins = 40,
    double waveform_scale = 1.0,
    double adc_sigma = 0.0,
    unsigned int noise_seed = 20261209u,
    Long64_t max_val_events = 0) {
    using namespace LibraryPosGls;
    const auto dataset = load_strip_dataset(prepared_strip_file, waveform_scale, adc_sigma, noise_seed, max_val_events);

    struct ModeModel {
        double c_min = 0., c_max = 0., c_mid = 0., step = 0.;
        SymWhitener w_lin;                // 一步线性展开残差协方差白化
        TVectorD vec_wa0, vec_wa1;        // 全局 [a0, a1] 白化基
        SymWhitener w_local;              // 档内残差协方差白化（用于 Gauss-Newton 精化）
        std::vector<TVectorD> vec_w_tpl;  // 40 档白化模板
        std::vector<TVectorD> vec_w_der;  // 40 档白化一阶导数模板 da/dtheta (mm^-1)
    };
    std::array<ModeModel, kModes> arr_models;

    // 1. 训练集标定：全局回归 [a0, a1] + 40 档局部模板与导数
    for (int i_mode = 0; i_mode < kModes; ++i_mode) {
        const int dim = mode_active_dim(i_mode);
        arr_models[i_mode].c_min = dataset.target_min(i_mode);
        arr_models[i_mode].c_max = dataset.target_max(i_mode);
        arr_models[i_mode].c_mid = 0.5 * (arr_models[i_mode].c_min + arr_models[i_mode].c_max);
        arr_models[i_mode].step = (arr_models[i_mode].c_max - arr_models[i_mode].c_min) / n_grid_bins;

        // 1a. 训练集回归 y_i ≈ ne_i * a0 + (ne_i * dtheta_i) * a1
        double s00 = 0., s01 = 0., s11 = 0.;
        TVectorD vec_sy0(dim), vec_sy1(dim), vec_y(dim);
        vec_sy0.Zero();
        vec_sy1.Zero();
        for (const auto& event_row : dataset.train) {
            const double q = static_cast<double>(event_row.ne);
            const double qd = q * (event_row.target_coord(i_mode) - arr_models[i_mode].c_mid);
            extract_mode_concat(event_row, i_mode, vec_y);
            s00 += q * q;
            s01 += q * qd;
            s11 += qd * qd;
            vec_sy0 += q * vec_y;
            vec_sy1 += qd * vec_y;
        }
        const double det = s00 * s11 - s01 * s01;
        TVectorD vec_a0 = (1. / det) * (s11 * vec_sy0 - s01 * vec_sy1);
        TVectorD vec_a1 = (1. / det) * (-s01 * vec_sy0 + s00 * vec_sy1);

        // 一步线性残差协方差
        TVectorD vec_mean_res(dim);
        vec_mean_res.Zero();
        std::vector<TVectorD> vec_res_lin;
        vec_res_lin.reserve(dataset.train.size());
        for (const auto& event_row : dataset.train) {
            const double q = static_cast<double>(event_row.ne);
            const double qd = q * (event_row.target_coord(i_mode) - arr_models[i_mode].c_mid);
            extract_mode_concat(event_row, i_mode, vec_y);
            TVectorD vec_residual = vec_y - q * vec_a0 - qd * vec_a1;
            vec_mean_res += vec_residual;
            vec_res_lin.push_back(std::move(vec_residual));
        }
        vec_mean_res *= 1. / static_cast<double>(dataset.train.size());
        TMatrixD mat_V_lin(dim, dim);
        mat_V_lin.Zero();
        for (const auto& vec_residual : vec_res_lin) {
            TVectorD vec_centered = vec_residual - vec_mean_res;
            mat_V_lin.Rank1Update(vec_centered, 1.);
        }
        mat_V_lin *= 1. / static_cast<double>(dataset.train.size() - 1);
        arr_models[i_mode].w_lin = build_sym_whitener(mat_V_lin);
        arr_models[i_mode].vec_wa0.ResizeTo(arr_models[i_mode].w_lin.rank);
        arr_models[i_mode].vec_wa1.ResizeTo(arr_models[i_mode].w_lin.rank);
        arr_models[i_mode].vec_wa0 = arr_models[i_mode].w_lin.mat_W * vec_a0;
        arr_models[i_mode].vec_wa1 = arr_models[i_mode].w_lin.mat_W * vec_a1;

        // 1b. 若启用 Gauss-Newton 精化，则标定 40 档模板、中心差分导数及档内协方差
        if (n_refine_steps > 0) {
            std::vector<TVectorD> vec_tpl(n_grid_bins, TVectorD(dim));
            std::vector<double> vec_sum_ne(n_grid_bins, 0.);
            for (int i_bin = 0; i_bin < n_grid_bins; ++i_bin)
                vec_tpl[i_bin].Zero();
            for (const auto& event_row : dataset.train) {
                const int i_bin = std::clamp(
                    static_cast<int>(std::floor((event_row.target_coord(i_mode) - arr_models[i_mode].c_min) /
                                                arr_models[i_mode].step)),
                    0, n_grid_bins - 1);
                extract_mode_concat(event_row, i_mode, vec_y);
                vec_tpl[i_bin] += vec_y;
                vec_sum_ne[i_bin] += event_row.ne;
            }
            for (int i_bin = 0; i_bin < n_grid_bins; ++i_bin)
                if (vec_sum_ne[i_bin] > 0.)
                    vec_tpl[i_bin] *= 1. / vec_sum_ne[i_bin];

            TVectorD vec_mean_res_w(dim);
            vec_mean_res_w.Zero();
            std::vector<TVectorD> vec_res_w;
            vec_res_w.reserve(dataset.train.size());
            for (const auto& event_row : dataset.train) {
                const int i_bin = std::clamp(
                    static_cast<int>(std::floor((event_row.target_coord(i_mode) - arr_models[i_mode].c_min) /
                                                arr_models[i_mode].step)),
                    0, n_grid_bins - 1);
                extract_mode_concat(event_row, i_mode, vec_y);
                TVectorD vec_residual = vec_y - static_cast<double>(event_row.ne) * vec_tpl[i_bin];
                vec_mean_res_w += vec_residual;
                vec_res_w.push_back(std::move(vec_residual));
            }
            vec_mean_res_w *= 1. / static_cast<double>(dataset.train.size());
            TMatrixD mat_V_w(dim, dim);
            mat_V_w.Zero();
            for (const auto& vec_residual : vec_res_w) {
                TVectorD vec_centered = vec_residual - vec_mean_res_w;
                mat_V_w.Rank1Update(vec_centered, 1.);
            }
            mat_V_w *= 1. / static_cast<double>(dataset.train.size() - 1);
            arr_models[i_mode].w_local = build_sym_whitener(mat_V_w);

            arr_models[i_mode].vec_w_tpl.resize(n_grid_bins);
            arr_models[i_mode].vec_w_der.resize(n_grid_bins);
            for (int i_bin = 0; i_bin < n_grid_bins; ++i_bin) {
                arr_models[i_mode].vec_w_tpl[i_bin].ResizeTo(arr_models[i_mode].w_local.rank);
                arr_models[i_mode].vec_w_tpl[i_bin] = arr_models[i_mode].w_local.mat_W * vec_tpl[i_bin];
            }
            for (int i_bin = 0; i_bin < n_grid_bins; ++i_bin) {
                arr_models[i_mode].vec_w_der[i_bin].ResizeTo(arr_models[i_mode].w_local.rank);
                if (i_bin == 0)
                    arr_models[i_mode].vec_w_der[i_bin] =
                        (1. / arr_models[i_mode].step) *
                        (arr_models[i_mode].vec_w_tpl[1] - arr_models[i_mode].vec_w_tpl[0]);
                else if (i_bin == n_grid_bins - 1)
                    arr_models[i_mode].vec_w_der[i_bin] =
                        (1. / arr_models[i_mode].step) *
                        (arr_models[i_mode].vec_w_tpl[n_grid_bins - 1] - arr_models[i_mode].vec_w_tpl[n_grid_bins - 2]);
                else
                    arr_models[i_mode].vec_w_der[i_bin] =
                        (0.5 / arr_models[i_mode].step) *
                        (arr_models[i_mode].vec_w_tpl[i_bin + 1] - arr_models[i_mode].vec_w_tpl[i_bin - 1]);
            }
        }
    }

    // 线性插值获取任意 theta 处的白化模板与导数
    auto interp_local = [](const ModeModel& model, double theta, TVectorD& vec_wt, TVectorD& vec_wd) {
        const double u = (theta - model.c_min) / model.step - 0.5;
        const int n_bins = static_cast<int>(model.vec_w_tpl.size());
        if (u <= 0.) {
            vec_wt = model.vec_w_tpl[0];
            vec_wd = model.vec_w_der[0];
            return;
        }
        if (u >= n_bins - 1) {
            vec_wt = model.vec_w_tpl[n_bins - 1];
            vec_wd = model.vec_w_der[n_bins - 1];
            return;
        }
        const int bin0 = static_cast<int>(std::floor(u));
        const double frac = u - bin0;
        vec_wt = (1. - frac) * model.vec_w_tpl[bin0] + frac * model.vec_w_tpl[bin0 + 1];
        vec_wd = (1. - frac) * model.vec_w_der[bin0] + frac * model.vec_w_der[bin0 + 1];
    };

    // 2. 独立验证
    const std::string method_name = (n_refine_steps == 0)
        ? "linear_expand_1shot_gls"
        : ("linear_expand_gn" + std::to_string(n_refine_steps) + "_gls");
    MethodOutputWriter writer;
    writer.open(output_file, method_name.c_str(), dataset);
    std::array<std::vector<double>, kModes> arr_pos_res, arr_q_res;

    for (const auto& event_row : dataset.val) {
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            const int dim = mode_active_dim(i_mode);
            TVectorD vec_y(dim);
            extract_mode_concat(event_row, i_mode, vec_y);
            const TVectorD vec_wy_lin = arr_models[i_mode].w_lin.mat_W * vec_y;

            double q_hat = 0., qd_hat = 0.;
            const bool is_ok0 = solve_2col_ls(arr_models[i_mode].vec_wa0, arr_models[i_mode].vec_wa1,
                                              vec_wy_lin, q_hat, qd_hat) && q_hat > kTiny;
            double coord_reco = arr_models[i_mode].c_mid;
            int status = is_ok0 ? 0 : 1;
            if (is_ok0)
                coord_reco = std::clamp(arr_models[i_mode].c_mid + qd_hat / q_hat,
                                        arr_models[i_mode].c_min, arr_models[i_mode].c_max);

            if (is_ok0 && n_refine_steps > 0) {
                const TVectorD vec_wy_loc = arr_models[i_mode].w_local.mat_W * vec_y;
                TVectorD vec_wt(arr_models[i_mode].w_local.rank), vec_wd(arr_models[i_mode].w_local.rank);
                for (int i_refine = 0; i_refine < n_refine_steps; ++i_refine) {
                    interp_local(arr_models[i_mode], coord_reco, vec_wt, vec_wd);
                    double q_step = 0., qd_step = 0.;
                    if (!solve_2col_ls(vec_wt, vec_wd, vec_wy_loc, q_step, qd_step) || q_step <= kTiny)
                        break;
                    const double d_theta = std::clamp(qd_step / q_step,
                                                      -0.25 * (arr_models[i_mode].c_max - arr_models[i_mode].c_min),
                                                      0.25 * (arr_models[i_mode].c_max - arr_models[i_mode].c_min));
                    coord_reco = std::clamp(coord_reco + d_theta, arr_models[i_mode].c_min, arr_models[i_mode].c_max);
                    q_hat = q_step;
                }
                // 最终在收敛位置重新投影一次纯电荷（固定位置下无共线方差放大）
                interp_local(arr_models[i_mode], coord_reco, vec_wt, vec_wd);
                const double wt_norm2 = vec_wt * vec_wt;
                if (wt_norm2 > kTiny)
                    q_hat = std::max(0., (vec_wt * vec_wy_loc) / wt_norm2);
            }

            writer.fill(event_row.source_entry, i_mode, event_row.ne, event_row.target_coord(i_mode),
                        coord_reco, q_hat, status);
            if (status == 0) {
                arr_pos_res[i_mode].push_back((coord_reco - event_row.target_coord(i_mode)) * 1000.0);
                arr_q_res[i_mode].push_back(q_hat - event_row.ne);
            }
        }
    }
    writer.finalize();

    std::cout << "[" << method_name << "] sigma=" << adc_sigma << " val=" << dataset.val.size();
    for (int i_mode = 0; i_mode < kModes; ++i_mode) {
        const auto stats_pos = compute_basic_stats(arr_pos_res[i_mode]);
        const auto stats_q = compute_basic_stats(arr_q_res[i_mode]);
        std::cout << " | " << kModeNames[i_mode] << ": pos=" << std::fixed << std::setprecision(2)
                  << stats_pos.rmse << "um q=" << stats_q.rmse << "e";
    }
    std::cout << "\n";
}
