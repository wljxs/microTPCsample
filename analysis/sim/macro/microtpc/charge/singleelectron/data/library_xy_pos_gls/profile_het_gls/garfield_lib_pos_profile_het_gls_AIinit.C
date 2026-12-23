#include "../LibraryPosGlsUtils_AIinit.h"

#include <TMatrixDSymEigen.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

// 独立方法：异方差 Profile GLS（支持两种口径）：
// - use_charge_het = false：分位置档异方差 V(b) + 精确高斯对数行列式 ln|V(b)|（含全局统一微小下限保证同维度比较）；
// - use_charge_het = true ：位置 + 电荷联合异方差 V(b, Q) = sigma_ADC^2 * I + Q^2 * V2(b)，
//   利用 V2(b) 预特征分解实现逐事例免求逆精确加权与 ln|V(b, Q)| 计算（无噪时退化为分位置档 V2(b)）。
void garfield_lib_pos_profile_het_gls_AIinit(
    const char* prepared_strip_file,
    const char* output_file,
    bool use_charge_het = true,
    int n_grid_bins = 20,
    double waveform_scale = 1.0,
    double adc_sigma = 0.0,
    unsigned int noise_seed = 20261209u,
    Long64_t max_val_events = 0) {
    using namespace LibraryPosGls;
    const auto dataset = load_strip_dataset(prepared_strip_file, waveform_scale, adc_sigma, noise_seed, max_val_events);

    struct BinEigen {
        TMatrixD mat_Ut;   // D x D (U^T，行是特征向量)
        TVectorD vec_eig;  // D 维非负特征值（V(b) 或 V2(b)）
        TVectorD vec_u_tpl; // U^T * a(b)
        TVectorD vec_tpl;  // 原始 a(b)（供等权初值 Q0）
        double tpl_norm2 = 0.;
    };

    struct ModeModel {
        double c_min = 0., c_max = 0., step = 0.;
        double eig_floor = 0.;
        std::vector<BinEigen> vec_bins;
    };
    std::array<ModeModel, kModes> arr_models;

    const double noise_var = adc_sigma * adc_sigma;

    // ===== 1. 仅用训练集标定各位置档模板与异方差协方差特征分解 =====
    for (int i_mode = 0; i_mode < kModes; ++i_mode) {
        const int dim = mode_active_dim(i_mode);
        arr_models[i_mode].c_min = dataset.target_min(i_mode);
        arr_models[i_mode].c_max = dataset.target_max(i_mode);
        arr_models[i_mode].step = (arr_models[i_mode].c_max - arr_models[i_mode].c_min) / n_grid_bins;
        arr_models[i_mode].vec_bins.resize(n_grid_bins);

        std::vector<std::vector<const StripDataset::Event*>> arr_bin_events(n_grid_bins);
        for (const auto& event_row : dataset.train) {
            const int i_bin = std::clamp(
                static_cast<int>(std::floor((event_row.target_coord(i_mode) - arr_models[i_mode].c_min) /
                                            arr_models[i_mode].step)),
                0, n_grid_bins - 1);
            arr_bin_events[i_bin].push_back(&event_row);
        }

        double max_eig_all = 0.;
        TVectorD vec_y(dim);
        for (int i_bin = 0; i_bin < n_grid_bins; ++i_bin) {
            auto& bin_model = arr_models[i_mode].vec_bins[i_bin];
            bin_model.vec_tpl.ResizeTo(dim);
            bin_model.vec_tpl.Zero();
            double sum_ne = 0., sum_ne2 = 0.;
            for (const auto* event_row : arr_bin_events[i_bin]) {
                extract_mode_concat(*event_row, i_mode, vec_y);
                bin_model.vec_tpl += vec_y;
                sum_ne += event_row->ne;
                sum_ne2 += static_cast<double>(event_row->ne) * static_cast<double>(event_row->ne);
            }
            if (sum_ne > 0.)
                bin_model.vec_tpl *= 1. / sum_ne;
            bin_model.tpl_norm2 = bin_model.vec_tpl * bin_model.vec_tpl;

            const int n_bin = static_cast<int>(arr_bin_events[i_bin].size());
            if (n_bin < 2)
                throw std::runtime_error("异方差位置档训练样本不足");
            const double mean_ne2 = sum_ne2 / static_cast<double>(n_bin);

            TVectorD vec_mean_res(dim);
            vec_mean_res.Zero();
            std::vector<TVectorD> vec_res;
            vec_res.reserve(n_bin);
            for (const auto* event_row : arr_bin_events[i_bin]) {
                extract_mode_concat(*event_row, i_mode, vec_y);
                TVectorD vec_residual = vec_y - static_cast<double>(event_row->ne) * bin_model.vec_tpl;
                vec_mean_res += vec_residual;
                vec_res.push_back(std::move(vec_residual));
            }
            vec_mean_res *= 1. / static_cast<double>(n_bin);
            TMatrixD mat_V_b(dim, dim);
            mat_V_b.Zero();
            for (const auto& vec_residual : vec_res) {
                TVectorD vec_centered = vec_residual - vec_mean_res;
                mat_V_b.Rank1Update(vec_centered, 1.);
            }
            mat_V_b *= 1. / static_cast<double>(n_bin - 1);

            if (use_charge_het) {
                // V2(b) = PSD( (V_within(b) - sigma_ADC^2 * I) / <ne^2>_b )
                for (int i_dim = 0; i_dim < dim; ++i_dim)
                    mat_V_b(i_dim, i_dim) -= noise_var;
                mat_V_b *= 1. / std::max(mean_ne2, 1.0);
            }

            TMatrixDSym mat_sym = SimAnalysis::Symmetric(mat_V_b);
            TMatrixDSymEigen eig(mat_sym);
            const TVectorD vec_vals = eig.GetEigenValues();
            const TMatrixD mat_evecs = eig.GetEigenVectors();

            bin_model.mat_Ut.ResizeTo(dim, dim);
            bin_model.mat_Ut.Transpose(mat_evecs);
            bin_model.vec_eig.ResizeTo(dim);
            for (int i_dim = 0; i_dim < dim; ++i_dim) {
                bin_model.vec_eig(i_dim) = std::max(0., vec_vals(i_dim));
                max_eig_all = std::max(max_eig_all, bin_model.vec_eig(i_dim));
            }
            bin_model.vec_u_tpl.ResizeTo(dim);
            bin_model.vec_u_tpl = bin_model.mat_Ut * bin_model.vec_tpl;
        }
        // 无噪时采用跨档统一微小下限，确保各档 ln|V(b)| 维度一致、无数值零发散
        arr_models[i_mode].eig_floor = (max_eig_all > 0.) ? (1e-10 * max_eig_all) : 1e-12;
    }

    // ===== 2. 独立验证 =====
    const std::string method_name = use_charge_het ? "profile_het_posq_gls" : "profile_het_pos_gls";
    MethodOutputWriter writer;
    writer.open(output_file, method_name.c_str(), dataset);
    std::array<std::vector<double>, kModes> arr_pos_res, arr_q_res;

    for (const auto& event_row : dataset.val) {
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            const int dim = mode_active_dim(i_mode);
            TVectorD vec_y(dim);
            extract_mode_concat(event_row, i_mode, vec_y);

            // 若启用电荷异方差，先用快速等权 Profile OLS 估计初值 Q0，再用异方差迭代 1 次
            double q_init = 350.0;
            if (use_charge_het && noise_var > 0.) {
                const double y2 = vec_y * vec_y;
                double best_ols = std::numeric_limits<double>::infinity();
                for (int i_bin = 0; i_bin < n_grid_bins; ++i_bin) {
                    const auto& bin_model = arr_models[i_mode].vec_bins[i_bin];
                    const double q = (bin_model.tpl_norm2 > kTiny)
                        ? std::max(0., (bin_model.vec_tpl * vec_y) / bin_model.tpl_norm2) : 0.;
                    const double chi2_ols = y2 - q * q * bin_model.tpl_norm2;
                    if (chi2_ols < best_ols) {
                        best_ols = chi2_ols;
                        q_init = q;
                    }
                }
            }

            // 预投影 z_b = U_b^T * y（每档仅需一次矩阵向量乘）
            std::vector<TVectorD> vec_z_list(n_grid_bins, TVectorD(dim));
            for (int i_bin = 0; i_bin < n_grid_bins; ++i_bin)
                vec_z_list[i_bin] = arr_models[i_mode].vec_bins[i_bin].mat_Ut * vec_y;

            const int n_passes = (use_charge_het && noise_var > 0.) ? 2 : 1;
            int best_bin = 0;
            std::vector<double> vec_nll(n_grid_bins, 0.), vec_q_hat(n_grid_bins, 0.);
            double q_cur = q_init;

            for (int i_pass = 0; i_pass < n_passes; ++i_pass) {
                best_bin = 0;
                double best_nll = std::numeric_limits<double>::infinity();
                const double q2 = q_cur * q_cur;
                for (int i_bin = 0; i_bin < n_grid_bins; ++i_bin) {
                    const auto& bin_model = arr_models[i_mode].vec_bins[i_bin];
                    const auto& vec_z = vec_z_list[i_bin];
                    double num = 0., den = 0., log_det = 0.;
                    for (int i_dim = 0; i_dim < dim; ++i_dim) {
                        double var = 0.;
                        if (use_charge_het) {
                            var = (noise_var > 0.) ? (noise_var + q2 * bin_model.vec_eig(i_dim))
                                                   : std::max(bin_model.vec_eig(i_dim), arr_models[i_mode].eig_floor);
                        } else {
                            var = std::max(bin_model.vec_eig(i_dim), arr_models[i_mode].eig_floor);
                        }
                        const double inv_var = 1.0 / var;
                        log_det += std::log(var);
                        num += inv_var * bin_model.vec_u_tpl(i_dim) * vec_z(i_dim);
                        den += inv_var * bin_model.vec_u_tpl(i_dim) * bin_model.vec_u_tpl(i_dim);
                    }
                    const double q = (den > kTiny) ? std::max(0., num / den) : 0.;
                    double chi2 = 0.;
                    for (int i_dim = 0; i_dim < dim; ++i_dim) {
                        double var = 0.;
                        if (use_charge_het) {
                            var = (noise_var > 0.) ? (noise_var + q2 * bin_model.vec_eig(i_dim))
                                                   : std::max(bin_model.vec_eig(i_dim), arr_models[i_mode].eig_floor);
                        } else {
                            var = std::max(bin_model.vec_eig(i_dim), arr_models[i_mode].eig_floor);
                        }
                        const double diff = vec_z(i_dim) - q * bin_model.vec_u_tpl(i_dim);
                        chi2 += diff * diff / var;
                    }
                    vec_q_hat[i_bin] = q;
                    vec_nll[i_bin] = log_det + chi2;
                    if (vec_nll[i_bin] < best_nll) {
                        best_nll = vec_nll[i_bin];
                        best_bin = i_bin;
                    }
                }
                q_cur = vec_q_hat[best_bin];
            }

            // 3 点抛物线亚档插值
            double bin_cont = best_bin + 0.5;
            double q_cont = vec_q_hat[best_bin];
            if (best_bin > 0 && best_bin < n_grid_bins - 1) {
                const double nll_m = vec_nll[best_bin - 1], nll_0 = vec_nll[best_bin],
                             nll_p = vec_nll[best_bin + 1];
                const double denom = nll_m - 2. * nll_0 + nll_p;
                if (denom > kTiny) {
                    const double delta = std::clamp(0.5 * (nll_m - nll_p) / denom, -0.5, 0.5);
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

    std::cout << "[" << method_name << "] sigma=" << adc_sigma << " bins=" << n_grid_bins << " val=" << dataset.val.size();
    for (int i_mode = 0; i_mode < kModes; ++i_mode) {
        const auto stats_pos = compute_basic_stats(arr_pos_res[i_mode]);
        const auto stats_q = compute_basic_stats(arr_q_res[i_mode]);
        std::cout << " | " << kModeNames[i_mode] << ": pos=" << std::fixed << std::setprecision(2)
                  << stats_pos.rmse << "um q=" << stats_q.rmse << "e";
    }
    std::cout << "\n";
}
