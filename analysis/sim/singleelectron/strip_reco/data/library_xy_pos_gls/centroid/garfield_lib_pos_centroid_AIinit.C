#include "../LibraryPosGlsUtils_AIinit.h"

#include <algorithm>
#include <array>
#include <iomanip>
#include <iostream>
#include <vector>

// 独立基线方法：截零积分重心 + 训练集无真值 eta 拉直定位，配合全局 28D 总波形 GLS 电荷。
void garfield_lib_pos_centroid_AIinit(
    const char* prepared_strip_file,
    const char* output_file,
    double waveform_scale = 1.0,
    double adc_sigma = 0.0,
    unsigned int noise_seed = 20261209u,
    Long64_t max_val_events = 0) {
    using namespace LibraryPosGls;
    const auto dataset = load_strip_dataset(prepared_strip_file, waveform_scale, adc_sigma, noise_seed, max_val_events);

    auto compute_raw_asym = [](const StripDataset::Event& event_row, int mode, bool& is_ok) -> double {
        const int chan0 = kModeFirstChan[mode];
        const int n_strips = kModeNStrips[mode];
        double vec_strip_i[3]{};
        for (int i_strip = 0; i_strip < n_strips; ++i_strip) {
            double sum = 0.;
            for (int i_sample = 0; i_sample < kActiveSamples; ++i_sample)
                sum += event_row.active_wave[chan0 + i_strip][i_sample];
            vec_strip_i[i_strip] = std::max(0., sum * kSampleDt);
        }
        double pos_sum = 0.;
        for (int i_strip = 0; i_strip < n_strips; ++i_strip)
            pos_sum += vec_strip_i[i_strip];
        if (pos_sum <= kTiny) {
            is_ok = false;
            return 0.;
        }
        is_ok = true;
        if (n_strips == 2)
            return (vec_strip_i[1] - vec_strip_i[0]) / pos_sum;
        return (vec_strip_i[2] - vec_strip_i[0]) / pos_sum;
    };

    // 1. 训练集：建立各模式无真值 eta CDF 排序表 + 全局 28D 总波形 GLS 电荷模型
    std::array<std::vector<double>, kModes> arr_train_sorted_eta;
    std::array<TVectorD, kModes> arr_q_response, arr_q_bias;
    std::array<TMatrixD, kModes> arr_q_m;

    for (int i_mode = 0; i_mode < kModes; ++i_mode) {
        arr_train_sorted_eta[i_mode].reserve(dataset.train.size());
        arr_q_response[i_mode].ResizeTo(kActiveSamples);
        arr_q_response[i_mode].Zero();
        double sum_ne = 0.;
        const int chan0 = kModeFirstChan[i_mode], n_strips = kModeNStrips[i_mode];
        for (const auto& event_row : dataset.train) {
            bool is_ok = false;
            const double asym = compute_raw_asym(event_row, i_mode, is_ok);
            if (is_ok)
                arr_train_sorted_eta[i_mode].push_back(asym);
            sum_ne += event_row.ne;
            for (int i_strip = 0; i_strip < n_strips; ++i_strip)
                for (int i_sample = 0; i_sample < kActiveSamples; ++i_sample)
                    arr_q_response[i_mode](i_sample) += event_row.active_wave[chan0 + i_strip][i_sample];
        }
        std::sort(arr_train_sorted_eta[i_mode].begin(), arr_train_sorted_eta[i_mode].end());
        arr_q_response[i_mode] *= 1. / sum_ne;

        arr_q_bias[i_mode].ResizeTo(kActiveSamples);
        arr_q_bias[i_mode].Zero();
        std::vector<TVectorD> vec_res;
        vec_res.reserve(dataset.train.size());
        for (const auto& event_row : dataset.train) {
            TVectorD vec_residual(kActiveSamples);
            for (int i_sample = 0; i_sample < kActiveSamples; ++i_sample) {
                double tot = 0.;
                for (int i_strip = 0; i_strip < n_strips; ++i_strip)
                    tot += event_row.active_wave[chan0 + i_strip][i_sample];
                vec_residual(i_sample) = tot - event_row.ne * arr_q_response[i_mode](i_sample);
            }
            arr_q_bias[i_mode] += vec_residual;
            vec_res.push_back(std::move(vec_residual));
        }
        arr_q_bias[i_mode] *= 1. / static_cast<double>(dataset.train.size());
        TMatrixD mat_V(kActiveSamples, kActiveSamples);
        mat_V.Zero();
        for (const auto& vec_residual : vec_res) {
            TVectorD vec_centered = vec_residual - arr_q_bias[i_mode];
            mat_V.Rank1Update(vec_centered, 1.);
        }
        mat_V *= 1. / static_cast<double>(dataset.train.size() - 1);
        TMatrixD mat_A(kActiveSamples, 1);
        TMatrixDColumn(mat_A, 0) = arr_q_response[i_mode];
        const auto solved = SimAnalysis::WhitenWithExactConstraints(mat_A, mat_V);
        arr_q_m[i_mode].ResizeTo(solved.M);
        arr_q_m[i_mode] = solved.M;
    }

    // 2. 独立验证
    MethodOutputWriter writer;
    writer.open(output_file, "centroid_eta", dataset);
    std::array<std::vector<double>, kModes> arr_pos_res, arr_q_res;
    for (const auto& event_row : dataset.val) {
        for (int i_mode = 0; i_mode < kModes; ++i_mode) {
            bool is_ok = false;
            const double asym = compute_raw_asym(event_row, i_mode, is_ok);
            const double c_min = dataset.target_min(i_mode), c_max = dataset.target_max(i_mode);
            double coord_reco = 0.5 * (c_min + c_max);
            if (is_ok && !arr_train_sorted_eta[i_mode].empty()) {
                const auto it_lb = std::lower_bound(arr_train_sorted_eta[i_mode].begin(),
                                                    arr_train_sorted_eta[i_mode].end(), asym);
                const double cdf = static_cast<double>(it_lb - arr_train_sorted_eta[i_mode].begin()) /
                                   static_cast<double>(arr_train_sorted_eta[i_mode].size());
                coord_reco = c_min + cdf * (c_max - c_min);
            }
            const int chan0 = kModeFirstChan[i_mode], n_strips = kModeNStrips[i_mode];
            double q_hat = 0.;
            for (int i_sample = 0; i_sample < kActiveSamples; ++i_sample) {
                double tot = 0.;
                for (int i_strip = 0; i_strip < n_strips; ++i_strip)
                    tot += event_row.active_wave[chan0 + i_strip][i_sample];
                q_hat += arr_q_m[i_mode](0, i_sample) * (tot - arr_q_bias[i_mode](i_sample));
            }
            writer.fill(event_row.source_entry, i_mode, event_row.ne, event_row.target_coord(i_mode),
                        coord_reco, q_hat, is_ok ? 0 : 1);
            if (is_ok) {
                arr_pos_res[i_mode].push_back((coord_reco - event_row.target_coord(i_mode)) * 1000.0);
                arr_q_res[i_mode].push_back(q_hat - event_row.ne);
            }
        }
    }
    writer.finalize();

    std::cout << "[centroid_eta] sigma=" << adc_sigma << " val=" << dataset.val.size();
    for (int i_mode = 0; i_mode < kModes; ++i_mode) {
        const auto stats_pos = compute_basic_stats(arr_pos_res[i_mode]);
        const auto stats_q = compute_basic_stats(arr_q_res[i_mode]);
        std::cout << " | " << kModeNames[i_mode] << ": pos=" << std::fixed << std::setprecision(2)
                  << stats_pos.rmse << "um q=" << stats_q.rmse << "e";
    }
    std::cout << "\n";
}
