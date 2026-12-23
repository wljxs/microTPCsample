#ifndef STRIP_CHARGE_STATISTICS_AIINIT_H
#define STRIP_CHARGE_STATISTICS_AIINIT_H

#include "../../../../../../pubilc/SimulationResponse.h"

namespace Track1StripCharge {

// 计算验证样本的层间协方差及逐层统计。每行一个成功重建的验证事例。
inline void write_validation_statistics(TMatrixD (&charge_samples)[2], TMatrixD (&truth_samples)[2],
                                      const int (&counts)[2], const int (&failures)[2]) {
    using namespace SimAnalysis;
    constexpr int kLayers = SimWaveform::nLayers;
    const double missing = std::numeric_limits<double>::quiet_NaN();
    int i_dir = 0;
    TTree summary("summary", "Validation charge residual statistics by direction and physical layer");
    int i_layer = 0, events = 0, failed_events = 0, relative_events = 0, negative_events = 0, zero_events = 0;
    double bias = 0., sd = 0., rmse = 0., relative_bias = 0., relative_sd = 0., relative_rmse = 0.;
    summary.Branch("direction", &i_dir);
    summary.Branch("layer", &i_layer);
    summary.Branch("events", &events);
    summary.Branch("failed_events", &failed_events);
    summary.Branch("negative_events", &negative_events);
    summary.Branch("zero_events", &zero_events);
    summary.Branch("bias_ne", &bias);
    summary.Branch("std_ne", &sd);
    summary.Branch("rmse_ne", &rmse);
    summary.Branch("relative_events", &relative_events);
    summary.Branch("relative_bias", &relative_bias);
    summary.Branch("relative_std", &relative_sd);
    summary.Branch("relative_rmse", &relative_rmse);
    for (i_dir = 0; i_dir < 2; ++i_dir) {
        events = counts[i_dir];
        failed_events = failures[i_dir];
        if (events < 2)
            throw std::runtime_error("Fewer than two successful validation events in direction " +
                                     std::string(1, char('X' + i_dir)));
        auto& q = charge_samples[i_dir];
        auto& q_true = truth_samples[i_dir];
        q.ResizeTo(events, kLayers);
        q_true.ResizeTo(events, kLayers);
        const auto statistics = SummarizeErrors(q, q_true);
        const auto truth_covariance = Covariance(q_true);
        const auto charge_covariance = Covariance(q);
        truth_covariance.Write(Form("Vtruth_%c", 'X' + i_dir));
        charge_covariance.Write(Form("Vcharge_%c", 'X' + i_dir));
        statistics.covariance.Write(Form("VchargeRes_%c", 'X' + i_dir));
        Correlation(truth_covariance).Write(Form("Rtruth_%c", 'X' + i_dir));
        Correlation(charge_covariance).Write(Form("Rcharge_%c", 'X' + i_dir));
        statistics.correlation.Write(Form("RchargeRes_%c", 'X' + i_dir));
        for (i_layer = 0; i_layer < kLayers; ++i_layer) {
            negative_events = zero_events = relative_events = 0;
            bias = statistics.bias(i_layer);
            sd = statistics.stddev(i_layer);
            rmse = statistics.rmse(i_layer);
            double sum = 0., square = 0.;
            for (int i = 0; i < events; ++i) {
                negative_events += q(i, i_layer) < 0.;
                zero_events += q(i, i_layer) == 0.;
                if (q_true(i, i_layer) > 0.) {
                    const double value = (q(i, i_layer) - q_true(i, i_layer)) / q_true(i, i_layer);
                    sum += value;
                    square += value * value;
                    ++relative_events;
                }
            }
            relative_bias = relative_sd = relative_rmse = missing;
            if (relative_events) {
                relative_bias = sum / relative_events;
                relative_rmse = std::sqrt(square / relative_events);
                if (relative_events > 1)
                    relative_sd = std::sqrt(std::max(0., square - sum * sum / relative_events) / (relative_events - 1));
            }
            summary.Fill();
        }
    }
    summary.Write();
}

} // namespace Track1StripCharge
#endif
