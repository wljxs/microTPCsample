#include "../WaveformProcessing.h"
#include <TRandom3.h>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

void test_waveform_statistics() {
    using namespace SimAnalysis;
    auto check = [](bool is_ok) {
        if (!is_ok)
            throw std::runtime_error("Waveform statistics test failed");
    };
    std::vector<double> vec_signed_wave{-4., -1., -3.};
    check(WaveformPeak(vec_signed_wave) == -1.);
    check(WaveformIntegral(vec_signed_wave, 2.) == -16.);
    check(WaveformIntegral(std::vector<double>{1., 2., 3.}, 5.) == 30.);
    check(WaveformPeak(std::vector<double>{-3.}) == -3.);
    check(WaveformIntegral(std::vector<double>{-3.}, 5.) == -15.);
    TRandom3 random(20261019);
    for (int i_trial = 0; i_trial < 100; ++i_trial) {
        std::vector<double> vec_wave(140);
        TVectorD vec_root_wave(140);
        double peak = -std::numeric_limits<double>::infinity(), integral = 0.;
        const double sample_dt = i_trial % 2 ? 5. : 25.;
        for (int i_t = 0; i_t < 140; ++i_t) {
            vec_wave[i_t] = vec_root_wave(i_t) = random.Gaus();
            peak = std::max(peak, vec_wave[i_t]);
            integral += sample_dt * vec_wave[i_t];
        }
        check(WaveformPeak(vec_wave) == peak && WaveformPeak(vec_root_wave) == peak);
        check(WaveformIntegral(vec_wave, sample_dt) == integral &&
              WaveformIntegral(vec_root_wave, sample_dt) == integral);
    }
    std::cout << "WAVEFORM STATISTICS TESTS PASSED" << std::endl;
}
