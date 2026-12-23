#include "../../../../analysis/sim/public/MatrixUtils.h"
#include <TCanvas.h>
#include <TError.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <nlohmann/json.hpp>

#include <array>
#include <iostream>
#include <vector>

struct CovarianceDefiniteness {
    double min_eigenvalue = 0.;
    double max_eigenvalue = 0.;
    double active_min_eigenvalue = 0.;
    int dimension = 0;
    int zero_variance_count = 0;
    int active_dimension = 0;
    bool cholesky_success = false;
    bool active_cholesky_success = false;
};

// 输入为有限对称协方差，至少存在一个正方差采样点；同时检查完整矩阵及正方差子块。
CovarianceDefiniteness check_covariance_definiteness(const TMatrixD& mat_covariance) {
    CovarianceDefiniteness stats;
    stats.dimension = mat_covariance.GetNrows();
    TMatrixDSym mat_full = SimAnalysis::Symmetric(mat_covariance);
    TMatrixDSymEigen eigen_decomposition(mat_full);
    stats.min_eigenvalue = eigen_decomposition.GetEigenValues().Min();
    stats.max_eigenvalue = eigen_decomposition.GetEigenValues().Max();
    std::vector<int> vec_keep;
    for (int i_sample = 0; i_sample < stats.dimension; ++i_sample) {
        if (mat_covariance(i_sample, i_sample) > 0.) {
            vec_keep.push_back(i_sample);
        } else if (mat_covariance(i_sample, i_sample) == 0.) {
            ++stats.zero_variance_count;
        }
    }
    stats.active_dimension = static_cast<int>(vec_keep.size());
    TMatrixDSym mat_active(stats.active_dimension);
    for (int i_row = 0; i_row < stats.active_dimension; ++i_row) {
        for (int i_col = 0; i_col < stats.active_dimension; ++i_col) {
            mat_active(i_row, i_col) = mat_full(vec_keep[i_row], vec_keep[i_col]);
        }
    }
    TMatrixDSymEigen active_decomposition(mat_active);
    stats.active_min_eigenvalue = active_decomposition.GetEigenValues().Min();
    // 零方差导致完整矩阵分解失败是本次诊断对象，状态写入结果，不刷重复 ROOT 错误。
    const int previous_error_level = gErrorIgnoreLevel;
    gErrorIgnoreLevel = kFatal;
    TDecompChol full_cholesky(mat_full);
    stats.cholesky_success = full_cholesky.Decompose();
    TDecompChol active_cholesky(mat_active);
    stats.active_cholesky_success = active_cholesky.Decompose();
    gErrorIgnoreLevel = previous_error_level;
    return stats;
}

// 输入为已有总波形 Garfield 电荷分析 ROOT，含 configuration、training_events、H、A_X/Y。
// 原始 tree 的 types=0/1、waveforms 为每条140点5ns波形，tier_avalanche_ne 为五层真值。
// 使用相同训练事件和电子学，nTraining=0 时沿用原训练数，非零时由调用者保证 2<=nTraining<=原训练数。
// 不另加随机 ADC 噪声；另计算 V+adcSigma^2*I 的正定性，不改变已有电荷重建及正式结果。
void garfield_waveform_mean_covariance_AIinit(const char* analysis_file,
                                             const char* output_file = "result/sim/microtpc/charge/track/total/study/waveform_mean_covariance/normal/tau50ns/dt25ns/waveform_mean_covariance.root",
                                             int n_training = 0) {
    using namespace SimAnalysis;
    // ===== 1. 读取原分析配置和训练样本 =====
    TFile file_reference(analysis_file, "READ");
    auto* named_configuration = file_reference.Get<TNamed>("configuration");
    auto* p_training_count = file_reference.Get<TParameter<int>>("training_events");
    auto* mat_h = file_reference.Get<TMatrixD>("H");
    std::array<TMatrixD*, 2> mat_a = {file_reference.Get<TMatrixD>("A_X"), file_reference.Get<TMatrixD>("A_Y")};
    std::array<TMatrixD*, 2> mat_reference_covariance = {file_reference.Get<TMatrixD>("Vwave_model_X"), file_reference.Get<TMatrixD>("Vwave_model_Y")};
    if (file_reference.IsZombie() || !named_configuration || !p_training_count || !mat_h || !mat_a[0] || !mat_a[1] || !mat_reference_covariance[0] || !mat_reference_covariance[1]) {
        std::cerr << "Cannot read total-waveform analysis and matrices.\n";
        return;
    }
    const auto config = nlohmann::json::parse(named_configuration->GetTitle());
    if (n_training == 0) {
        n_training = p_training_count->GetVal();
    }
    TFile file_input(config.at("inputFile").get<std::string>().c_str(), "READ");
    auto* t_tree = file_input.Get<TTree>("tree");
    auto* t_metadata = file_input.Get<TTree>("simulation_metadata");
    if (file_input.IsZombie() || !t_tree || !t_metadata) {
        std::cerr << "Cannot read source Garfield events.\n";
        return;
    }
    bool is_delta_electron = false;
    t_metadata->SetBranchAddress("deltaElectron", &is_delta_electron);
    if (t_metadata->GetEntry(0) <= 0) {
        std::cerr << "Cannot read simulation metadata.\n";
        return;
    }
    t_metadata->ResetBranchAddresses();
    const int n_samples = mat_h->GetNrows();
    std::vector<int>* vec_types = nullptr;
    std::vector<std::vector<double>>* vec_waveforms = nullptr;
    std::vector<Long64_t>* vec_avalanche = nullptr;
    t_tree->SetBranchStatus("*", false);
    for (const char* branch : {"types", "waveforms", "tier_avalanche_ne"}) {
        t_tree->SetBranchStatus(branch, true);
    }
    t_tree->SetBranchAddress("types", &vec_types);
    t_tree->SetBranchAddress("waveforms", &vec_waveforms);
    t_tree->SetBranchAddress("tier_avalanche_ne", &vec_avalanche);

    // ===== 2. 构造整形总波形以及 MC 模型残差 =====
    std::array<TMatrixD, 2> mat_sampled_waves = {TMatrixD(n_training, n_samples), TMatrixD(n_training, n_samples)};
    std::array<TMatrixD, 2> mat_model_residuals = {TMatrixD(n_training, n_samples), TMatrixD(n_training, n_samples)};
    std::array<TVectorD, 2> vec_raw = {TVectorD(mat_h->GetNcols()), TVectorD(mat_h->GetNcols())};
    for (int i_event = 0; i_event < n_training; ++i_event) {
        if (t_tree->GetEntry(i_event) <= 0) {
            std::cerr << "Cannot read training event " << i_event << '\n';
            return;
        }
        for (auto& vec_wave : vec_raw) {
            vec_wave.Zero();
        }
        for (std::size_t i_strip = 0; i_strip < vec_types->size(); ++i_strip) {
            for (int i_sample = 0; i_sample < mat_h->GetNcols(); ++i_sample) {
                vec_raw[vec_types->at(i_strip)](i_sample) += vec_waveforms->at(i_strip)[i_sample]
                                                        * config.at("waveformScale").get<double>() * (vec_types->at(i_strip) ? -1. : 1.);
            }
        }
        TVectorD vec_truth(mat_a[0]->GetNcols());
        for (int i_layer = 0; i_layer < vec_truth.GetNrows(); ++i_layer) {
            vec_truth(i_layer) = vec_avalanche->at(i_layer);
        }
        for (int i_axis = 0; i_axis < 2; ++i_axis) {
            const TVectorD vec_wave = (*mat_h) * vec_raw[i_axis];
            const TVectorD vec_residual = vec_wave - (*mat_a[i_axis]) * vec_truth;
            TMatrixDRow(mat_sampled_waves[i_axis], i_event) = vec_wave;
            TMatrixDRow(mat_model_residuals[i_axis], i_event) = vec_residual;
        }
    }
    t_tree->ResetBranchAddresses();
    delete vec_types;
    delete vec_waveforms;
    delete vec_avalanche;

    // ===== 3. 中心化协方差：波形减平均波形，与 MC 模型残差减残差均值 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_output(output_file, "RECREATE");
    if (file_output.IsZombie()) {
        std::cerr << "Cannot create covariance comparison output.\n";
        return;
    }
    TTree t_summary("definiteness", "Same training events; mean-centered waveform versus centered MC-model residual");
    int i_axis = 0;
    int i_method = 0;  // 0: y-mean(y)，1: (y-AQMC)-mean(y-AQMC)
    bool is_with_adc = false;
    CovarianceDefiniteness stats;
    t_summary.Branch("direction", &i_axis);
    t_summary.Branch("method", &i_method);
    t_summary.Branch("withADC", &is_with_adc);
    t_summary.Branch("dimension", &stats.dimension);
    t_summary.Branch("zeroVarianceCount", &stats.zero_variance_count);
    t_summary.Branch("activeDimension", &stats.active_dimension);
    t_summary.Branch("minEigenvalue", &stats.min_eigenvalue);
    t_summary.Branch("maxEigenvalue", &stats.max_eigenvalue);
    t_summary.Branch("activeMinEigenvalue", &stats.active_min_eigenvalue);
    t_summary.Branch("choleskySuccess", &stats.cholesky_success);
    t_summary.Branch("activeCholeskySuccess", &stats.active_cholesky_success);
    for (i_axis = 0; i_axis < 2; ++i_axis) {
        const TVectorD vec_wave_mean = Mean(mat_sampled_waves[i_axis]);
        const TVectorD vec_residual_mean = Mean(mat_model_residuals[i_axis]);
        std::array<TMatrixD, 2> mat_covariance = {Covariance(mat_sampled_waves[i_axis]), Covariance(mat_model_residuals[i_axis])};
        std::array<TMatrixD, 2> mat_correlation = {Correlation(mat_covariance[0]), Correlation(mat_covariance[1])};
        vec_wave_mean.Write(Form("waveformMean_%c", 'X' + i_axis));
        vec_residual_mean.Write(Form("modelResidualMean_%c", 'X' + i_axis));
        double reference_max_difference = 0.;
        for (int i_row = 0; i_row < n_samples; ++i_row) {
            for (int i_col = 0; i_col < n_samples; ++i_col) {
                reference_max_difference = std::max(reference_max_difference,
                                                   std::abs(mat_covariance[1](i_row, i_col) - (*mat_reference_covariance[i_axis])(i_row, i_col)));
            }
        }
        TParameter<double>(Form("modelCovarianceReferenceMaxDifference_%c", 'X' + i_axis), reference_max_difference).Write();
        // 数值矩阵和本征值保存为数据；总画布包含的直方图不再重复写入。
        const char* labels[2] = {"waveform_mean", "MC_model_residual"};
        for (i_method = 0; i_method < 2; ++i_method) {
            mat_covariance[i_method].Write(Form("Vwave_%s_%c", labels[i_method], 'X' + i_axis));
            mat_correlation[i_method].Write(Form("Rwave_%s_%c", labels[i_method], 'X' + i_axis));
            for (int i_noise = 0; i_noise < 2; ++i_noise) {
                is_with_adc = i_noise != 0;
                TMatrixD mat_covariance_adc(mat_covariance[i_method]);
                if (is_with_adc) {
                    for (int i_sample = 0; i_sample < n_samples; ++i_sample) {
                        mat_covariance_adc(i_sample, i_sample) += std::pow(config.at("adcSigma").get<double>(), 2);
                    }
                    mat_covariance_adc.Write(Form("Vwave_%s_with_ADC_%c", labels[i_method], 'X' + i_axis));
                }
                TMatrixDSymEigen eigen_decomposition(Symmetric(mat_covariance_adc));
                eigen_decomposition.GetEigenValues().Write(Form("eigenvalues_%s_ADC%d_%c", labels[i_method], i_noise, 'X' + i_axis));
                stats = check_covariance_definiteness(mat_covariance_adc);
                t_summary.Fill();
                std::cout << static_cast<char>('X' + i_axis) << ' ' << labels[i_method] << " ADC=" << is_with_adc
                          << " min=" << stats.min_eigenvalue << " max=" << stats.max_eigenvalue
                          << " zeroVariance=" << stats.zero_variance_count << " Cholesky=" << stats.cholesky_success
                          << " activeMin=" << stats.active_min_eigenvalue << " activeCholesky=" << stats.active_cholesky_success << '\n';
            }
        }

        // ===== 4. 每个方向的两种协方差及相关矩阵对照 =====
        std::array<TH2D, 4> h2_plots;
        for (int i_panel = 0; i_panel < 4; ++i_panel) {
            const int matrix_row = i_panel / 2;
            h2_plots[i_panel].SetNameTitle(Form("matrix_%c_%d", 'X' + i_axis, i_panel),
                                      Form("%c %s: %s;time [ns];time [ns];%s", 'X' + i_axis,
                                           matrix_row == 0 ? "waveform minus mean waveform" : "centered MC-model residual",
                                           i_panel % 2 == 0 ? "covariance" : "correlation",
                                           i_panel % 2 == 0 ? "covariance [a.u.^{2}]" : "correlation"));
            h2_plots[i_panel].SetBins(n_samples, -0.5 * config.at("electronics").at("sampleInterval").get<double>(),
                                 (n_samples - 0.5) * config.at("electronics").at("sampleInterval").get<double>(),
                                 n_samples, -0.5 * config.at("electronics").at("sampleInterval").get<double>(),
                                 (n_samples - 0.5) * config.at("electronics").at("sampleInterval").get<double>());
            h2_plots[i_panel].SetDirectory(nullptr);
            h2_plots[i_panel].SetStats(false);
            if (i_panel % 2 != 0) {
                h2_plots[i_panel].SetMinimum(-1.);
                h2_plots[i_panel].SetMaximum(1.);
            }
            for (int i_sample = 0; i_sample < n_samples; ++i_sample) {
                for (int j_sample = 0; j_sample < n_samples; ++j_sample) {
                    h2_plots[i_panel].SetBinContent(i_sample + 1, j_sample + 1, i_panel % 2 == 0 ? mat_covariance[matrix_row](i_sample, j_sample) : mat_correlation[matrix_row](i_sample, j_sample));
                }
            }
        }
        TCanvas c_canvas(Form("covarianceMeanComparison_%c", 'X' + i_axis), "Mean-waveform versus MC-model residual covariance", 2000, 1600);
        c_canvas.Divide(2, 2);
        for (int i_panel = 0; i_panel < 4; ++i_panel) {
            c_canvas.cd(i_panel + 1)->SetRightMargin(0.18);
            h2_plots[i_panel].Draw("COLZ");
        }
        c_canvas.Write();
        std::cout << static_cast<char>('X' + i_axis) << " model covariance reference max difference=" << reference_max_difference << '\n';
    }

    // ===== 5. 保存样本条件与定义 =====
    t_summary.Write();
    TNamed("source_analysis", analysis_file).Write();
    TNamed("configuration", named_configuration->GetTitle()).Write();
    TNamed("covariance_definition", "method=0: Cov(y), centered by training mean waveform; method=1: Cov(y-A*QMC), centered by training residual mean; no random ADC noise in y; withADC adds configured adcSigma^2 I analytically; positive-variance submatrix is checked separately").Write();
    TParameter<int>("training_events", n_training).Write();
    TParameter<int>("delta_electron_transport", is_delta_electron).Write();
    file_output.Close();
    std::cout << "Saved mean-waveform covariance comparison to " << output_file << '\n';
}
