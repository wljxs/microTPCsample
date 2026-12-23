#include "../../../../../../analysis/sim/public/MatrixUtils.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>

// 读取同方差 LCMV 模型及其训练文件。训练用 X_center 的原始 28 点总波形。
// 事例已选好，至少有两个有效电荷档。模型状态成功后才能进入独立验证。
void garfield_total_lcmv_heteroscedastic_train_AIinit(const char* model_file, const char* training_file,
                                                     const char* output_file, int max_training_iterations = 300) {
    // ===== 1. 读取训练波形和同方差模型 =====
    TFile model_input(model_file, "READ");
    TFile training_input(training_file, "READ");
    if (model_input.IsZombie() || training_input.IsZombie()) {
        std::cerr << "无法打开同方差模型或训练文件\n";
        return;
    }
    const auto* initial_status = model_input.Get<TNamed>("data/X_center/solve_status");
    if (!initial_status || TString(initial_status->GetTitle()) != "success") {
        std::cerr << "同方差 LCMV 模型求解未成功：" << model_file << '\n';
        return;
    }
    constexpr int kSamples = 28, kBinWidth = 25, kMinBinCount = 30, kMaxChargeUpdates = 300;
    constexpr double kChargeTolerance = 0.01, kCovarianceTolerance = 0.001;
    const auto& mat_a = *model_input.Get<TMatrixD>("data/X_center/A");
    const auto& mat_m0 = *model_input.Get<TMatrixD>("data/X_center/M");
    const auto& mat_vwave_observed = *model_input.Get<TMatrixD>("data/X_center/Vwave_observed_training");
    auto* training_tree = training_input.Get<TTree>("modes/X_center/training");
    int event_id = 0;
    TVectorD vec_observed(kSamples);
    auto* total_signal_ptr = &vec_observed;
    training_tree->SetBranchStatus("*", 0);
    training_tree->SetBranchStatus("event", 1);
    training_tree->SetBranchStatus("total_signal", 1);
    training_tree->SetBranchAddress("event", &event_id);
    training_tree->SetBranchAddress("total_signal", &total_signal_ptr);
    const int n_events = training_tree->GetEntries();
    TMatrixD mat_waveforms(n_events, kSamples); // 每行是一条原始观测总波形。
    TVectorD vec_charge(n_events); // 每个训练事例的当前预测电荷，单位为电子。
    std::vector<int> vec_event_ids(n_events);
    std::vector<bool> vec_cut_from_fit(n_events, false); // 截断后的零电荷在重建成功前不参加分档。
    std::vector<double> vec_retry_charges(n_events); // 最近一次非零电荷，仅用于重试初值。
    for (int i_evt = 0; i_evt < n_events; ++i_evt) {
        if (training_tree->GetEntry(i_evt) <= 0 || !SimAnalysis::Finite(*total_signal_ptr)) {
            std::cerr << "无法读取有效训练波形，条目 " << i_evt << '\n';
            return;
        }
        vec_event_ids[i_evt] = event_id;
        TMatrixDRow(mat_waveforms, i_evt) = *total_signal_ptr; // 复制波形到当前事例行。
        vec_charge[i_evt] = (mat_m0 * *total_signal_ptr)[0];
        vec_retry_charges[i_evt] = vec_charge[i_evt];
    }
    training_tree->ResetBranchAddresses();

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建训练模型文件：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("initial_model_file", model_file).Write();
    TNamed("training_input_file", training_file).Write();
    TNamed("definition", "X_center，原始观测总波形 b。初值 M0*b；每轮按预测 Q 分档，"
                         "从 [0,25) 电子起按 25 电子分档。负 Q 置零并结束当轮更新，"
                         "下一轮从置零前最近一次非零电荷重试，得到非负的收敛电荷后恢复分档。"
                         "使用档内 N−1 样本协方差 V 和迹标准误的逆平方拟合 V0+Q²V2，横坐标为档中心平方。"
                         "V0 和 V2 只要求半正定，求解直接取当前 Q²。"
                         "每个外轮固定 V0、V2，用 SimAnalysis::Whiten 逐事例迭代电荷到收敛。"
                         "白化失败时停止。达到内层上限的事例保留外轮开始时的 Q，下一外轮重试。").Write();
    auto* mode_directory = data->mkdir("X_center");
    mode_directory->cd();
    TParameter<int>("charge_bin_width", kBinWidth).Write();
    TNamed("fit_charge_squared", "bin_center_squared").Write();
    TParameter<int>("min_bin_count", kMinBinCount).Write();
    TParameter<double>("charge_tolerance", kChargeTolerance).Write();
    TParameter<double>("covariance_tolerance", kCovarianceTolerance).Write();
    TParameter<int>("max_iterations", kMaxChargeUpdates).Write(); // 训练和验证的单事例迭代上限。
    TParameter<int>("max_training_iterations", max_training_iterations).Write();
    TNamed solve_status("solve_status", "failed");
    solve_status.Write();

    // ===== 2. 构造用于比较相邻两轮协方差的训练观测白化 =====
    std::vector<int> vec_active_samples;
    for (int i_sample = 0; i_sample < kSamples; ++i_sample) {
        if (mat_vwave_observed(i_sample, i_sample) > 0.)
            vec_active_samples.push_back(i_sample);
    }
    const int n_active = vec_active_samples.size();
    TMatrixDSym mat_vwave_active(n_active);
    for (int i_active = 0; i_active < n_active; ++i_active) {
        for (int j_active = 0; j_active < n_active; ++j_active)
            mat_vwave_active(i_active, j_active) = mat_vwave_observed(vec_active_samples[i_active], vec_active_samples[j_active]);
    }
    TDecompChol chol(mat_vwave_active);
    if (!chol.Decompose()) {
        TNamed("failure_reason", "训练观测协方差 Cholesky 分解失败").Write();
        std::cerr << "训练观测协方差 Cholesky 分解失败\n";
        return;
    }
    const TMatrixD mat_lchol(TMatrixD::kTransposed, chol.GetU());
    const TMatrixD mat_identity(TMatrixD::kUnit, TMatrixD(n_active, n_active));
    const TMatrixD mat_lwhite = SimAnalysis::TriangularSolve(mat_lchol, mat_identity, true);
    const TMatrixD mat_lwhite_transpose(TMatrixD::kTransposed, mat_lwhite);
    TMatrixD V0(n_active, n_active), mat_w2(n_active, n_active); // W2 为本轮最高有效档的中心电荷平方乘 V2。
    TMatrixD mat_v0white_previous(mat_identity), mat_v2white_previous(n_active, n_active);
    TMatrixD mat_v0_observed(kSamples, kSamples), mat_v2_observed(kSamples, kSamples);
    double previous_min_q2 = 0., previous_max_q2 = 0.;
    int iteration = 0, current_event = -1, fitted_bins = 0, skipped_updates = 0;
    int inner_update = 0, max_inner_updates = 0, negative_charge_count = 0;
    int excluded_from_fit = 0, returned_to_fit = 0;
    double charge_change = 0., covariance_change = 0., current_charge = 0., trial_charge = 0.;
    bool converged = false;
    TTree t_iterations("training_iterations", "每轮训练电荷与白化协方差的变化");
    t_iterations.Branch("iteration", &iteration);
    t_iterations.Branch("fitted_bins", &fitted_bins);
    t_iterations.Branch("charge_change", &charge_change);
    t_iterations.Branch("covariance_change", &covariance_change);
    t_iterations.Branch("skipped_updates", &skipped_updates);
    t_iterations.Branch("max_inner_updates", &max_inner_updates);
    t_iterations.Branch("negative_charge_count", &negative_charge_count);
    t_iterations.Branch("excluded_from_fit", &excluded_from_fit);
    t_iterations.Branch("returned_to_fit", &returned_to_fit);
    std::string skip_reason;
    TTree t_skipped_events("skipped_updates", "内层求解未完成而保留外轮开始时电荷的事例");
    t_skipped_events.Branch("iteration", &iteration);
    t_skipped_events.Branch("event", &current_event);
    t_skipped_events.Branch("charge", &current_charge);
    t_skipped_events.Branch("inner_update", &inner_update);
    t_skipped_events.Branch("reason", &skip_reason);
    double cut_charge = 0.;
    double last_nonzero_charge = 0.;
    TTree t_negative_events("negative_charge_cuts", "各轮预测为负而置零的事例");
    t_negative_events.Branch("iteration", &iteration); // 0 为初始同方差估计。
    t_negative_events.Branch("event", &current_event);
    t_negative_events.Branch("inner_update", &inner_update);
    t_negative_events.Branch("charge_before_cut", &trial_charge);
    t_negative_events.Branch("charge", &cut_charge);
    t_negative_events.Branch("retry_charge", &last_nonzero_charge);

    // ===== 3. 外轮拟合协方差，内层逐事例迭代电荷 =====
    for (int i_evt = 0; i_evt < n_events; ++i_evt) {
        if (vec_charge[i_evt] < 0.) {
            current_event = vec_event_ids[i_evt];
            trial_charge = vec_charge[i_evt];
            last_nonzero_charge = vec_retry_charges[i_evt];
            if (t_negative_events.Fill() < 0)
                throw std::runtime_error("无法记录初始负电荷事例");
            vec_charge[i_evt] = 0.;
            vec_cut_from_fit[i_evt] = true;
        }
    }
    for (iteration = 1; iteration <= max_training_iterations; ++iteration) {
        current_event = -1;
        excluded_from_fit = 0;
        std::map<int, std::vector<int>> charge_bins_map;
        for (int i_evt = 0; i_evt < n_events; ++i_evt) {
            if (vec_cut_from_fit[i_evt]) {
                ++excluded_from_fit;
                continue;
            }
            const int i_bin = std::floor(vec_charge[i_evt] / kBinWidth);
            charge_bins_map[i_bin].push_back(i_evt);
        }

        std::vector<TMatrixD> vec_bin_covariances;
        std::vector<double> vec_bin_mean_q2, vec_bin_center_q2, vec_bin_fit_weights;
        for (const auto& bin_item : charge_bins_map) {
            const int i_bin = bin_item.first;
            const auto& bin_entries = bin_item.second;
            const int bin_count = bin_entries.size();
            if (bin_count < kMinBinCount)
                continue;
            TVectorD vec_mean_waveform(n_active);
            double sum_q2 = 0.;
            for (int i_evt : bin_entries) {
                sum_q2 += vec_charge[i_evt] * vec_charge[i_evt];
                for (int i_sample = 0; i_sample < n_active; ++i_sample)
                    vec_mean_waveform[i_sample] += mat_waveforms(i_evt, vec_active_samples[i_sample]);
            }
            vec_mean_waveform *= 1. / bin_count;
            TMatrixD mat_vwave_bin(n_active, n_active);
            TVectorD vec_squared_distances(bin_count), vec_residual(n_active);
            for (int i_bin = 0; i_bin < bin_count; ++i_bin) {
                for (int i_sample = 0; i_sample < n_active; ++i_sample)
                    vec_residual[i_sample] = mat_waveforms(bin_entries[i_bin], vec_active_samples[i_sample]) - vec_mean_waveform[i_sample];
                mat_vwave_bin.Rank1Update(vec_residual, 1.); // 原地累加档内中心化波形的外积。
                vec_squared_distances[i_bin] = vec_residual.Norm2Sqr();
            }
            mat_vwave_bin *= 1. / (bin_count - 1);
            vec_squared_distances -= vec_squared_distances.Sum() / bin_count;
            // 迹的标准误平方为档内平方距离的样本方差再除以事例数。
            const double trace_error_sq = vec_squared_distances.Norm2Sqr() / (bin_count * (bin_count - 1.));
            if (!(trace_error_sq > 0.) || !std::isfinite(1. / trace_error_sq))
                throw std::runtime_error(Form("电荷档 %d 的迹标准误无效", i_bin * kBinWidth));
            vec_bin_covariances.push_back(mat_vwave_bin);
            vec_bin_mean_q2.push_back(sum_q2 / bin_count);
            const double bin_center_charge = (i_bin + 0.5) * kBinWidth;
            vec_bin_center_q2.push_back(bin_center_charge * bin_center_charge);
            vec_bin_fit_weights.push_back(1. / trace_error_sq);
        }
        fitted_bins = vec_bin_mean_q2.size();
        if (fitted_bins < 2)
            throw std::runtime_error("有效电荷档不足两档");
        const auto minmax_q2 = std::minmax_element(vec_bin_mean_q2.begin(), vec_bin_mean_q2.end()); // 用于比较外轮变化。
        const double min_q2 = *minmax_q2.first;
        const double max_q2 = *minmax_q2.second;
        const double fit_scale = vec_bin_center_q2.back(); // 分档按电荷升序，取最高有效档。
        const double sum_weight = std::accumulate(vec_bin_fit_weights.begin(), vec_bin_fit_weights.end(), 0.);
        TMatrixD mat_c0(n_active, n_active), mat_c1(n_active, n_active); // 档内协方差的加权矩。
        double mean_x = 0., mean_x2 = 0.;
        for (int i_bin = 0; i_bin < fitted_bins; ++i_bin) {
            const double x = vec_bin_center_q2[i_bin] / fit_scale;
            const double weight = vec_bin_fit_weights[i_bin] / sum_weight;
            mat_c0 += weight * vec_bin_covariances[i_bin];
            mat_c1 += (weight * x) * vec_bin_covariances[i_bin];
            mean_x += weight * x;
            mean_x2 += weight * x * x;
        }
        const double contraction = mean_x * mean_x / mean_x2;
        if (!(mean_x2 > 0.) || !(contraction < 1.))
            throw std::runtime_error("有效电荷档中心的 Q² 无法确定两个系数");

        // 交替做加权最小二乘更新，并把系数投影到半正定矩阵。
        const double scale = std::max(std::sqrt(mat_c0.E2Norm()), std::sqrt(mat_c1.E2Norm()) / mean_x2);
        const double fit_tolerance = 64. * std::numeric_limits<double>::epsilon() * scale * (1. - contraction);
        V0.Zero();
        mat_w2.Zero();
        double fit_step = 0.;
        do {
            for (int i_coefficient = 0; i_coefficient < 2; ++i_coefficient) {
                const TMatrixD mat_unconstrained = i_coefficient == 0
                    ? mat_c0 - mean_x * mat_w2 : (1. / mean_x2) * (mat_c1 - mean_x * V0);
                const TMatrixDSymEigen eigen(SimAnalysis::Symmetric(mat_unconstrained));
                const auto& eigenvalues = eigen.GetEigenValues();
                const auto& eigenvectors = eigen.GetEigenVectors();
                if (!SimAnalysis::Finite(eigenvalues) || !std::isfinite(eigenvectors.E2Norm()))
                    throw std::runtime_error("协方差系数特征分解含非有限值");
                TMatrixD mat_projected(mat_unconstrained);
                if (eigenvalues.Min() < 0.) {
                    mat_projected.Zero();
                    for (int i_active = 0; i_active < n_active; ++i_active) {
                        if (eigenvalues[i_active] > 0.) {
                            const TVectorD vec_direction(TMatrixDColumn_const(eigenvectors, i_active));
                            mat_projected.Rank1Update(vec_direction, eigenvalues[i_active]); // 仅重建正特征值方向。
                        }
                    }
                }
                if (i_coefficient == 0) {
                    V0 = mat_projected;
                } else {
                    fit_step = std::sqrt((mat_projected - mat_w2).E2Norm());
                    mat_w2 = mat_projected;
                }
            }
        } while (fit_step > fit_tolerance);

        const TMatrixD V2 = (1. / fit_scale) * mat_w2;
        // 把有效采样子矩阵复制回 28×28 的对应位置，零方差行列保留为零。
        for (int i_active = 0; i_active < n_active; ++i_active) {
            for (int j_active = 0; j_active < n_active; ++j_active) {
                mat_v0_observed(vec_active_samples[i_active], vec_active_samples[j_active]) = V0(i_active, j_active);
                mat_v2_observed(vec_active_samples[i_active], vec_active_samples[j_active]) = V2(i_active, j_active);
            }
        }
        const TMatrixD mat_v0white = mat_lwhite * V0 * mat_lwhite_transpose;
        const TMatrixD mat_v2white = mat_lwhite * V2 * mat_lwhite_transpose;
        // 比较覆盖两轮有效档的整个范围。白化矩阵随 Q² 线性变化，最大范数在端点。
        const double range_low = iteration == 1 ? min_q2 : std::min(previous_min_q2, min_q2);
        const double range_high = iteration == 1 ? max_q2 : std::max(previous_max_q2, max_q2);
        double reference_norm_sq = 0., difference_norm_sq = 0.;
        for (double q2 : {range_low, range_high}) {
            const TMatrixD mat_reference = mat_v0white_previous + q2 * mat_v2white_previous;
            const TMatrixD mat_current = mat_v0white + q2 * mat_v2white;
            reference_norm_sq = std::max(reference_norm_sq, mat_reference.E2Norm());
            difference_norm_sq = std::max(difference_norm_sq, (mat_current - mat_reference).E2Norm());
        }
        covariance_change = std::sqrt(difference_norm_sq / reference_norm_sq);
        if (!std::isfinite(covariance_change))
            throw std::runtime_error("协方差相对变化无效");
        mat_v0white_previous = mat_v0white;
        mat_v2white_previous = mat_v2white;
        previous_min_q2 = min_q2;
        previous_max_q2 = max_q2;

        charge_change = 0.;
        skipped_updates = 0;
        max_inner_updates = 0;
        negative_charge_count = 0;
        returned_to_fit = 0;
        bool fit_membership_changed = false;
        for (int i_evt = 0; i_evt < n_events; ++i_evt) {
            current_event = vec_event_ids[i_evt];
            current_charge = vec_charge[i_evt];
            last_nonzero_charge = vec_retry_charges[i_evt];
            trial_charge = vec_cut_from_fit[i_evt] ? last_nonzero_charge : current_charge;
            const TVectorD b(TMatrixDRow_const(mat_waveforms, i_evt));
            skip_reason.clear();
            // 固定本外轮的 V0、V2，只用内层当前的 Q 更新求解协方差。
            for (inner_update = 1; inner_update <= kMaxChargeUpdates; ++inner_update) {
                if (trial_charge != 0.)
                    last_nonzero_charge = trial_charge;
                const TMatrixD mat_vwave = mat_v0_observed + (trial_charge * trial_charge) * mat_v2_observed;
                const auto gls_result = SimAnalysis::Whiten(mat_a, mat_vwave);
                const double next_charge = (gls_result.M * b)[0];
                if (!std::isfinite(next_charge))
                    throw std::runtime_error("训练电荷更新含非有限值");
                const double inner_change = std::abs(next_charge - trial_charge);
                trial_charge = next_charge;
                if (trial_charge < 0. || inner_change <= kChargeTolerance)
                    break;
            }
            if (inner_update > kMaxChargeUpdates) {
                inner_update = kMaxChargeUpdates;
                skip_reason = "达到训练内层更新上限，电荷未收敛";
            }
            max_inner_updates = std::max(max_inner_updates, inner_update);
            if (!skip_reason.empty()) {
                ++skipped_updates;
                if (t_skipped_events.Fill() < 0)
                    throw std::runtime_error("无法记录跳过的更新");
                continue; // 保留电荷和分档资格，下一轮再更新。
            }
            if (trial_charge < 0.) {
                if (t_negative_events.Fill() < 0)
                    throw std::runtime_error("无法记录内层产生的负电荷事例");
                fit_membership_changed |= !vec_cut_from_fit[i_evt];
                vec_cut_from_fit[i_evt] = true;
                ++negative_charge_count;
                trial_charge = 0.;
            } else if (vec_cut_from_fit[i_evt]) {
                vec_cut_from_fit[i_evt] = false;
                fit_membership_changed = true;
                ++returned_to_fit;
            }
            if (trial_charge != 0.)
                last_nonzero_charge = trial_charge;
            vec_retry_charges[i_evt] = last_nonzero_charge;
            charge_change = std::max(charge_change, std::abs(trial_charge - current_charge));
            vec_charge[i_evt] = trial_charge;
        }
        if (t_iterations.Fill() < 0)
            throw std::runtime_error("无法写入训练迭代统计");
        if (iteration % 100 == 0)
            std::cout << "训练第 " << iteration << " 轮，电荷变化 " << charge_change
                      << "，协方差变化 " << covariance_change << "，跳过 " << skipped_updates << std::endl;
        if (!fit_membership_changed && skipped_updates == 0 &&
            charge_change <= kChargeTolerance && covariance_change <= kCovarianceTolerance) {
            converged = true;
            break;
        }
    }

    // ===== 4. 保存模型、收敛状态和变化记录 =====
    mode_directory->cd();
    if (t_iterations.Write() <= 0 || t_skipped_events.Write() <= 0 ||
        t_negative_events.Write() <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法保存训练迭代统计\n";
        return;
    }
    if (!converged) {
        TNamed("failure_reason", "达到训练轮数上限，仍有跳过的更新或电荷与协方差变化未达阈值").Write();
        std::cerr << "异方差 LCMV 训练达到轮数上限\n";
        return;
    }
    TParameter<int>("training_count", n_events).Write();
    mat_a.Write("A");
    mat_m0.Write("M_initial");
    mat_v0_observed.Write("V0_observed");
    if (mat_v2_observed.Write("V2_observed") <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法保存异方差 LCMV 模型\n";
        return;
    }
    solve_status.SetTitle("success");
    solve_status.Write("", TObject::kOverwrite);
}
