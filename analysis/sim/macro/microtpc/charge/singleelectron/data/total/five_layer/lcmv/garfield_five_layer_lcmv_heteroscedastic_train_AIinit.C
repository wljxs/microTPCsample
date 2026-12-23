#include "../garfield_five_layer_covariance_fit_AIinit.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <iostream>
#include <map>
#include <stdexcept>

// 使用新版五层同方差 LCMV 模型、其五层响应文件，以及同一发射层的 X_center 训练总波形。
// 训练波形为正 ne 偶数事例，50 ns 整形，0–675 ns 按 25 ns 采样。
void garfield_five_layer_lcmv_heteroscedastic_train_AIinit(const char* model_file, const char* training_file,
                                                         const char* output_file, int max_training_iterations = 300) {
    // ===== 1. 读取同层训练波形、固定偏置和初始权重 =====
    constexpr int kSamples = 28, kLayers = 5, kBinWidth = 25, kMinBinCount = 30, kMaxChargeUpdates = 300;
    constexpr double kChargeTolerance = 0.01, kCovarianceTolerance = 0.001;
    TFile model_input(model_file, "READ"), training_input(training_file, "READ");
    const auto* initial_status = model_input.Get<TNamed>("data/solve_status");
    const auto* training_layer = model_input.Get<TParameter<int>>("data/training_layer");
    const auto* response_file_named = model_input.Get<TNamed>("data/response_file");
    const auto* mat_a = model_input.Get<TMatrixD>("data/X_center/A");
    const auto* mat_m0 = model_input.Get<TMatrixD>("data/X_center/M");
    const auto* mat_vwave_observed = model_input.Get<TMatrixD>("data/X_center/Vwave_observed_training");
    const auto* vec_bias = model_input.Get<TVectorD>("data/X_center/waveform_bias");
    auto* training_tree = training_input.Get<TTree>("modes/X_center/training");
    if (!initial_status || TString(initial_status->GetTitle()) != "success" || !training_layer || !response_file_named ||
        !mat_a || !mat_m0 || !mat_vwave_observed || !vec_bias || !training_tree) {
        std::cerr << "无法读取五层同方差 LCMV 模型或训练样本\n";
        return;
    }
    TFile response_input(response_file_named->GetTitle(), "READ");
    const auto* mat_vwave_residual = response_input.Get<TMatrixD>(
        Form("data/X_center/tier%d/Vwave_training", training_layer->GetVal()));
    if (!mat_vwave_residual) {
        std::cerr << "无法读取训练真值残差协方差：" << response_file_named->GetTitle() << '\n';
        return;
    }
    int event_id = 0;
    TVectorD vec_observed(kSamples);
    auto* total_signal_ptr = &vec_observed;
    training_tree->SetBranchStatus("*", 0);
    training_tree->SetBranchStatus("event", 1);
    training_tree->SetBranchStatus("total_signal", 1);
    training_tree->SetBranchAddress("event", &event_id);
    training_tree->SetBranchAddress("total_signal", &total_signal_ptr);
    const int n_events = training_tree->GetEntries();
    TMatrixD mat_waveforms(n_events, kSamples); // 每行是扣固定偏置的 28 点观测。
    TMatrixD mat_charge(n_events, kLayers); // 每行是该训练事例的五层预测电荷，单位为电子。
    TMatrixD mat_retry_charge(n_events, kLayers);
    TVectorD vec_total_charge(n_events); // 【定义】五层预测电荷的带符号和，分档及协方差模型都用这个总量。
    std::vector<int> vec_event_ids(n_events);
    std::vector<bool> vec_cut_from_fit(n_events, false);
    for (int i_evt = 0; i_evt < n_events; ++i_evt) {
        if (training_tree->GetEntry(i_evt) <= 0 || !SimAnalysis::Finite(*total_signal_ptr)) {
            std::cerr << "无法读取有效训练波形，条目 " << i_evt << '\n';
            return;
        }
        const TVectorD vec_centered = *total_signal_ptr - *vec_bias;
        const TVectorD vec_initial_charge = (*mat_m0) * vec_centered;
        vec_event_ids[i_evt] = event_id;
        TMatrixDRow(mat_waveforms, i_evt) = vec_centered;
        TMatrixDRow(mat_charge, i_evt) = vec_initial_charge;
        TMatrixDRow(mat_retry_charge, i_evt) = vec_initial_charge;
        vec_total_charge[i_evt] = vec_initial_charge.Sum();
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
    training_layer->Write();
    TNamed("definition", "X_center，先扣固定五层训练偏置，初值采用同方差 LCMV。"
                         "五层带符号求和，按预测总电荷每 25 电子分档。每档至少 30 条。"
                         "用档内 N−1 波形协方差、迹标准误的逆平方和档中心平方拟合 V0+Q²V2。"
                         "V0 和 V2 约束为半正定，求解直接取当前 Q²。"
                         "每外轮固定系数，用 WhitenWithExactConstraints 逐事例更新五层电荷到收敛。"
                         "训练总电荷为负时整条电荷向量置零，下一轮从最近一次非零向量重试。"
                         "白化失败停止；训练内层到上限时保留外轮开始的电荷。").Write();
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
        if ((*mat_vwave_observed)(i_sample, i_sample) > 0.)
            vec_active_samples.push_back(i_sample);
    }
    const int n_active = vec_active_samples.size();
    TMatrixDSym mat_vwave_active(n_active);
    for (int i_active = 0; i_active < n_active; ++i_active) {
        for (int j_active = 0; j_active < n_active; ++j_active)
            mat_vwave_active(i_active, j_active) = (*mat_vwave_observed)(vec_active_samples[i_active], vec_active_samples[j_active]);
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
    TMatrixD V0(n_active, n_active), V2(n_active, n_active); // 仅有效采样上的拟合系数。
    TMatrixD mat_v0white_previous(mat_identity), mat_v2white_previous(n_active, n_active);
    TMatrixD mat_v0_observed(kSamples, kSamples), mat_v2_observed(kSamples, kSamples);
    double previous_min_q2 = 0., previous_max_q2 = 0.;
    int iteration = 0, current_event = -1, fitted_bins = 0, skipped_updates = 0;
    int inner_update = 0, max_inner_updates = 0, negative_charge_count = 0;
    int excluded_from_fit = 0, returned_to_fit = 0;
    double charge_change = 0., covariance_change = 0.;
    double current_total = 0., trial_total = 0., retry_total = 0.;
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
    TTree t_skipped_events("skipped_updates", "内层达到上限后保留外轮开始电荷的事例");
    t_skipped_events.Branch("iteration", &iteration);
    t_skipped_events.Branch("event", &current_event);
    t_skipped_events.Branch("total_charge", &current_total);
    t_skipped_events.Branch("inner_update", &inner_update);
    TTree t_negative_events("negative_charge_cuts", "总电荷为负而整条置零的事例");
    t_negative_events.Branch("iteration", &iteration); // 0 为初始同方差估计。
    t_negative_events.Branch("event", &current_event);
    t_negative_events.Branch("inner_update", &inner_update);
    t_negative_events.Branch("total_charge_before_cut", &trial_total);
    t_negative_events.Branch("retry_total_charge", &retry_total);

    // ===== 3. 外轮拟合协方差，内层逐事例迭代五层电荷 =====
    const TVectorD vec_zero_charge(kLayers);
    for (int i_evt = 0; i_evt < n_events; ++i_evt) {
        if (vec_total_charge[i_evt] < 0.) {
            current_event = vec_event_ids[i_evt];
            trial_total = vec_total_charge[i_evt];
            retry_total = trial_total;
            if (t_negative_events.Fill() < 0)
                throw std::runtime_error("无法记录初始负总电荷事例");
            TMatrixDRow(mat_charge, i_evt) = vec_zero_charge;
            vec_total_charge[i_evt] = 0.;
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
            const int i_bin = std::floor(vec_total_charge[i_evt] / kBinWidth);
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
                sum_q2 += vec_total_charge[i_evt] * vec_total_charge[i_evt];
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
        FiveLayer::fit_charge_covariance(vec_bin_covariances, vec_bin_center_q2, vec_bin_fit_weights, V0, V2);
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
            current_total = vec_total_charge[i_evt];
            const TVectorD vec_current_charge(TMatrixDRow_const(mat_charge, i_evt));
            TVectorD vec_last_nonzero_charge(TMatrixDRow_const(mat_retry_charge, i_evt));
            TVectorD vec_trial_charge = vec_cut_from_fit[i_evt] ? vec_last_nonzero_charge : vec_current_charge;
            const TVectorD b(TMatrixDRow_const(mat_waveforms, i_evt));
            trial_total = vec_trial_charge.Sum();
            // 本外轮固定 V0、V2，每次只用当前五层总电荷更新协方差。
            for (inner_update = 1; inner_update <= kMaxChargeUpdates; ++inner_update) {
                if (vec_trial_charge.Norm2Sqr() > 0.)
                    vec_last_nonzero_charge = vec_trial_charge;
                const TMatrixD mat_vwave = mat_v0_observed + (trial_total * trial_total) * mat_v2_observed;
                const auto gls_result = SimAnalysis::WhitenWithExactConstraints(*mat_a, mat_vwave);
                const TVectorD vec_next_charge = gls_result.M * b;
                if (!SimAnalysis::Finite(vec_next_charge))
                    throw std::runtime_error(Form("训练电荷非有限，外轮 %d，事例 %d", iteration, current_event));
                const double inner_change = (vec_next_charge - vec_trial_charge).NormInf();
                vec_trial_charge = vec_next_charge;
                trial_total = vec_trial_charge.Sum();
                if (trial_total < 0. || inner_change <= kChargeTolerance)
                    break;
            }
            max_inner_updates = std::max(max_inner_updates, std::min(inner_update, kMaxChargeUpdates));
            if (inner_update > kMaxChargeUpdates) {
                inner_update = kMaxChargeUpdates;
                ++skipped_updates;
                if (t_skipped_events.Fill() < 0)
                    throw std::runtime_error("无法记录跳过的更新");
                continue;
            }
            if (trial_total < 0.) {
                retry_total = vec_last_nonzero_charge.Sum();
                if (t_negative_events.Fill() < 0)
                    throw std::runtime_error("无法记录内层产生的负总电荷事例");
                fit_membership_changed |= !vec_cut_from_fit[i_evt];
                vec_cut_from_fit[i_evt] = true;
                ++negative_charge_count;
                vec_trial_charge.Zero();
                trial_total = 0.;
            } else if (vec_cut_from_fit[i_evt]) {
                vec_cut_from_fit[i_evt] = false;
                fit_membership_changed = true;
                ++returned_to_fit;
            }
            if (vec_trial_charge.Norm2Sqr() > 0.)
                vec_last_nonzero_charge = vec_trial_charge;
            TMatrixDRow(mat_retry_charge, i_evt) = vec_last_nonzero_charge;
            charge_change = std::max(charge_change, (vec_trial_charge - vec_current_charge).NormInf());
            TMatrixDRow(mat_charge, i_evt) = vec_trial_charge;
            vec_total_charge[i_evt] = trial_total;
        }
        if (t_iterations.Fill() < 0)
            throw std::runtime_error("无法写入训练迭代统计");
        if (iteration == 1 || iteration % 10 == 0)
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
    mat_a->Write("A");
    mat_m0->Write("M_initial");
    vec_bias->Write("waveform_bias");
    mat_vwave_residual->Write("Vwave_training_residual");
    mat_v0_observed.Write("V0_observed");
    if (mat_v2_observed.Write("V2_observed") <= 0 || output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法保存异方差 LCMV 模型\n";
        return;
    }
    solve_status.SetTitle("success");
    solve_status.Write("", TObject::kOverwrite);
}
