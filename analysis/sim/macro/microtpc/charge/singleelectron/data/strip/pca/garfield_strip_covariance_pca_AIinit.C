// 看各条信号的残差主要由哪些波形变化组成，以及减掉这些变化后还剩多少涨落。
// 残差=观测单条波形-ne乘该条训练响应；训练响应=本条有效训练信号之和/对应训练ne之和。
// 从 calibration.root 读取训练残差均值和协方差，从 vec_residual.root 读取已筛掉全零条波形的独立验证残差。
// 只用25..675 ns的27点。各条主成分（PC）由各自训练协方差求出，验证事件不参与确定它们的形状。
// 每个事件按自身残差求PC幅度，再扣除相应贡献，保留训练残差均值；不按时间点方差缩放。
// 输出CREATE，不覆盖已有文件；保存扣除0..27个PC的统计，完整协方差只保存扣除前和扣除1/2/3个PC后。
#include "../../../../../../../pubilc/MatrixUtils.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <array>
#include <iostream>

#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>
#include <numeric>
#include <string>

// 一个验证事件：事件编号、整次雪崩电子数ne，以及25..675 ns的27点单条波形残差。
struct NeStripPCAResidualSample {
    int event = 0;
    int ne = 0;
    TVectorD vec_residual{27};
};

void garfield_strip_covariance_pca_AIinit(const char* strip_file, const char* output_file) {
    // ===== 1. 读取单条信号验证结果及其标定文件 =====
    TFile file_strip(strip_file, "READ");
    auto* named_cal_path = file_strip.Get<TNamed>("data/calibration_file");
    if (file_strip.IsZombie() || !named_cal_path) {
        std::cerr << "无法读取单条信号残差或标定路径。\n";
        return;
    }
    TFile file_cal(named_cal_path->GetTitle(), "READ");
    if (file_cal.IsZombie())
        return;
    const char* k_names[8] = {"channel0", "channel1", "channel2", "channel3", "channel4", "channel5", "channel6", "channel7"};
    // ===== 2. 建立统计表，保存每个验证事件的PC幅度及扣除前后残差 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建结果（不覆盖已有文件）：" << output_file << '\n';
        return;
    }
    auto* dir_data = file_out.mkdir("data");
    dir_data->cd();
    TNamed named_status("solve_status", "failed");
    named_status.Write();
    int i_chan = 0; // 原读出条编号0..7，每条独立确定PC。
    std::string channel_name;
    int removed_components = 0; // 扣除前K个主成分，K=0表示不扣除。
    int sample_kind = 0; // 0=偶数训练统计，1=奇数独立验证统计。
    Long64_t count = 0;
    // 【定义】total_variance为27个时间点的方差之和，mean_time_variance再除以27。
    // remaining_fraction为扣除后的总方差/扣除前的总方差；centered_wave_rms为时间平均方差开方。
    double total_variance = 0.;
    double mean_time_variance = 0.;
    double remaining_fraction = 0.;
    double centered_wave_rms = 0.;
    // 【定义】bias_rms为平均残差波形的均方根（RMS），只反映平均偏差。
    // waveform_rmse为所有事件、所有时间点残差的平方平均再开方，同时包含平均偏差和事件涨落。
    double bias_rms = 0.;
    double waveform_rmse = 0.;
    TTree t_summary("variance_summary", "ne residual variance after removing K training PCA components");
    t_summary.Branch("channel", &i_chan);
    t_summary.Branch("channel_name", &channel_name);
    t_summary.Branch("sample_kind", &sample_kind);
    t_summary.Branch("removed_components", &removed_components);
    t_summary.Branch("count", &count);
    t_summary.Branch("total_variance", &total_variance);
    t_summary.Branch("mean_time_variance", &mean_time_variance);
    t_summary.Branch("remaining_variance_fraction", &remaining_fraction);
    t_summary.Branch("centered_wave_rms", &centered_wave_rms);
    t_summary.Branch("bias_rms", &bias_rms);
    t_summary.Branch("waveform_rmse", &waveform_rmse);
    int score_event = 0;
    int score_ne = 0;
    double vec_score[27]{}; // 本事件沿27个PC的幅度，按训练方差从大到小排列。
    double vec_residual_before[27]{}; // 本事件原残差。
    double vec_residual_after3[27]{}; // 本事件扣掉前三个PC贡献后的残差。
    TTree t_scores("validation_scores", "Projection scores from held-out residual itself; descriptive only");
    t_scores.Branch("channel", &i_chan);
    t_scores.Branch("channel_name", &channel_name);
    t_scores.Branch("event", &score_event);
    t_scores.Branch("ne", &score_ne);
    t_scores.Branch("score", vec_score, "score[27]/D");
    t_scores.Branch("residual_before", vec_residual_before, "residual_before[27]/D");
    t_scores.Branch("residual_after3", vec_residual_after3, "residual_after3[27]/D");
    // ===== 3. 逐条读取训练统计和独立验证残差，不合并各条 =====
    for (i_chan = 0; i_chan < 8; ++i_chan) {
        channel_name = k_names[i_chan];
        const auto* p_v_training = file_cal.Get<TMatrixD>(Form("data/%s/Vwave_training", k_names[i_chan]));
        const auto* p_mean_training = file_cal.Get<TVectorD>(Form("data/%s/training_mean_residual", k_names[i_chan]));
        const auto* p_count_training = file_cal.Get<TParameter<Long64_t>>(Form("data/%s/training_count", k_names[i_chan]));
        auto* t_events = file_strip.Get<TTree>(Form("data/ne/strips/%s/events", k_names[i_chan]));
        if (!p_v_training || !p_mean_training || !p_count_training || !t_events) {
            std::cerr << "缺少单条信号训练统计或验证残差：" << k_names[i_chan] << '\n';
            return;
        }
        // 独立复制原28点统计的下标1..27，得到25..675 ns的27×27协方差和27点训练均值。
        const TMatrixD mat_v_train = p_v_training->GetSub(1, 27, 1, 27);
        const TVectorD vec_mean_training = p_mean_training->GetSub(1, 27);
        const Long64_t n_training = p_count_training->GetVal();
        int event = 0;
        int ne = 0;
        double vec_residual[28]{};
        t_events->SetBranchAddress("event", &event);
        t_events->SetBranchAddress("ne", &ne);
        t_events->SetBranchAddress("residual", vec_residual);
        std::vector<NeStripPCAResidualSample> vec_samples;
        vec_samples.reserve(t_events->GetEntries());
        for (Long64_t i_entry = 0; i_entry < t_events->GetEntries(); ++i_entry) {
            if (t_events->GetEntry(i_entry) <= 0) {
                std::cerr << "单条信号验证事例读取失败。\n";
                return;
            }
            // 独立复制本事件残差的第1..27点，不修改输入树的28点缓冲。
            vec_samples.push_back({event, ne, TVectorD(27, vec_residual + 1)});
        }
        t_events->ResetBranchAddresses();
        TVectorD vec_mean_validation(27);
        for (const auto& sample : vec_samples) {
            vec_mean_validation += sample.vec_residual;
        }
        const Long64_t n_validation = vec_samples.size();
        if (n_training < 2 || n_validation < 2) {
            std::cerr << "训练或验证事例不足：" << k_names[i_chan] << '\n';
            return;
        }
        vec_mean_validation *= 1. / n_validation;
        // 验证协方差用验证集自己的均值：每个事件减去该均值，再累加外积并除以事件数减1。
        TMatrixD mat_v_validation(27, 27); // 27×27，单位为模拟信号幅度的平方。
        for (const auto& sample : vec_samples) {
            const TVectorD vec_centered = sample.vec_residual - vec_mean_validation;
            mat_v_validation.Rank1Update(vec_centered, 1. / (n_validation - 1.)); // 原地累加该事件对协方差的贡献。
        }

        // ===== 4. 求训练残差的主成分，并按各自方差从大到小排序 =====
        const TMatrixDSym mat_sym_training(27, mat_v_train.GetMatrixArray()); // 独立复制27×27训练协方差。
        const TMatrixDSymEigen eigen_decomp(mat_sym_training);
        // 特征向量给出PC的27点波形形状，特征值给出沿该形状变化的训练方差。
        const auto& vec_eigenvalues = eigen_decomp.GetEigenValues();
        const auto& mat_eigenvectors = eigen_decomp.GetEigenVectors();
        std::array<int, 27> vec_order;
        std::iota(vec_order.begin(), vec_order.end(), 0);
        std::sort(vec_order.begin(), vec_order.end(), [&](int i_a, int i_b) { return vec_eigenvalues[i_a] > vec_eigenvalues[i_b]; });
        TVectorD vec_lambda(27); // 降序特征值，每个主成分的训练残差方差。
        TMatrixD mat_upca(27, 27); // 每列是一个27点PC波形，平方和为1；列顺序与vec_lambda一致。
        for (int i_pc = 0; i_pc < 27; ++i_pc) {
            vec_lambda[i_pc] = vec_eigenvalues[vec_order[i_pc]];
            // 独立复制特征向量，统一绝对峰值为正后写入mat_upca；后续得分直接使用此方向。
            TVectorD vec_direction(TMatrixDColumn_const(mat_eigenvectors, vec_order[i_pc]));
            int i_peak = 0;
            for (int i_t = 1; i_t < 27; ++i_t) {
                if (std::abs(vec_direction[i_t]) > std::abs(vec_direction[i_peak]))
                    i_peak = i_t;
            }
            if (vec_direction[i_peak] < 0.)
                vec_direction *= -1.;
            TMatrixDColumn(mat_upca, i_pc) = vec_direction;
            if (!std::isfinite(vec_lambda[i_pc]) || vec_lambda[i_pc] < -1.e-12 * std::abs(vec_eigenvalues[vec_order[0]])) {
                std::cerr << "训练协方差分解出现非有限或明显负特征值。\n";
                return;
            }
        }
        const TMatrixD mat_upca_t(TMatrixD::kTransposed, mat_upca);
        auto* dir_chan = dir_data->mkdir(k_names[i_chan]);
        dir_chan->cd();
        mat_v_train.Write("Vwave_training_before");
        mat_v_validation.Write("Vwave_validation_before");
        vec_mean_training.Write("training_mean_residual");
        vec_mean_validation.Write("validation_mean_residual");
        vec_lambda.Write("training_eigenvalues");
        mat_upca.Write("training_components");
        TParameter<Long64_t>("training_count", n_training).Write();
        TParameter<Long64_t>("validation_count", n_validation).Write();
        // 先保存每个验证事件的PC幅度，以及扣除前三个PC后的残差。
        // 【定义】vec_centered为本事件残差减训练残差均值；vec_projection中的每个值是沿对应PC的幅度。
        // 用该幅度乘PC波形，从原残差中减去；训练残差均值仍保留。
        for (const auto& sample : vec_samples) {
            score_event = sample.event;
            score_ne = sample.ne;
            const TVectorD vec_centered = sample.vec_residual - vec_mean_training;
            const TVectorD vec_projection = mat_upca_t * vec_centered;
            TVectorD vec_corrected(sample.vec_residual);
            for (int i_pc = 0; i_pc < 3; ++i_pc) {
                const TVectorD vec_direction(TMatrixDColumn_const(mat_upca, i_pc)); // 独立复制第k个主成分。
                vec_corrected -= vec_projection[i_pc] * vec_direction;
            }
            std::copy(vec_projection.GetMatrixArray(), vec_projection.GetMatrixArray() + 27, vec_score);
            std::copy(sample.vec_residual.GetMatrixArray(), sample.vec_residual.GetMatrixArray() + 27, vec_residual_before);
            std::copy(vec_corrected.GetMatrixArray(), vec_corrected.GetMatrixArray() + 27, vec_residual_after3);
            t_scores.Fill();
        }

        // ===== 5. 扣除前K个主成分对应的残差涨落，再计算剩余协方差 =====
        // 每个事件先减去训练残差均值，求出各PC的幅度，再从原残差中扣除这些PC贡献。
        // 保留训练残差均值；训练集和验证集分别计算扣除后的协方差。
        // P表示上述扣除操作，下面直接用P*V*P^T计算协方差，不必逐事件重新计算。
        TMatrixD mat_p(27, 27); // 从单位矩阵开始，每次增加扣除一个PC的操作。
        mat_p.UnitMatrix();
        TMatrixD mat_var_training(27, 28); // 行为时间下标0..26，列为已扣除主成分数K=0..27。
        TMatrixD mat_var_validation(27, 28); // 与训练方差表相同布局，记录验证集。
        TMatrixD mat_mean_validation_after(27, 28); // 每列为扣除前K个PC后的验证平均残差。
        double vec_orig_trace[2]{}; // 训练集和验证集各自未扣除时的总方差。
        for (int i_pc = 0; i_pc <= 27; ++i_pc) {
            if (i_pc > 0) {
                const TVectorD vec_direction(TMatrixDColumn_const(mat_upca, i_pc - 1)); // 复制已排序的训练主成分。
                mat_p.Rank1Update(vec_direction, -1.); // 原地更新P，使其再减掉本PC方向的贡献。
            }
            dir_chan->cd();
            const TMatrixD mat_p_t(TMatrixD::kTransposed, mat_p);
            for (sample_kind = 0; sample_kind < 2; ++sample_kind) {
                const TMatrixD& mat_v_before = sample_kind == 0 ? mat_v_train : mat_v_validation;
                const TVectorD& vec_mean_before = sample_kind == 0 ? vec_mean_training : vec_mean_validation;
                // 对当前样本分别计算：扣除后的协方差，以及保留训练均值后的平均残差。
                const TMatrixD mat_v_after = mat_p * mat_v_before * mat_p_t;
                const TVectorD vec_mean_after = vec_mean_training + mat_p * (vec_mean_before - vec_mean_training);
                count = sample_kind == 0 ? n_training : n_validation;
                total_variance = 0.;
                for (int i_t = 0; i_t < 27; ++i_t) {
                    total_variance += mat_v_after(i_t, i_t);
                    (sample_kind == 0 ? mat_var_training : mat_var_validation)(i_t, i_pc) = mat_v_after(i_t, i_t);
                    if (sample_kind == 1)
                        mat_mean_validation_after(i_t, i_pc) = vec_mean_after[i_t];
                }
                total_variance = std::max(0., total_variance);
                if (i_pc == 0)
                    vec_orig_trace[sample_kind] = total_variance;
                remaining_fraction = vec_orig_trace[sample_kind] > 0. ? total_variance / vec_orig_trace[sample_kind] : 0.;
                // 先汇总27个时间点的方差，再开方，衡量扣除后剩余的事件涨落。
                mean_time_variance = total_variance / 27.;
                centered_wave_rms = std::sqrt(mean_time_variance);
                // 单独计算平均偏差；RMSE再把平均偏差和事件涨落合在一起。
                bias_rms = std::sqrt(vec_mean_after.Norm2Sqr() / 27.); // Norm2Sqr求27点平均残差的平方和，不修改向量。
                waveform_rmse = std::sqrt((count - 1.) / count * mean_time_variance + bias_rms * bias_rms);
                removed_components = i_pc;
                t_summary.Fill();
                if (i_pc >= 1 && i_pc <= 3)
                    mat_v_after.Write(Form("Vwave_%s_after_K%d", sample_kind == 0 ? "training" : "validation", i_pc));
            }
        }
        dir_chan->cd();
        mat_var_training.Write("time_variance_training_vs_K");
        mat_var_validation.Write("time_variance_validation_vs_K");
        mat_mean_validation_after.Write("mean_residual_validation_vs_K");
    }
    // ===== 6. 保存统计表、输入来源和各统计量的含义 =====
    dir_data->cd();
    TNamed("component_sign_convention", "全部27个PC按特征值降序排列后，令绝对峰值采样点为正（并列取最早时间点），再计算得分；训练、验证和下游绘图直接使用同一方向。").Write();
    t_summary.Write();
    t_scores.Write();
    TNamed("strip_input_file", strip_file).Write();
    TNamed("calibration_file", file_cal.GetName()).Write();
    TNamed("channel_definition", "channel=0..7对应X center、X minus2、X plus2、X minus1、X plus1、Y center、Y minus1、Y plus1。"
           "各条独立分析，沿用逐条验证样本；sample_kind=0训练、1验证。").Write();
    TNamed("statistics_definition", "K为扣除的训练PC数，K=0为原残差。总方差=tr(V_K)，时间平均方差=tr(V_K)/27，"
           "剩余比例=同一样本tr(V_K)/tr(V_0)。中心化波形RMS为时间平均方差开方，bias_rms为平均残差波形的RMS，"
           "waveform_rmse同时计入中心化涨落及平均残差。方差单位为模拟幅度平方，RMS为模拟幅度，PC形状L2范数为1。"
           " 完整K=0..27保留汇总和时间方差矩阵；协方差快照仅保留K=0/1/2/3"
           "（K=0用before矩阵表示，投影矩阵及移除协方差由训练PC和原矩阵推导，不重复保存）。").Write();
    TNamed("definition", "对观测-ne乘单位响应的训练残差协方差做PCA；响应=训练信号之和/训练ne之和。"
           " 仅训练集确定方向，验证集不参与选方向；不按时间点SD标准化，不修改特征值。"
           " 时间点为25–675 ns；特征值非有限或小于−1e−12乘最大特征值的绝对值时停止。"
           " P_K=I-U_K*U_K^T，扣除后残差=训练均值+P_K*(原残差-训练均值)，协方差=P_K*V*P_K^T。"
           " 验证PC系数由验证残差自身计算，仅用于理想投影诊断，不代表可直接部署的波形校正或显著性检验。").Write();
    named_status.SetTitle("success");
    named_status.Write("", TObject::kOverwrite);
    file_out.Close();
    std::cout << "Saved PCA residual covariance analysis: " << output_file << '\n';
}
