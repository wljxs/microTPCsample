#include "../RegionFileSearch_AIinit.h"

#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

// 每格输入同一次分析的 calibration.root、ne_total.root、basis.root 和 scores.root。
// source_regions 是相同格的正式训练、验证输入目录，用于记录出处。
void garfield_grid_pca_shape_AIinit(const char* analyzed_regions, const char* source_regions,
                                   const char* output_file) {
    // ===== 1. 找到各格的协方差 PCA 结果 =====
    std::vector<TString> vec_cells;
    RegionFiles::find_directories(analyzed_regions, "scores.root", vec_cells);
    std::sort(vec_cells.begin(), vec_cells.end());
    if (vec_cells.empty()) {
        std::cerr << "没有找到分格验证得分：" << analyzed_regions << '\n';
        return;
    }

    constexpr int kSamples = 27;
    std::string cell_name, reference_calibration;
    double mat_component[2][kSamples]{}, vec_cosine_mean[2]{}, vec_cosine_derivative[2]{}, vec_response_projection[2]{};
    double mat_training_covariance[kSamples][kSamples]{};
    TTree t_shapes("shapes", "各格的 PC1、PC2、形状绝对余弦和训练残差协方差");
    t_shapes.SetDirectory(nullptr);
    t_shapes.Branch("cell", &cell_name);
    t_shapes.Branch("pc", mat_component, "pc[2][27]/D");
    t_shapes.Branch("cosine_mean", vec_cosine_mean, "cosine_mean[2]/D");
    t_shapes.Branch("cosine_derivative", vec_cosine_derivative, "cosine_derivative[2]/D");
    t_shapes.Branch("response_projection", vec_response_projection, "response_projection[2]/D");
    t_shapes.Branch("training_covariance", mat_training_covariance, "training_covariance[27][27]/D");

    int cell_index = 0, event = 0, ne = 0;
    double vec_event_score[2]{}, vec_event_cosine[2]{};
    TTree t_validation("validation", "按格保存验证事例的原始得分和带符号余弦");
    t_validation.SetDirectory(nullptr);
    t_validation.Branch("cell_index", &cell_index);
    t_validation.Branch("event", &event);
    t_validation.Branch("ne", &ne);
    t_validation.Branch("score", vec_event_score, "score[2]/D");
    t_validation.Branch("cosine", vec_event_cosine, "cosine[2]/D");

    // ===== 2. 各格比较训练形状，按验证事例号对齐残差与得分 =====
    for (const auto& cell : vec_cells) {
        cell_name = RegionFiles::relative_path(analyzed_regions, cell).Data();
        TFile calibration(TString::Format("%s/calibration.root", cell.Data()), "READ");
        TFile basis(TString::Format("%s/basis.root", cell.Data()), "READ");
        TFile residual(TString::Format("%s/ne_total.root", cell.Data()), "READ");
        TFile scores(TString::Format("%s/scores.root", cell.Data()), "READ");
        const auto* reference_named = calibration.Get<TNamed>("data/reference_calibration_file");
        const std::string reference_file = reference_named ? reference_named->GetTitle() : "";
        if (cell_index == 0)
            reference_calibration = reference_file;
        if (reference_file != reference_calibration) {
            std::cerr << "各格使用的响应口径不一致：" << cell_name << '\n';
            return;
        }
        const auto* response = calibration.Get<TVectorD>("data/X_center/unit_ne_response");
        const auto* training_mean = calibration.Get<TVectorD>("data/X_center/training_mean_residual");
        const auto* Vwave = calibration.Get<TMatrixD>("data/X_center/Vwave_training");
        const auto* mat_directions = basis.Get<TMatrixD>("data/X_center/training_components");
        auto* residual_events = residual.Get<TTree>("data/X_center/events");
        auto* score_events = scores.Get<TTree>("data/X_center/validation_scores");
        if (!response || !training_mean || !Vwave || !mat_directions || !residual_events || !score_events ||
            score_events->GetEntries() != residual_events->GetEntries()) {
            std::cerr << "无法配对分格 PCA 数据：" << cell_name << '\n';
            return;
        }

        const TVectorD mean_shape = response->GetSub(1, 27);
        TVectorD vec_derivative(kSamples);
        for (int i_t = 1; i_t <= kSamples; ++i_t) {
            vec_derivative[i_t - 1] = i_t < kSamples ? ((*response)[i_t + 1] - (*response)[i_t - 1]) / 50.
                : (3. * (*response)[27] - 4. * (*response)[26] + (*response)[25]) / 50.;
        }
        const double mean_norm = std::sqrt(mean_shape.Norm2Sqr());
        const double derivative_norm = std::sqrt(vec_derivative.Norm2Sqr());
        if (!(mean_norm > 0.) || !(derivative_norm > 0.)) {
            std::cerr << "训练响应形状或导数无效：" << cell_name << '\n';
            return;
        }
        for (int i_pc = 0; i_pc < 2; ++i_pc) {
            const TVectorD vec_direction(TMatrixDColumn_const(*mat_directions, i_pc));
            for (int i_t = 0; i_t < kSamples; ++i_t)
                mat_component[i_pc][i_t] = vec_direction.GetMatrixArray()[i_t];
            vec_response_projection[i_pc] = vec_direction * mean_shape;
            vec_cosine_mean[i_pc] = std::abs(vec_response_projection[i_pc]) / mean_norm;
            vec_cosine_derivative[i_pc] = std::abs(vec_direction * vec_derivative) / derivative_norm;
        }
        for (int i_t = 0; i_t < kSamples; ++i_t)
            for (int i_t2 = 0; i_t2 < kSamples; ++i_t2)
                mat_training_covariance[i_t][i_t2] = (*Vwave)(i_t + 1, i_t2 + 1);
        t_shapes.Fill();

        int score_event = 0;
        double waveform_residual[28]{}, vec_scores_by_pc[kSamples]{};
        residual_events->SetBranchAddress("event", &event);
        residual_events->SetBranchAddress("ne", &ne);
        residual_events->SetBranchAddress("waveform_residual", waveform_residual);
        score_events->SetBranchAddress("event", &score_event);
        score_events->SetBranchAddress("score", vec_scores_by_pc);
        const TVectorD vec_training_residual_mean = training_mean->GetSub(1, 27);
        for (Long64_t i_evt = 0; i_evt < residual_events->GetEntries(); ++i_evt) {
            if (residual_events->GetEntry(i_evt) <= 0 || score_events->GetEntry(i_evt) <= 0 || event != score_event) {
                std::cerr << "验证残差与得分事例不一致：" << cell_name << "，条目 " << i_evt << '\n';
                return;
            }
            // 【定义】PC 已为单位范数。旧口径以中心化验证残差的模为分母，零残差记 NaN。
            const TVectorD vec_centered = TVectorD(kSamples, waveform_residual + 1) - vec_training_residual_mean;
            const double norm_value = std::sqrt(vec_centered.Norm2Sqr());
            for (int i_pc = 0; i_pc < 2; ++i_pc) {
                vec_event_score[i_pc] = vec_scores_by_pc[i_pc];
                vec_event_cosine[i_pc] = norm_value > 0. ? std::clamp(vec_event_score[i_pc] / norm_value, -1., 1.)
                    : std::numeric_limits<double>::quiet_NaN();
            }
            t_validation.Fill();
        }
        ++cell_index;
    }

    // ===== 3. 保存数值供分格画图复用 =====
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建分格 PCA 形状统计：" << output_file << '\n';
        return;
    }
    output.mkdir("data")->cd();
    t_shapes.Write();
    t_validation.Write();
    TNamed("source_regions", source_regions).Write();
    TNamed("reference_calibration_file", reference_calibration.c_str()).Write();
    TNamed("response_scope", reference_calibration.empty() ? "local" : "global").Write();
    TNamed("definition", "各格独立计算训练残差均值及协方差 PCA，取 25–675 ns。形状比较取绝对余弦。"
                         "验证余弦为原始得分除以中心化残差的模。cell_index 对应 shapes 的行号。").Write();
}
