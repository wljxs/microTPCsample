#ifndef TRACK1_STRIP_SEG_STRIP_SUBZ_TEMPLATE_AIINIT_H
#define TRACK1_STRIP_SEG_STRIP_SUBZ_TEMPLATE_AIINIT_H

#include <TFile.h>
#include <TMatrixD.h>
#include <TParameter.h>
#include <TString.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace Track1StripSeg {
constexpr int kSubZTemplateLayers = 5;
constexpr int kSubZTemplateSamples5ns = 140;
constexpr int kSubZTemplateSignal = 27;
constexpr int kSubZTemplateExpectedBins = 10;

// 子 z 桶模板：du 方向 8 格、v 方向 5(X)/4(Y) 格，每格 140×50（列 layer*10+iz）5 ns 平均波形；
// tierLower/Upper 为五层 z 界（mm，旧 zbin 8 位圆整值）。
struct StripSubZTemplate {
    std::vector<double> vec_du_centers;                // du 方向单元中心（mm）
    double v_min;                                  // v 起点（mm）
    double v_period;                               // v 周期（mm）
    double vec_tier_lower[kSubZTemplateLayers];        // 各层 z 下界（mm）
    double vec_tier_upper[kSubZTemplateLayers];        // 各层 z 上界（mm）
    int n_sub_z_bins;                                // 每层 z 子桶数（固定 10）
    std::vector<std::vector<TMatrixD>> mat_wave5ns;   // [iu][iv]，每 cell 140×50，列 layer*10+iz
};

// 读取 data/strip_subz_<axis> 的边界/层界/nz_sub 与全部 cell wave5ns(140×50)；对象缺失或维度错误抛异常。
inline StripSubZTemplate load_strip_sub_z_template(TFile& template_file, const char* axis) {
    const TString axis_name(axis);
    if (axis_name != "X" && axis_name != "Y")
        throw std::runtime_error("子 z 模板方向名必须为 X 或 Y");
    const TString prefix = TString::Format("data/strip_subz_%s/", axis);
    const auto* vec_du_edges = template_file.Get<TVectorD>((prefix + "du_edges").Data());
    const auto* vec_v_edges = template_file.Get<TVectorD>((prefix + "v_edges").Data());
    const auto* lower_vec = template_file.Get<TVectorD>((prefix + "tier_lower").Data());
    const auto* upper_vec = template_file.Get<TVectorD>((prefix + "tier_upper").Data());
    const auto* nz_sub_param = template_file.Get<TParameter<int>>((prefix + "nz_sub").Data());
    if (!vec_du_edges || !vec_v_edges || !lower_vec || !upper_vec || !nz_sub_param)
        throw std::runtime_error("子 z 模板缺少 du/v 边界、tier 元数据或 nz_sub");
    if (lower_vec->GetNoElements() != kSubZTemplateLayers ||
        upper_vec->GetNoElements() != kSubZTemplateLayers)
        throw std::runtime_error("子 z 模板 tier 向量长度不是 5");
    const int n_sub_z = nz_sub_param->GetVal();
    if (n_sub_z != kSubZTemplateExpectedBins)
        throw std::runtime_error("子 z 模板 nz_sub 不是 10");
    const int nu = vec_du_edges->GetNoElements() - 1;
    const int nv = vec_v_edges->GetNoElements() - 1;
    if (nu < 1 || nv < 1)
        throw std::runtime_error("子 z 模板 du/v 边界数无效");
    StripSubZTemplate table;
    table.v_min = (*vec_v_edges)(0);
    table.v_period = (*vec_v_edges)(nv) - table.v_min;
    if (!(table.v_period > 0.))
        throw std::runtime_error("子 z 模板 v 周期无效");
    table.n_sub_z_bins = n_sub_z;
    table.vec_du_centers.resize(nu);
    for (int i_u = 0; i_u < nu; ++i_u)
        table.vec_du_centers[i_u] = 0.5 * ((*vec_du_edges)(i_u) + (*vec_du_edges)(i_u + 1));
    for (int i_layer = 0; i_layer < kSubZTemplateLayers; ++i_layer) {
        table.vec_tier_lower[i_layer] = (*lower_vec)(i_layer);
        table.vec_tier_upper[i_layer] = (*upper_vec)(i_layer);
    }
    table.mat_wave5ns.resize(nu);
    for (int i_u = 0; i_u < nu; ++i_u) {
        table.mat_wave5ns[i_u].resize(nv);
        for (int i_v = 0; i_v < nv; ++i_v) {
            const TString cell_name = prefix + TString::Format("cell_%d_%d/wave5ns", i_u, i_v);
            const auto* cell_wave = template_file.Get<TMatrixD>(cell_name.Data());
            if (!cell_wave || cell_wave->GetNrows() != kSubZTemplateSamples5ns ||
                cell_wave->GetNcols() != kSubZTemplateLayers * n_sub_z) {
                throw std::runtime_error("子 z 模板 cell 波形缺失或维度不是 140×50");
            }
            table.mat_wave5ns[i_u][i_v].ResizeTo(kSubZTemplateSamples5ns,
                                           kSubZTemplateLayers * n_sub_z);
            table.mat_wave5ns[i_u][i_v] = *cell_wave;
        }
    }
    return table;
}

// 取单层 27 个 25 ns 样本(j=1..27)：v 周期折叠得 iv，Δu 在相邻 du 格中心间线性插值，
// 按 z 取子 z 桶列 layer*10+iz，采样 5 ns 网格 m=5*j，与旧 zbin 查表一致；返回 27 维列向量。
inline TVectorD eval_sub_z_template25ns(const StripSubZTemplate& table, double du, double v,
                                     int i_layer, double z) {
    const int nu = static_cast<int>(table.vec_du_centers.size());
    const int nv = static_cast<int>(table.mat_wave5ns[0].size());
    const double v_raw = v - table.v_min;
    const double v_fold = table.v_min + (v_raw - table.v_period * std::floor(v_raw / table.v_period));
    const double v_scaled = (v_fold - table.v_min) / table.v_period * nv;
    const int i_v = std::clamp(static_cast<int>(std::floor(v_scaled)), 0, nv - 1);
    const double last_center = table.vec_du_centers[nu - 1];
    int left_cell = 0;
    if (du >= last_center) {
        left_cell = nu - 1;
    } else if (du > table.vec_du_centers[0]) {
        while (left_cell + 1 < nu && du > table.vec_du_centers[left_cell + 1])
            ++left_cell;
    }
    int right_cell = left_cell;
    double fraction = 0.;
    if (du > table.vec_du_centers[0] && du < last_center) {
        right_cell = left_cell + 1;
        fraction = (du - table.vec_du_centers[left_cell]) /
                   (table.vec_du_centers[right_cell] - table.vec_du_centers[left_cell]);
    }
    const double low = table.vec_tier_lower[i_layer];
    const double high = table.vec_tier_upper[i_layer];
    const int iz = std::clamp(
        static_cast<int>(std::floor((z - low) / (high - low) * table.n_sub_z_bins)),
        0, table.n_sub_z_bins - 1);
    const int source_column = i_layer * table.n_sub_z_bins + iz;
    const TMatrixD& left_wave = table.mat_wave5ns[left_cell][i_v];
    const TMatrixD& right_wave = table.mat_wave5ns[right_cell][i_v];
    TVectorD column(kSubZTemplateSignal);
    for (int i_row = 0; i_row < kSubZTemplateSignal; ++i_row) {
        const int sample = 5 * (i_row + 1);
        const double left_value = left_wave(sample, source_column);
        const double right_value = right_wave(sample, source_column);
        column(i_row) = (1. - fraction) * left_value + fraction * right_value;
    }
    return column;
}
}  // namespace Track1StripSeg

#endif
