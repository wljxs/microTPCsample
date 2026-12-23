#ifndef SE_STRIP_TEMPLATE_AIINIT_H
#define SE_STRIP_TEMPLATE_AIINIT_H

#include <TFile.h>
#include <TMatrixD.h>
#include <TString.h>
#include <TVectorD.h>

#include <cmath>
#include <stdexcept>
#include <vector>

namespace SeStrip {
constexpr int kStrips = 5;
constexpr int kSamples = 28;
constexpr int kLayers = 5;
constexpr double kPitchMm = 0.40;
constexpr double kPositionThreshold = 1e-12;

// 全局中心物理条 s=2 的 25 ns 响应：A 为每层单位电荷波形，M 为加权最小二乘解算矩阵。
struct SeGlobalModel {
    TMatrixD mat_A;  // 28×5，行=25 ns 采样 j=0..27，列=层 l=0..4（无量纲）
    TMatrixD mat_M;  // 5×28，行=层 l=0..4，列=采样 j=0..27（无量纲）

    // 赋值前按源矩阵维度调整尺寸，支持默认构造后接收按值返回的模型。
    SeGlobalModel& operator=(const SeGlobalModel& other) {
        if (this == &other)
            return *this;
        mat_A.ResizeTo(other.mat_A.GetNrows(), other.mat_A.GetNcols());
        mat_A = other.mat_A;
        mat_M.ResizeTo(other.mat_M.GetNrows(), other.mat_M.GetNcols());
        mat_M = other.mat_M;
        return *this;
    }
};

// 单读出条 2D 分格响应：du/v 边界（mm）、稀疏回退标记与物理 TMatrixD[iu][iv] 格矩阵。
struct SeStripGrid {
    TVectorD vec_du_edges;  // Δu 分格边界（mm），长度 nu+1
    TVectorD vec_v_edges;   // v 分格边界（mm），长度 nv+1
    int nu = 0;             // Δu 方向格数
    int nv = 0;             // v 方向格数
    std::vector<std::vector<double>> vec_cell_sparse;  // [iu][iv]，>0.5 表示回退全局 A/M
    std::vector<std::vector<TMatrixD>> vec_cell_mat_A;  // [iu][iv]，每格 28×5（无量纲）
    std::vector<std::vector<TMatrixD>> vec_cell_mat_M;  // [iu][iv]，每格 5×28（无量纲）

    // 赋值前按源表维度与矩阵大小调整尺寸，支持默认构造后接收按值返回的网格。
    SeStripGrid& operator=(const SeStripGrid& other) {
        if (this == &other)
            return *this;
        nu = other.nu;
        nv = other.nv;
        vec_du_edges.ResizeTo(other.vec_du_edges.GetNoElements());
        vec_du_edges = other.vec_du_edges;
        vec_v_edges.ResizeTo(other.vec_v_edges.GetNoElements());
        vec_v_edges = other.vec_v_edges;
        vec_cell_sparse = other.vec_cell_sparse;
        vec_cell_mat_A.assign(nu, std::vector<TMatrixD>(nv));
        vec_cell_mat_M.assign(nu, std::vector<TMatrixD>(nv));
        for (int iu = 0; iu < nu; ++iu) {
            for (int iv = 0; iv < nv; ++iv) {
                vec_cell_mat_A[iu][iv].ResizeTo(other.vec_cell_mat_A[iu][iv].GetNrows(),
                                                other.vec_cell_mat_A[iu][iv].GetNcols());
                vec_cell_mat_A[iu][iv] = other.vec_cell_mat_A[iu][iv];
                vec_cell_mat_M[iu][iv].ResizeTo(other.vec_cell_mat_M[iu][iv].GetNrows(),
                                                other.vec_cell_mat_M[iu][iv].GetNcols());
                vec_cell_mat_M[iu][iv] = other.vec_cell_mat_M[iu][iv];
            }
        }
        return *this;
    }
};

// 读取 data/global_ols_<axis>/{A,M}；对象缺失或维度错误抛异常。
inline SeGlobalModel load_se_global_model(TFile& file_in, const char* axis) {
    const TString axis_name(axis);
    if (axis_name != "X" && axis_name != "Y")
        throw std::runtime_error("全局模型方向名必须为 X 或 Y");
    const TString prefix = TString::Format("data/global_ols_%s/", axis);
    const auto* p_mat_A = file_in.Get<TMatrixD>((prefix + "A").Data());
    const auto* p_mat_M = file_in.Get<TMatrixD>((prefix + "M").Data());
    if (!p_mat_A || !p_mat_M || p_mat_A->GetNrows() != kSamples ||
        p_mat_A->GetNcols() != kLayers || p_mat_M->GetNrows() != kLayers ||
        p_mat_M->GetNcols() != kSamples) {
        throw std::runtime_error("全局模型 A/M 缺失或维度不是 28×5/5×28");
    }
    SeGlobalModel model;
    model.mat_A.ResizeTo(kSamples, kLayers);
    model.mat_M.ResizeTo(kLayers, kSamples);
    model.mat_A = *p_mat_A;
    model.mat_M = *p_mat_M;
    return model;
}

// 读取 data/<table_name> 的 du/v 边界、cell_sparse 与全部 cell_<iu>_<iv>/{A,M}；
// 对象缺失、长度或维度错误抛异常。
inline SeStripGrid load_se_strip_grid(TFile& file_in, const char* table_name) {
    const TString prefix = TString::Format("data/%s/", table_name);
    const auto* p_du_edges = file_in.Get<TVectorD>((prefix + "du_edges").Data());
    const auto* p_v_edges = file_in.Get<TVectorD>((prefix + "v_edges").Data());
    const auto* p_sparse_vec = file_in.Get<TVectorD>((prefix + "cell_sparse").Data());
    if (!p_du_edges || !p_v_edges || !p_sparse_vec || p_du_edges->GetNoElements() < 2 ||
        p_v_edges->GetNoElements() < 2) {
        throw std::runtime_error("2D 响应表缺少 du/v 边界或 cell_sparse");
    }
    SeStripGrid grid;
    grid.nu = p_du_edges->GetNoElements() - 1;
    grid.nv = p_v_edges->GetNoElements() - 1;
    const int n_cells = grid.nu * grid.nv;
    if (p_sparse_vec->GetNoElements() != n_cells)
        throw std::runtime_error("cell_sparse 长度与格数不一致");
    grid.vec_du_edges.ResizeTo(*p_du_edges);
    grid.vec_du_edges = *p_du_edges;
    grid.vec_v_edges.ResizeTo(*p_v_edges);
    grid.vec_v_edges = *p_v_edges;
    grid.vec_cell_sparse.assign(grid.nu, std::vector<double>(grid.nv, 0.));
    grid.vec_cell_mat_A.assign(grid.nu, std::vector<TMatrixD>(grid.nv));
    grid.vec_cell_mat_M.assign(grid.nu, std::vector<TMatrixD>(grid.nv));
    for (int iv = 0; iv < grid.nv; ++iv) {
        for (int iu = 0; iu < grid.nu; ++iu) {
            const int cell = iv * grid.nu + iu;
            grid.vec_cell_sparse[iu][iv] = (*p_sparse_vec)(cell);
            const TString cell_prefix = prefix + TString::Format("cell_%d_%d/", iu, iv);
            const auto* p_mat_A = file_in.Get<TMatrixD>(cell_prefix + "A");
            const auto* p_mat_M = file_in.Get<TMatrixD>(cell_prefix + "M");
            if (!p_mat_A || !p_mat_M || p_mat_A->GetNrows() != kSamples ||
                p_mat_A->GetNcols() != kLayers || p_mat_M->GetNrows() != kLayers ||
                p_mat_M->GetNcols() != kSamples) {
                throw std::runtime_error("2D 响应表格矩阵缺失或维度错误");
            }
            grid.vec_cell_mat_A[iu][iv].ResizeTo(kSamples, kLayers);
            grid.vec_cell_mat_A[iu][iv] = *p_mat_A;
            grid.vec_cell_mat_M[iu][iv].ResizeTo(kLayers, kSamples);
            grid.vec_cell_mat_M[iu][iv] = *p_mat_M;
        }
    }
    return grid;
}
}  // namespace SeStrip

#endif
