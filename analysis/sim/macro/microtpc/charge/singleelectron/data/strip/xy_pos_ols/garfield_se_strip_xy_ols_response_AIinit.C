#include "SeStripTemplate_AIinit.h"
#include "../../../../../../../pubilc/MatrixUtils.h"
#include <TDecompSVD.h>
#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>
#include <TVectorD.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>
namespace {
using namespace SeStrip;
struct TableSpec {                     // 2D 响应表规格
    const char* name;   // 表名
    int direction;      // 方向：0=X，1=Y
    int type;           // 权重类型：0=linear_2p，1=bspline_3p
    int nu;             // Δu 方向格数
    int nv;             // 正交 v 方向格数
    double du_half;     // Δu 支持半宽（mm）
    double v_min;       // 正交 v 起点（mm）
    double v_max;       // 正交 v 终点（mm）
};
struct CellAccumulator {               // 单格或全局中心条每层训练累加
    double numerator[kSamples][kLayers]{};      // 每采样每层波形和（无量纲）
    double weight_denominator[kLayers]{};       // 每层权重电荷和（e，全局 f=1）
    Long64_t sample_count[kLayers]{};           // 每层参与训练条数（仅格使用）
};
struct TableAccumulator {              // 2D 表累加器：cells[iu][iv] 为物理 [iu][iv] 格训练累加
    std::vector<std::vector<CellAccumulator>> cells;            // [iu][iv] 训练累加
    TableAccumulator(const TableSpec& table_spec)
        : cells(table_spec.nu, std::vector<CellAccumulator>(table_spec.nv)) {}
};
// 按分母填充 A(j,l)=Σw_s(j)/Σ(f*ne)（无量纲）；分母<=0 时该层置 0。
void fill_a(TMatrixD& mat_a, const double numerator[kSamples][kLayers], const double denominator[kLayers]) {
    for (int i_layer = 0; i_layer < kLayers; ++i_layer)
        for (int i_sample = 0; i_sample < kSamples; ++i_sample)
            mat_a(i_sample, i_layer) =
                denominator[i_layer] > 0. ? numerator[i_sample][i_layer] / denominator[i_layer] : 0.;
}
// 返回最终写入格的 27×5 A（j=1..27）的条件数 σmax/σmin；失败或奇异常为零时返回 0。
double active_condition(const TMatrixD& mat_a) {
    TMatrixD mat_active(kSamples - 1, kLayers);
    for (int i_layer = 0; i_layer < kLayers; ++i_layer)
        for (int i_sample = 1; i_sample < kSamples; ++i_sample)
            mat_active(i_sample - 1, i_layer) = mat_a(i_sample, i_layer);
    TDecompSVD svd(mat_active);
    if (!svd.Decompose())
        return 0.;
    const TVectorD& values = svd.GetSig();
    return values(0) > 0. && values(kLayers - 1) > 0. ? values(0) / values(kLayers - 1) : 0.;
}
}  // namespace
// 输入 data/training（layer、ne、x0、y0、x_wave/y_wave[5][28]）；输出 global_ols_X/Y 与 linear_2p_X/Y（8×5/8×4）、
// bspline_3p_X/Y（12×5/12×4）四张 2D 表：仅参考条 s=1..3，|Δu| 阈值 0.40/0.60；每格每层 A=Σw_s/Σ(f*ne)。
// 任一层训练数<10 或 Whiten 失败整格回退 global A/M（cell_sparse=1）；cell_cond 取最终 27×5 A(j=1..27) 条件数。
void garfield_se_strip_xy_ols_response_AIinit(const char* prepared_file, const char* output_file) {
    const int min_cell_layer_train = 10;
    // 【定义】type=0 两周期线性杠杆 f=1-|Δu|/0.40；type=1 三周期二次 B 样条 f=(u<0.5)?(0.75-u²):0.5*(1.5-u)²，u=|Δu|/0.40。
    const TableSpec specs[4] = {
        {"linear_2p_X", 0, 0, 8, 5, 0.40, 0.80, 1.20},
        {"linear_2p_Y", 1, 0, 8, 4, 0.40, 0.80, 1.20},
        {"bspline_3p_X", 0, 1, 12, 5, 0.60, 0.80, 1.20},
        {"bspline_3p_Y", 1, 1, 12, 4, 0.60, 0.80, 1.20},
    };
    TableAccumulator tables[4] = {specs[0], specs[1], specs[2], specs[3]};
    TFile file_in(prepared_file, "READ");
    const auto* p_prepare_status = file_in.Get<TNamed>("data/prepare_status");
    auto* t_training = file_in.Get<TTree>("data/training");
    if (file_in.IsZombie() || !p_prepare_status || !t_training ||
        TString(p_prepare_status->GetTitle()) != "success") {
        std::cerr << "无法读取单电子单读出条训练事例：" << prepared_file << '\n';
        return;
    }
    t_training->SetBranchStatus("*", 0);
    for (const char* branch_name : {"layer", "ne", "x0", "y0", "x_wave", "y_wave"})
        t_training->SetBranchStatus(branch_name, 1);
    int layer = 0, ne = 0;
    double x0 = 0., y0 = 0.;
    double arr_x_wave[kStrips][kSamples]{}, arr_y_wave[kStrips][kSamples]{};
    t_training->SetBranchAddress("layer", &layer);
    t_training->SetBranchAddress("ne", &ne);
    t_training->SetBranchAddress("x0", &x0);
    t_training->SetBranchAddress("y0", &y0);
    t_training->SetBranchAddress("x_wave", &arr_x_wave[0][0]);
    t_training->SetBranchAddress("y_wave", &arr_y_wave[0][0]);
    const Long64_t training_count = t_training->GetEntries();
    CellAccumulator arr_global_accumulator[2];
    for (Long64_t i_entry = 0; i_entry < training_count; ++i_entry) {
        t_training->GetEntry(i_entry);
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            const double (*p_wave)[kSamples] = i_dir == 0 ? arr_x_wave : arr_y_wave;
            CellAccumulator& global_acc = arr_global_accumulator[i_dir];
            global_acc.weight_denominator[layer] += ne;
            for (int i_sample = 0; i_sample < kSamples; ++i_sample)
                global_acc.numerator[i_sample][layer] += p_wave[2][i_sample];
            const double u0 = i_dir == 0 ? x0 : y0, v0 = i_dir == 0 ? y0 : x0;
            for (int i_table = 0; i_table < 4; ++i_table) {
                const TableSpec& table_spec = specs[i_table];
                if (table_spec.direction != i_dir)
                    continue;
                const int iv = std::clamp(
                    static_cast<int>(std::floor((v0 - table_spec.v_min) /
                                                (table_spec.v_max - table_spec.v_min) * table_spec.nv)),
                    0, table_spec.nv - 1);
                for (int i_strip = 1; i_strip <= 3; ++i_strip) {
                    const double delta_u = u0 - (i_strip + 0.5) * kPitchMm;
                    if (!(std::abs(delta_u) < table_spec.du_half))
                        continue;
                    const double u = std::abs(delta_u) / 0.40;
                    const double fraction = table_spec.type == 0 ? 1. - u
                        : (u < 0.5 ? 0.75 - u * u : 0.5 * (1.5 - u) * (1.5 - u));
                    const int iu = std::clamp(
                        static_cast<int>(std::floor((delta_u + table_spec.du_half) /
                                                    (2. * table_spec.du_half) * table_spec.nu)),
                        0, table_spec.nu - 1);
                    CellAccumulator& cell_acc = tables[i_table].cells[iu][iv];
                    cell_acc.sample_count[layer] += 1;
                    cell_acc.weight_denominator[layer] += fraction * ne;
                    for (int i_sample = 0; i_sample < kSamples; ++i_sample)
                        cell_acc.numerator[i_sample][layer] += p_wave[i_strip][i_sample];
                }
            }
        }
    }
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建单电子单读出条响应文件：" << output_file << '\n';
        return;
    }
    auto* dir_data = file_out.mkdir("data");
    dir_data->cd();
    TNamed("response_status", "failed").Write();
    TNamed("prepared_file", prepared_file).Write();
    TNamed("definition", "训练集逐事例取物理条 s=1..3（中心 0.60/1.00/1.40 mm）分 2D 格："
           "linear_2p 仅 |Δu|<0.40、f=1-|Δu|/0.40、nu=8；bspline_3p 仅 |Δu|<0.60、"
           "u=|Δu|/0.40、f=(u<0.5)?(0.75-u²):0.5*(1.5-u)²、nu=12；X 正交 v=y0 分 5 格，"
           "Y 正交 v=x0 分 4 格；每格每层 A(j,l)=Σw_s(j)/Σ(f*ne)，Whiten(A,VwaveOLS) 得 M；"
           "中心全局条 s=2；任一层训练数<10 或 Whiten 失败整格回退 global A/M 并置 cell_sparse=1；"
           "cell_cond 取最终 27×5 A(j=1..27) 的 σmax/σmin。").Write();
    // 【定义】VwaveOLS 为 28×28 对角矩阵，仅 j=1..27 对角为 1、j=0 为 0。
    TMatrixD mat_vwave_ols(kSamples, kSamples);
    for (int i_sample = 1; i_sample < kSamples; ++i_sample)
        mat_vwave_ols(i_sample, i_sample) = 1.;
    TMatrixD arr_global_mat_a[2] = {TMatrixD(kSamples, kLayers), TMatrixD(kSamples, kLayers)};
    TMatrixD arr_global_mat_m[2] = {TMatrixD(kLayers, kSamples), TMatrixD(kLayers, kSamples)};
    double arr_global_cond[2]{};
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        const CellAccumulator& global_acc = arr_global_accumulator[i_dir];
        fill_a(arr_global_mat_a[i_dir], global_acc.numerator, global_acc.weight_denominator);
        arr_global_cond[i_dir] = active_condition(arr_global_mat_a[i_dir]);
        try {
            arr_global_mat_m[i_dir] = SimAnalysis::Whiten(arr_global_mat_a[i_dir], mat_vwave_ols).M;
        } catch (const std::exception& error) {
            std::cerr << "全局中心条响应 Whiten 失败（direction=" << i_dir << "）：" << error.what() << '\n';
            return;
        }
        auto* dir_global = dir_data->mkdir(i_dir == 0 ? "global_ols_X" : "global_ols_Y");
        dir_global->cd();
        arr_global_mat_a[i_dir].Write("A");
        arr_global_mat_m[i_dir].Write("M");
        TParameter<double>("condition", arr_global_cond[i_dir]).Write();
    }
    for (int i_table = 0; i_table < 4; ++i_table) {
        const TableSpec& table_spec = specs[i_table];
        const int n_cells = table_spec.nu * table_spec.nv;
        auto* dir_table = dir_data->mkdir(table_spec.name);
        dir_table->cd();
        TVectorD vec_du_edges(table_spec.nu + 1), vec_v_edges(table_spec.nv + 1);
        for (int iu = 0; iu <= table_spec.nu; ++iu)
            vec_du_edges(iu) = -table_spec.du_half + 2. * table_spec.du_half * iu / table_spec.nu;
        for (int iv = 0; iv <= table_spec.nv; ++iv)
            vec_v_edges(iv) = table_spec.v_min +
                (table_spec.v_max - table_spec.v_min) * iv / table_spec.nv;
        vec_du_edges.Write("du_edges");
        vec_v_edges.Write("v_edges");
        TMatrixD mat_cell_count(n_cells, kLayers);
        TVectorD vec_cell_sparse(n_cells), vec_cell_cond(n_cells);
        int sparse_count = 0;
        for (int iv = 0; iv < table_spec.nv; ++iv) {
            for (int iu = 0; iu < table_spec.nu; ++iu) {
                const int i_cell = iv * table_spec.nu + iu;
                const CellAccumulator& cell_acc = tables[i_table].cells[iu][iv];
                bool is_sparse = false;
                for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                    mat_cell_count(i_cell, i_layer) = static_cast<double>(cell_acc.sample_count[i_layer]);
                    is_sparse = is_sparse || cell_acc.sample_count[i_layer] < min_cell_layer_train;
                }
                TMatrixD mat_final_a(kSamples, kLayers), mat_final_m(kLayers, kSamples);
                double cell_cond = 0.;
                if (!is_sparse) {
                    fill_a(mat_final_a, cell_acc.numerator, cell_acc.weight_denominator);
                    cell_cond = active_condition(mat_final_a);
                    try {
                        mat_final_m = SimAnalysis::Whiten(mat_final_a, mat_vwave_ols).M;
                    } catch (const std::exception&) {
                        is_sparse = true;
                    }
                }
                if (is_sparse) {
                    ++sparse_count;
                    mat_final_a = arr_global_mat_a[table_spec.direction];
                    mat_final_m = arr_global_mat_m[table_spec.direction];
                    cell_cond = arr_global_cond[table_spec.direction];
                }
                vec_cell_sparse(i_cell) = is_sparse ? 1. : 0.;
                vec_cell_cond(i_cell) = cell_cond;
                dir_table->mkdir(TString::Format("cell_%d_%d", iu, iv))->cd();
                mat_final_a.Write("A");
                mat_final_m.Write("M");
            }
        }
        dir_table->cd();
        mat_cell_count.Write("cell_count");
        vec_cell_sparse.Write("cell_sparse");
        vec_cell_cond.Write("cell_cond");
        TParameter<int>("sparse_count", sparse_count).Write();
    }
    dir_data->cd();
    TParameter<Long64_t>("training_count", training_count).Write();
    if (file_out.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存单电子单读出条响应文件：" << output_file << '\n';
        return;
    }
    TNamed("response_status", "success").Write("", TObject::kOverwrite);
}
