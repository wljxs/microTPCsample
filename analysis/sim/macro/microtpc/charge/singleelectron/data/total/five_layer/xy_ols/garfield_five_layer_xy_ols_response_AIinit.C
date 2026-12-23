#include "../../../../../../../../pubilc/MatrixUtils.h"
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
// 输入约定：prepared.root 的 data/training 为偶数训练事例，分支 event、layer(0..4)、ne(>0)、
// x0、y0、z0、te1、total_signal(28 点)与 total_signal_5ns(140 点)，以及 data/tier_lower、
// tier_upper、tier_center 五层 z 边界与中心（mm）；由 prepare 宏按上游约定生成，
// 本宏不重复逐事例校验。
void garfield_five_layer_xy_ols_response_AIinit(const char* prepared_file, const char* output_file) {
    constexpr int kSamples = 28;
    constexpr int kSamples5ns = 140;
    constexpr int kLayers = 5;
    constexpr int kNzSub = 10;
    constexpr int kZbinCols = kLayers * kNzSub;
    constexpr int kMinCellLayerTrain = 10;
    constexpr double kDt5ns = 5.0;
    constexpr double kXMin = 0.80;
    constexpr double kXWidth = 0.40;
    constexpr double kYMin = 0.80;
    constexpr double kYWidth = 0.40;
    // ===== 1. 读取预处理训练事例并创建输出 =====
    TFile prepared_input(prepared_file, "READ");
    auto* training_tree = prepared_input.Get<TTree>("data/training");
    const auto* vec_tier_lower_key = prepared_input.Get<TVectorD>("data/tier_lower");
    const auto* vec_tier_upper_key = prepared_input.Get<TVectorD>("data/tier_upper");
    const auto* vec_tier_center_key = prepared_input.Get<TVectorD>("data/tier_center");
    if (prepared_input.IsZombie() || !training_tree || !vec_tier_lower_key || !vec_tier_upper_key || !vec_tier_center_key ||
        vec_tier_lower_key->GetNoElements() != kLayers || vec_tier_upper_key->GetNoElements() != kLayers ||
        vec_tier_center_key->GetNoElements() != kLayers) {
        std::cerr << "无法读取预处理训练事例或层元数据：" << prepared_file << '\n';
        return;
    }
    TVectorD vec_tier_lower(kLayers);
    TVectorD vec_tier_upper(kLayers);
    TVectorD vec_tier_center(kLayers);
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        vec_tier_lower(i_layer) = (*vec_tier_lower_key)(i_layer);
        vec_tier_upper(i_layer) = (*vec_tier_upper_key)(i_layer);
        vec_tier_center(i_layer) = (*vec_tier_center_key)(i_layer);
    }
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建五层 xy OLS 响应文件：" << output_file << '\n';
        return;
    }
    auto* data_directory = output.mkdir("data");
    data_directory->cd();
    TNamed("response_status", "failed").Write();
    TNamed("prepared_file", prepared_file).Write();
    TNamed("definition",
           "训练集偶数事例拟合纯 OLS + A 矩阵。A(j,l) 为第 l 层 28 点总波形和除以 ne 和；"
           "M=pinv(A) 仅用 j=1..27，第 0 列恒 0。电离层完整读出条周期 "
           "x0∈[0.80,1.20]、y0∈[0.80,1.20] mm 内均匀分格：cell_grid 为 4×5；"
           "ix=clamp(int((x0-0.80)/0.40*nx),0,nx-1)，"
           "iy=clamp(int((y0-0.80)/0.40*ny),0,ny-1)。格内任一层训练数 <10 为稀疏并整格"
           "回退全局 A/M 且 g_cell=1；增益对照 A_gain = g_cell * A_global、"
           "M_gain = M_global / g_cell；cell_<ix>_<iy>/{A,M} 保存完整分区拟合矩阵。"
           "另按每层训练集线性回归 te1 = a + dt_dz*z0 得 dt_dz(l)；"
           "5ns 自然三次样条对齐响应：对每个训练单电子 140 点波形在等距格点建立自然三次样条"
           "（M0=M139=0，三对角 Thomas 求解），按 Δt_align=(tier_center[l]-z0)*dt_dz(l) 在 "
           "s=m-Δt_align/5.0（越界取 0）插值对齐到层中点，逐层平均写出 "
           "global_zmid5ns_cubic/{A5ns(140x5),dt_dz,tier_lower,tier_upper,tier_center,dt_5ns} "
           "与 cell_grid_zmid5ns_cubic 每格 A5ns（稀疏回退全局）；另有 10 子 z 桶零插值模板："
           "按 z0 每层均分 nz_sub=10 桶，原样累加 28 点 total_signal 与 ne，写出 "
           "global_zbin/{A_zbin(28x50),nz_sub,tier_lower,tier_upper} 与 cell_grid_zbin/"
           "{cell_zbin_count(20x50),cell_zbin_sparse(20x50),每格 A_zbin(28x50)}，"
           "空桶回退全局对应列。").Write();
    // 【定义】mat_vwave_ols 为 28×28 对角矩阵，仅 j=1..27 对角为 1、j=0 为 0，
    // 供 Whiten 求 27 点等权 OLS。
    TMatrixD mat_vwave_ols(kSamples, kSamples);
    for (int i_t = 1; i_t < kSamples; ++i_t)
        mat_vwave_ols(i_t, i_t) = 1.;
    mat_vwave_ols.Write("VwaveOLS");
    int layer = -1;
    int ne = 0;
    double x0 = 0.;
    double y0 = 0.;
    double z0 = 0.;
    double te1 = 0.;
    TVectorD* total_signal_ptr = nullptr;
    TVectorD* total_signal_5ns_ptr = nullptr;
    training_tree->SetBranchAddress("layer", &layer);
    training_tree->SetBranchAddress("ne", &ne);
    training_tree->SetBranchAddress("x0", &x0);
    training_tree->SetBranchAddress("y0", &y0);
    training_tree->SetBranchAddress("z0", &z0);
    training_tree->SetBranchAddress("te1", &te1);
    training_tree->SetBranchAddress("total_signal", &total_signal_ptr);
    training_tree->SetBranchAddress("total_signal_5ns", &total_signal_5ns_ptr);
    // ===== 2. 累加全局逐层训练波形和、ne 和与 (z0, te1) 回归统计量 =====
    // 【定义】mat_sum_wave 为 28×5，mat_sum_wave(j,l)=Σ_train total_signal[j]；vec_sum_ne(l)=Σ_train ne。
    // 【定义】vec_reg_count/vec_sum_z/vec_sum_t/vec_sum_zz/vec_sum_zt 为逐层 (z0, te1) 线性回归的计数与一/二阶矩。
    TMatrixD mat_sum_wave(kSamples, kLayers);
    TVectorD vec_sum_ne(kLayers);
    TVectorD vec_reg_count(kLayers);
    TVectorD vec_sum_z(kLayers);
    TVectorD vec_sum_t(kLayers);
    TVectorD vec_sum_zz(kLayers);
    TVectorD vec_sum_zt(kLayers);
    for (Long64_t i_evt = 0; i_evt < training_tree->GetEntries(); ++i_evt) {
        training_tree->GetEntry(i_evt);
        vec_sum_ne(layer) += ne;
        for (int i_t = 0; i_t < kSamples; ++i_t)
            mat_sum_wave(i_t, layer) += (*total_signal_ptr)(i_t);
        vec_reg_count(layer) += 1.;
        vec_sum_z(layer) += z0;
        vec_sum_t(layer) += te1;
        vec_sum_zz(layer) += z0 * z0;
        vec_sum_zt(layer) += z0 * te1;
    }
    TVectorD vec_dt_dz(kLayers);
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        const double count = vec_reg_count(i_layer);
        const double var_z = count > 0. ? vec_sum_zz(i_layer) - vec_sum_z(i_layer) * vec_sum_z(i_layer) / count : 0.;
        const double cov_zt =
            count > 0. ? vec_sum_zt(i_layer) - vec_sum_z(i_layer) * vec_sum_t(i_layer) / count : 0.;
        vec_dt_dz(i_layer) = count > 1. && var_z > 0. ? cov_zt / var_z : 0.;
    }
    std::cout << "dt_dz(ns/mm):";
    for (int i_layer = 0; i_layer < kLayers; ++i_layer)
        std::cout << " L" << i_layer << '=' << vec_dt_dz(i_layer);
    std::cout << '\n';
    // ===== 3. 求全局 A 与 OLS 权重 M =====
    // 【定义】A_global 为 28×5，行是采样时刻 j（25 ns 步长），列是发射层；单位电子响应。
    TMatrixD mat_a_global(kSamples, kLayers);
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        for (int i_t = 0; i_t < kSamples; ++i_t)
            mat_a_global(i_t, i_layer) = mat_sum_wave(i_t, i_layer) / vec_sum_ne(i_layer);
    }
    const auto global_ols_model = SimAnalysis::Whiten(mat_a_global, mat_vwave_ols);
    // 【定义】M_global 为 5×28，对 j=1..27 的 27 点子矩阵求 OLS 权重，第 0 列恒为 0。
    const TMatrixD& mat_m_global = global_ols_model.M;
    auto* global_data = data_directory->mkdir("global_ols");
    global_data->cd();
    mat_a_global.Write("A");
    mat_m_global.Write("M");
    TParameter<Long64_t>("training_count", training_tree->GetEntries()).Write();
    data_directory->cd();
    // ===== 4. 累加完整读出条周期 4×5 均匀分格样本、波形与标量增益 =====
    constexpr int kCellsX = 4;
    constexpr int kCellsY = 5;
    constexpr int kCells = kCellsX * kCellsY;
    TVectorD vec_x_edges(kCellsX + 1);
    TVectorD vec_y_edges(kCellsY + 1);
    for (int i_edge = 0; i_edge <= kCellsX; ++i_edge)
        vec_x_edges(i_edge) = kXMin + kXWidth * i_edge / kCellsX;
    for (int i_edge = 0; i_edge <= kCellsY; ++i_edge)
        vec_y_edges(i_edge) = kYMin + kYWidth * i_edge / kCellsY;
    // 【定义】mat_cell_layer_count(cell_index,l) 为格内该层训练数，vec_cell_gain_numerator/vec_cell_gain_denominator 为 g_cell
    // 分子/分母；vec_cell_sum_wave[cell_index] 与 vec_cell_sum_ne(cell_index,l) 为格内波形和与 ne 和；cell_index=iy*kCellsX+ix。
    TMatrixD mat_cell_layer_count(kCells, kLayers);
    TVectorD vec_cell_gain_numerator(kCells);
    TVectorD vec_cell_gain_denominator(kCells);
    std::vector<TMatrixD> vec_cell_sum_wave(kCells, TMatrixD(kSamples, kLayers));
    std::vector<TMatrixD> vec_cell_sum_wave_5ns(kCells, TMatrixD(kSamples5ns, kLayers));
    TMatrixD mat_sum_wave_5ns(kSamples5ns, kLayers);
    TVectorD vec_cell_sum_ne(kCells * kLayers);
    // 【定义】vec_spline_second 为 140 点等距自然三次样条二阶导 M（h=1，M0=M139=0）；
    // mat_sum_wave_zbin/vec_sum_ne_zbin 与 vec_cell_sum_wave_zbin/vec_cell_sum_ne_zbin/mat_cell_zbin_count 为 10 子 z 桶统计，
    // 列号 i_column=layer*kNzSub+iz，iz=clamp(floor((z0-tier_lower[l])/(tier_upper[l]-tier_lower[l])*kNzSub),0,9)。
    std::vector<double> vec_spline_diag(kSamples5ns - 2);
    std::vector<double> vec_spline_rhs(kSamples5ns - 2);
    std::vector<double> vec_spline_second(kSamples5ns);
    TMatrixD mat_sum_wave_zbin(kSamples, kZbinCols);
    TVectorD vec_sum_ne_zbin(kZbinCols);
    std::vector<TMatrixD> vec_cell_sum_wave_zbin(kCells, TMatrixD(kSamples, kZbinCols));
    TVectorD vec_cell_sum_ne_zbin(kCells * kZbinCols);
    TMatrixD mat_cell_zbin_count(kCells, kZbinCols);
    TMatrixD mat_cell_zbin_sparse(kCells, kZbinCols);
    for (Long64_t i_evt = 0; i_evt < training_tree->GetEntries(); ++i_evt) {
        training_tree->GetEntry(i_evt);
        const int ix = std::clamp(static_cast<int>((x0 - kXMin) / kXWidth * kCellsX), 0, kCellsX - 1);
        const int iy = std::clamp(static_cast<int>((y0 - kYMin) / kYWidth * kCellsY), 0, kCellsY - 1);
        const int cell_index = iy * kCellsX + ix;
        mat_cell_layer_count(cell_index, layer) += 1.;
        vec_cell_sum_ne(cell_index * kLayers + layer) += ne;
        for (int i_t = 0; i_t < kSamples; ++i_t)
            vec_cell_sum_wave[cell_index](i_t, layer) += (*total_signal_ptr)(i_t);
        double dot_value = 0.;
        double norm_value = 0.;
        for (int i_t = 1; i_t < kSamples; ++i_t) {
            dot_value += (*total_signal_ptr)(i_t) * mat_a_global(i_t, layer);
            norm_value += mat_a_global(i_t, layer) * mat_a_global(i_t, layer);
        }
        vec_cell_gain_numerator(cell_index) += ne * dot_value;
        vec_cell_gain_denominator(cell_index) += double(ne) * ne * norm_value;
        const double z_low = vec_tier_lower(layer);
        const double z_high = vec_tier_upper(layer);
        const int i_z = std::clamp(
            static_cast<int>(std::floor((z0 - z_low) / (z_high - z_low) * kNzSub)), 0, kNzSub - 1);
        const int zbin_column = layer * kNzSub + i_z;
        for (int i_t = 0; i_t < kSamples; ++i_t) {
            mat_sum_wave_zbin(i_t, zbin_column) += (*total_signal_ptr)(i_t);
            vec_cell_sum_wave_zbin[cell_index](i_t, zbin_column) += (*total_signal_ptr)(i_t);
        }
        vec_sum_ne_zbin(zbin_column) += ne;
        vec_cell_sum_ne_zbin(cell_index * kZbinCols + zbin_column) += ne;
        mat_cell_zbin_count(cell_index, zbin_column) += 1.;
        vec_spline_second[0] = 0.;
        vec_spline_second[kSamples5ns - 1] = 0.;
        for (int i_knot = 0; i_knot < kSamples5ns - 2; ++i_knot) {
            const int knot_index = i_knot + 1;
            vec_spline_diag[i_knot] = 4.;
            vec_spline_rhs[i_knot] = 6. * ((*total_signal_5ns_ptr)(knot_index - 1) - 2. * (*total_signal_5ns_ptr)(knot_index) +
                                 (*total_signal_5ns_ptr)(knot_index + 1));
        }
        for (int i_knot = 1; i_knot < kSamples5ns - 2; ++i_knot) {
            const double factor = 1. / vec_spline_diag[i_knot - 1];
            vec_spline_diag[i_knot] -= factor;
            vec_spline_rhs[i_knot] -= factor * vec_spline_rhs[i_knot - 1];
        }
        vec_spline_second[kSamples5ns - 2] = vec_spline_rhs[kSamples5ns - 3] / vec_spline_diag[kSamples5ns - 3];
        for (int i_knot = kSamples5ns - 4; i_knot >= 0; --i_knot)
            vec_spline_second[i_knot + 1] = (vec_spline_rhs[i_knot] - vec_spline_second[i_knot + 2]) / vec_spline_diag[i_knot];
        const double delta_t = (vec_tier_center(layer) - z0) * vec_dt_dz(layer);
        for (int i_t = 0; i_t < kSamples5ns; ++i_t) {
            const double source_index = i_t - delta_t / kDt5ns;
            double sample_value = 0.;
            if (source_index >= 0. && source_index <= kSamples5ns - 1) {
                const int lower_index = static_cast<int>(source_index);
                if (lower_index >= kSamples5ns - 1) {
                    sample_value = (*total_signal_5ns_ptr)(kSamples5ns - 1);
                } else {
                    const double fraction = source_index - lower_index;
                    const double remaining = 1. - fraction;
                    const double m_lower = vec_spline_second[lower_index];
                    const double m_upper = vec_spline_second[lower_index + 1];
                    sample_value = m_lower * remaining * remaining * remaining / 6. +
                                   m_upper * fraction * fraction * fraction / 6. +
                                   ((*total_signal_5ns_ptr)(lower_index) - m_lower / 6.) * remaining +
                                   ((*total_signal_5ns_ptr)(lower_index + 1) - m_upper / 6.) * fraction;
                }
            }
            mat_sum_wave_5ns(i_t, layer) += sample_value;
            vec_cell_sum_wave_5ns[cell_index](i_t, layer) += sample_value;
        }
    }
    TMatrixD mat_a_global_5ns(kSamples5ns, kLayers);
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        for (int i_t = 0; i_t < kSamples5ns; ++i_t)
            mat_a_global_5ns(i_t, i_layer) = mat_sum_wave_5ns(i_t, i_layer) / vec_sum_ne(i_layer);
    }
    TMatrixD mat_a_global_zbin(kSamples, kZbinCols);
    for (int i_column = 0; i_column < kZbinCols; ++i_column) {
        for (int i_t = 0; i_t < kSamples; ++i_t)
            mat_a_global_zbin(i_t, i_column) = vec_sum_ne_zbin(i_column) > 0.
                ? mat_sum_wave_zbin(i_t, i_column) / vec_sum_ne_zbin(i_column) : 0.;
    }
    auto* zmid_data = data_directory->mkdir("global_zmid5ns_cubic");
    zmid_data->cd();
    mat_a_global_5ns.Write("A5ns");
    vec_dt_dz.Write("dt_dz");
    vec_tier_lower.Write("tier_lower");
    vec_tier_upper.Write("tier_upper");
    vec_tier_center.Write("tier_center");
    TParameter<double>("dt_5ns", kDt5ns).Write();
    data_directory->cd();
    auto* zmid_grid_data = data_directory->mkdir("cell_grid_zmid5ns_cubic");
    auto* zbin_data = data_directory->mkdir("global_zbin");
    zbin_data->cd();
    mat_a_global_zbin.Write("A_zbin");
    TParameter<int>("nz_sub", kNzSub).Write();
    vec_tier_lower.Write("tier_lower");
    vec_tier_upper.Write("tier_upper");
    data_directory->cd();
    auto* zbin_grid_data = data_directory->mkdir("cell_grid_zbin");
    TVectorD vec_cell_sparse(kCells);
    TVectorD vec_cell_gain(kCells);
    auto* grid_data = data_directory->mkdir("cell_grid");
    grid_data->cd();
    TParameter<int>("nx", kCellsX).Write("nx");
    TParameter<int>("ny", kCellsY).Write("ny");
    for (int iy = 0; iy < kCellsY; ++iy) {
        for (int ix = 0; ix < kCellsX; ++ix) {
            const int cell_index = iy * kCellsX + ix;
            bool is_sparse = false;
            for (int i_layer = 0; i_layer < kLayers; ++i_layer)
                is_sparse = is_sparse || mat_cell_layer_count(cell_index, i_layer) < kMinCellLayerTrain;
            vec_cell_sparse(cell_index) = is_sparse ? 1. : 0.;
            auto* cell_data = grid_data->mkdir(TString::Format("cell_%d_%d", ix, iy));
            cell_data->cd();
            // 【定义】cell_%d_%d/{A,M} 保存该格 28×5 单位电子响应与 5×28 分区拟合 OLS 权重；
            // 稀疏格整格回退全局 A_global/M_global 且 g_cell=1。
            if (is_sparse) {
                vec_cell_gain(cell_index) = 1.;
                mat_a_global.Write("A");
                mat_m_global.Write("M");
            } else {
                vec_cell_gain(cell_index) = vec_cell_gain_numerator(cell_index) / vec_cell_gain_denominator(cell_index);
                TMatrixD mat_cell_a(kSamples, kLayers);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                    for (int i_t = 0; i_t < kSamples; ++i_t)
                        mat_cell_a(i_t, i_layer) =
                            vec_cell_sum_wave[cell_index](i_t, i_layer) / vec_cell_sum_ne(cell_index * kLayers + i_layer);
                }
                mat_cell_a.Write("A");
                SimAnalysis::Whiten(mat_cell_a, mat_vwave_ols).M.Write("M");
            }
            auto* zmid_cell_data = zmid_grid_data->mkdir(TString::Format("cell_%d_%d", ix, iy));
            zmid_cell_data->cd();
            if (is_sparse) {
                mat_a_global_5ns.Write("A5ns");
            } else {
                TMatrixD mat_cell_a_5ns(kSamples5ns, kLayers);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                    for (int i_t = 0; i_t < kSamples5ns; ++i_t)
                        mat_cell_a_5ns(i_t, i_layer) =
                            vec_cell_sum_wave_5ns[cell_index](i_t, i_layer) /
                            vec_cell_sum_ne(cell_index * kLayers + i_layer);
                }
                mat_cell_a_5ns.Write("A5ns");
            }
            auto* zbin_cell_data = zbin_grid_data->mkdir(TString::Format("cell_%d_%d", ix, iy));
            zbin_cell_data->cd();
            TMatrixD mat_cell_a_zbin(kSamples, kZbinCols);
            for (int i_column = 0; i_column < kZbinCols; ++i_column) {
                const bool is_empty = mat_cell_zbin_count(cell_index, i_column) == 0.;
                mat_cell_zbin_sparse(cell_index, i_column) = is_empty ? 1. : 0.;
                const double ne_sum = vec_cell_sum_ne_zbin(cell_index * kZbinCols + i_column);
                for (int i_t = 0; i_t < kSamples; ++i_t)
                    mat_cell_a_zbin(i_t, i_column) = is_empty || ne_sum <= 0.
                        ? mat_a_global_zbin(i_t, i_column)
                        : vec_cell_sum_wave_zbin[cell_index](i_t, i_column) / ne_sum;
            }
            mat_cell_a_zbin.Write("A_zbin");
            grid_data->cd();
        }
    }
    grid_data->cd();
    vec_x_edges.Write("x_edges");
    vec_y_edges.Write("y_edges");
    mat_cell_layer_count.Write("cell_layer_count");
    vec_cell_sparse.Write("cell_sparse");
    vec_cell_gain.Write("cell_gain");
    zbin_grid_data->cd();
    mat_cell_zbin_count.Write("cell_zbin_count");
    mat_cell_zbin_sparse.Write("cell_zbin_sparse");
    data_directory->cd();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存五层 xy OLS 响应文件：" << output_file << '\n';
        return;
    }
    data_directory->cd();
    TNamed("response_status", "success").Write("", TObject::kOverwrite);
}
