// SVD（奇异值分解）：A = U * Sigma * V^T。保留 SVG.C 文件名。
// 在项目根目录运行：root -l -b -q 'analysis/statistics/SVG.C()'
#include <TDecompSVD.h>
#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TMatrixD.h>
#include <TParameter.h>
#include <TH2D.h>
#include <TSystem.h>
#include <TText.h>
#include <TList.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TVectorD.h>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <algorithm>

// 横轴为列号，纵轴为行号；把数值文字一起保存到直方图中。
void save_matrix_histogram(const TMatrixD& mat_a, const char* name,
                           TDirectory& dir_out) {
    const int n_rows = mat_a.GetNrows(), n_cols = mat_a.GetNcols();
    const TString h_name = TString::Format("h_%s", name);
    TH2D h2_mat(h_name,
                TString::Format("%s: %s;Column index;Row index", dir_out.GetName(), name),
                n_cols, -0.5, n_cols - 0.5, n_rows, -0.5, n_rows - 0.5);
    h2_mat.SetDirectory(nullptr);
    h2_mat.SetStats(false);
    h2_mat.SetOption("COLZ"); // 在 TBrowser 中双击时也使用这个绘图选项。
    for (int i_row = 0; i_row < n_rows; ++i_row) {
        for (int i_col = 0; i_col < n_cols; ++i_col) {
            h2_mat.SetBinContent(i_col + 1, i_row + 1, mat_a(i_row, i_col));
            // 直接保存 TText，重新打开 ROOT 文件后不依赖 gStyle，零值也显示。
            auto* label = new TText(i_col, i_row, TString::Format("%.3g", mat_a(i_row, i_col)));
            label->SetTextAlign(22);
            label->SetTextFont(43); // 字号以像素表示。
            label->SetTextSize(n_rows > 30 ? 13 : 22);
            h2_mat.GetListOfFunctions()->Add(label);
        }
    }

    const TString c_name = TString::Format("%s_%s", dir_out.GetName(), name);
    // 140 行的矩阵使用较高画布，避免每个格子的数字重叠。
    TCanvas c_mat(c_name, c_name, 1000, std::max(700, n_rows * 20 + 160));
    c_mat.SetLeftMargin(0.10);
    c_mat.SetRightMargin(0.18);
    c_mat.SetBottomMargin(n_rows > 30 ? 0.04 : 0.10);
    c_mat.SetTopMargin(0.08);
    h2_mat.Draw();
    c_mat.Update();
    dir_out.WriteObject(&h2_mat, h_name);
    dir_out.WriteObject(&c_mat, TString::Format("canvas_%s", name));
}

// ROOT 的 TDecompSVD 要求行数 >= 列数。
// 保存薄 SVD：U 为 m×n，Sigma、V 为 n×n。
void save_svd(const TMatrixD& mat_a, TDirectory& dir_out) {
    const int n_rows = mat_a.GetNrows(), n_cols = mat_a.GetNcols();
    if (n_rows < n_cols || n_cols == 0) throw std::runtime_error("SVD requires rows >= columns > 0");

    TDecompSVD svd(mat_a);
    if (!svd.Decompose()) throw std::runtime_error("SVD decomposition failed");
    const TVectorD vec_singular = svd.GetSig();
    const TMatrixD mat_v = svd.GetV();
    TMatrixD mat_u(n_rows, n_cols), mat_sigma(n_cols, n_cols);
    for (int i_sv = 0; i_sv < n_cols; ++i_sv) {
        mat_sigma(i_sv, i_sv) = vec_singular(i_sv);
        for (int i_row = 0; i_row < n_rows; ++i_row) mat_u(i_row, i_sv) = svd.GetU()(i_row, i_sv);
    }

    const TMatrixD mat_vt(TMatrixD::kTransposed, mat_v);
    const TMatrixD mat_recon = mat_u * mat_sigma * mat_vt;
    double norm2 = 0., error2 = 0.;
    int rank = 0;
    // 数值秩的相对阈值：最大奇异值的 1e-12 倍。
    for (int i_sv = 0; i_sv < n_cols; ++i_sv)
        if (vec_singular(i_sv) > 1.e-12 * vec_singular(0)) ++rank;
    for (int i_row = 0; i_row < n_rows; ++i_row) {
        for (int i_col = 0; i_col < n_cols; ++i_col) {
            norm2 += mat_a(i_row, i_col) * mat_a(i_row, i_col);
            const double difference = mat_recon(i_row, i_col) - mat_a(i_row, i_col);
            error2 += difference * difference;
        }
    }
    const double relative_error = norm2 > 0. ? std::sqrt(error2 / norm2) : 0.;

    dir_out.WriteObject(&mat_a, "A");
    dir_out.WriteObject(&mat_u, "U");
    dir_out.WriteObject(&mat_sigma, "Sigma");
    dir_out.WriteObject(&mat_v, "V");
    dir_out.WriteObject(&vec_singular, "singular_values");
    dir_out.WriteObject(&mat_recon, "A_reconstructed");
    save_matrix_histogram(mat_a, "A", dir_out);
    save_matrix_histogram(mat_u, "U", dir_out);
    save_matrix_histogram(mat_sigma, "Sigma", dir_out);
    save_matrix_histogram(mat_v, "V", dir_out);
    save_matrix_histogram(mat_recon, "A_reconstructed", dir_out);
    TParameter<double> param_error("relative_error", relative_error);
    TParameter<int> param_rank("numerical_rank", rank);
    dir_out.WriteObject(&param_error, param_error.GetName());
    dir_out.WriteObject(&param_rank, param_rank.GetName());

    std::cout << dir_out.GetName() << ": " << n_rows << " x " << n_cols
              << ", rank = " << rank
              << ", relative reconstruction error = " << relative_error
              << "\nSingular values:";
    for (int i_sv = 0; i_sv < n_cols; ++i_sv) std::cout << " " << vec_singular(i_sv);
    std::cout << '\n';
}

void SVG(const char* input_file = "data/template/matrix_drift500_uniform_total_AIinit.root",
         const char* output_file = "result/sim/statistics/svd.root",
         int sample_step = 5) {
    if (sample_step <= 0) throw std::runtime_error("sampleStep must be positive");
    TFile file_in(input_file, "READ");
    if (file_in.IsZombie()) throw std::runtime_error("Cannot open input ROOT file");
    auto* t_in = file_in.Get<TTree>("matrix_tree");
    if (!t_in || t_in->GetEntries() == 0)
        throw std::runtime_error("Missing or empty matrix_tree");
    if (!t_in->GetBranch("sigx_conv") || !t_in->GetBranch("sigy_conv"))
        throw std::runtime_error("Missing sigx_conv or sigy_conv branch");

    TTreeReader reader(t_in);
    TTreeReaderValue<std::vector<double>> rv_x(reader, "sigx_conv");
    TTreeReaderValue<std::vector<double>> rv_y(reader, "sigy_conv");
    if (!reader.Next() || rv_x->empty() || rv_x->size() != rv_y->size())
        throw std::runtime_error("Invalid first waveform");

    const int n_original = static_cast<int>(rv_x->size());
    // 从第 0 点开始等间隔抽取：默认取 0、5、10、...，不做平均。
    const int n_samples = 1 + (n_original - 1) / sample_step;
    const int n_layers = static_cast<int>(t_in->GetEntries());
    TMatrixD mat_ax(n_samples, n_layers), mat_ay(n_samples, n_layers);
    int i_col = 0;
    do {
        if (rv_x->size() != static_cast<size_t>(n_original) || rv_y->size() != rv_x->size())
            throw std::runtime_error("Waveform lengths differ between entries");
        // 保留原始幅度和符号；列顺序对应 matrix_tree 的条目顺序。
        for (int i_sample = 0; i_sample < n_samples; ++i_sample) {
            const int source_index = i_sample * sample_step;
            if (!std::isfinite((*rv_x)[source_index]) || !std::isfinite((*rv_y)[source_index]))
                throw std::runtime_error("Waveform contains NaN or infinity");
            mat_ax(i_sample, i_col) = (*rv_x)[source_index];
            mat_ay(i_sample, i_col) = (*rv_y)[source_index];
        }
        ++i_col;
    } while (reader.Next());
    if (i_col != n_layers) throw std::runtime_error("Failed to read all waveforms");

    const TString out_dir = gSystem->DirName(output_file);
    if (gSystem->AccessPathName(out_dir) && gSystem->mkdir(out_dir, true) != 0)
        throw std::runtime_error("Cannot create output directory");
    // NEW 防止覆盖已有文件（包括输入文件）。重跑时可指定另一个输出路径。
    TFile file_out(output_file, "NEW");
    if (file_out.IsZombie()) throw std::runtime_error("Cannot create output file; choose a new path");
    TParameter<int> param_step("sample_step", sample_step);
    TVectorD vec_sample_indices(n_samples);
    for (int i_sample = 0; i_sample < n_samples; ++i_sample) vec_sample_indices(i_sample) = i_sample * sample_step;
    file_out.WriteObject(&param_step, param_step.GetName());
    file_out.WriteObject(&vec_sample_indices, "sample_indices");
    auto* dir_x = file_out.mkdir("X");
    auto* dir_y = file_out.mkdir("Y");
    if (!dir_x || !dir_y) throw std::runtime_error("Cannot create output directories");
    save_svd(mat_ax, *dir_x);
    save_svd(mat_ay, *dir_y);
    std::cout << "Saved SVD results to " << output_file << '\n';
}
