#include "../../../../../../../pubilc/MatrixUtils.h"

#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <iostream>

// 读取已保存的逐条协方差 PCA 和同批训练均值，比较 PC、训练平均波形和时间导数。
void garfield_strip_pca_shape_AIinit(const char* pca_file, const char* output_file) {
    TFile file_pca(pca_file, "READ");
    const auto* named_cal_path = file_pca.Get<TNamed>("data/calibration_file");
    if (file_pca.IsZombie() || !named_cal_path)
        return;
    TFile file_cal(named_cal_path->GetTitle(), "READ");
    if (file_cal.IsZombie())
        return;
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建逐条 PCA 形状结果：" << output_file << '\n';
        return;
    }
    auto* dir_data = file_out.mkdir("data");
    dir_data->cd();
    TNamed named_status("solve_status", "failed");
    named_status.Write();
    int i_chan = 0;
    int i_comp = 0;
    double fraction = 0.;
    double cosine_mean = 0.;
    double cosine_derivative = 0.;
    double pearson_mean = 0.;
    double pearson_derivative = 0.;
    double span_fraction = 0.;
    TTree t_statistics("shape_statistics", "训练PC与单条训练平均波形及时间导数的形状关系");
    t_statistics.Branch("channel", &i_chan);
    t_statistics.Branch("component", &i_comp);
    t_statistics.Branch("training_variance_fraction", &fraction);
    t_statistics.Branch("cosine_mean", &cosine_mean);
    t_statistics.Branch("cosine_derivative", &cosine_derivative);
    t_statistics.Branch("pearson_mean", &pearson_mean);
    t_statistics.Branch("pearson_derivative", &pearson_derivative);
    t_statistics.Branch("two_template_projection_fraction", &span_fraction);
    for (i_chan = 0; i_chan < 8; ++i_chan) {
        const TString channel_name = Form("channel%d", i_chan);
        const auto* mat_components = file_pca.Get<TMatrixD>(Form("data/%s/training_components", channel_name.Data()));
        const auto* vec_eigenvalues = file_pca.Get<TVectorD>(Form("data/%s/training_eigenvalues", channel_name.Data()));
        if (!mat_components || !vec_eigenvalues)
            return;
        // 【定义】vec_mean_shape来自本条通过筛选的训练事件平均sum(signal)/N，归一化前不除ne。
        const auto* vec_mean_train = file_cal.Get<TVectorD>(Form("data/channel%d/training_mean_waveform", i_chan));
        if (!vec_mean_train)
            return;
        const TVectorD& vec_full_mean = *vec_mean_train;
        TVectorD vec_mean_shape = vec_full_mean.GetSub(1, 27);
        TVectorD vec_derivative(27);
        for (int i_t = 1; i_t < 28; ++i_t) {
            // 内部中心差分；最后一点用二阶后向差分，单位为模拟幅度/ns。
            vec_derivative[i_t - 1] = i_t < 27 ? (vec_full_mean[i_t + 1] - vec_full_mean[i_t - 1]) / 50.
                                               : (3. * vec_full_mean[27] - 4. * vec_full_mean[26] + vec_full_mean[25]) / 50.;
        }
        if (!(vec_mean_shape.Norm2Sqr() > 0.) || !(vec_derivative.Norm2Sqr() > 0.)) {
            std::cerr << "参考波形或导数为零：" << channel_name << '\n';
            return;
        }
        vec_mean_shape *= 1. / std::sqrt(vec_mean_shape.Norm2Sqr());
        vec_derivative *= 1. / std::sqrt(vec_derivative.Norm2Sqr());
        // 【定义】mat_templates为27×2，两列分别为单位范数平均形状与导数；二者不强制正交。
        TMatrixD mat_templates(27, 2);
        TMatrixDColumn(mat_templates, 0) = vec_mean_shape;
        TMatrixDColumn(mat_templates, 1) = vec_derivative;
        TDecompSVD svd_solver(mat_templates);
        if (!svd_solver.Decompose())
            return;
        auto* dir_chan = dir_data->mkdir(channel_name.Data());
        dir_chan->cd();
        vec_mean_shape.Write("unit_mean_shape");
        vec_derivative.Write("unit_derivative_shape");
        vec_full_mean.Write("training_mean_waveform");
        file_pca.Get<TParameter<Long64_t>>(Form("data/%s/training_count", channel_name.Data()))->Write("training_count");
        file_pca.Get<TParameter<Long64_t>>(Form("data/%s/validation_count", channel_name.Data()))->Write("validation_count");
        TMatrixD mat_fitted_components(27, 27);
        // ===== 2. 比较全部训练PC方向；不去均值余弦保留物理波形基线 =====
        for (i_comp = 1; i_comp <= 27; ++i_comp) {
            TVectorD direction(TMatrixDColumn_const(*mat_components, i_comp - 1));
            cosine_mean = direction * vec_mean_shape;
            cosine_derivative = direction * vec_derivative;
            TVectorD vec_centered(direction);
            vec_centered -= direction.Sum() / 27.;
            TVectorD vec_centered_mean(vec_mean_shape);
            vec_centered_mean -= vec_mean_shape.Sum() / 27.;
            TVectorD vec_centered_deriv(vec_derivative);
            vec_centered_deriv -= vec_derivative.Sum() / 27.;
            pearson_mean = (vec_centered * vec_centered_mean) / std::sqrt(vec_centered.Norm2Sqr() * vec_centered_mean.Norm2Sqr());
            pearson_derivative = (vec_centered * vec_centered_deriv) / std::sqrt(vec_centered.Norm2Sqr() * vec_centered_deriv.Norm2Sqr());
            Bool_t is_solved = false;
            const TVectorD vec_coeff = svd_solver.Solve(direction, is_solved);
            if (!is_solved)
                return;
            const TVectorD vec_fitted = mat_templates * vec_coeff;
            TMatrixDColumn(mat_fitted_components, i_comp - 1) = vec_fitted;
            span_fraction = vec_fitted.Norm2Sqr() / direction.Norm2Sqr();
            fraction = (*vec_eigenvalues)[i_comp - 1] / vec_eigenvalues->Sum();
            t_statistics.Fill();
        }
        mat_fitted_components.Write("two_template_fitted_components");
        // ===== 3. 对训练和独立验证协方差，计算固定二维形状空间保留的方差 =====
        // P为27×27正交投影：逐个单位PC投影得到各列，不把两模板的单独贡献直接相加。
        const TMatrixD mat_transpose(TMatrixD::kTransposed, *mat_components);
        const TMatrixD mat_p = mat_fitted_components * mat_transpose;
        for (int i_kind = 0; i_kind < 2; ++i_kind) {
            const char* kind = i_kind == 0 ? "training" : "validation";
            const auto* mat_covariance = file_pca.Get<TMatrixD>(Form("data/%s/Vwave_%s_before", channel_name.Data(), kind));
            if (!mat_covariance)
                return;
            const TMatrixD mat_projected = mat_p * (*mat_covariance);
            double total_variance = 0.;
            double kept_variance = 0.;
            for (int i_t = 0; i_t < 27; ++i_t) {
                total_variance += (*mat_covariance)(i_t, i_t);
                kept_variance += mat_projected(i_t, i_t);
            }
            TParameter<double>(Form("%s_two_template_variance_fraction", kind), kept_variance / total_variance).Write();
        }
    }
    dir_data->cd();
    t_statistics.Write();
    TNamed("pca_file", pca_file).Write();
    TNamed("calibration_file", file_cal.GetName()).Write();
    TNamed("definition", "平均波形和时间导数先各自归为单位范数，再与训练 PC 做余弦对照。"
                         "导数用中心差分及末点二阶后向差分。二维空间方差比例为 tr(PV)/tr(V)。").Write();
    named_status.SetTitle("success");
    named_status.Write("", TObject::kOverwrite);
}
