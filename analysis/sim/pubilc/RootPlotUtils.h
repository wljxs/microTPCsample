#ifndef MICROTPC_SIM_ROOT_PLOT_UTILS_H
#define MICROTPC_SIM_ROOT_PLOT_UTILS_H

#include "MatrixUtils.h"

#include <TCanvas.h>
#include <TH2D.h>
#include <TPad.h>
#include <TStyle.h>

namespace SimAnalysis {
// 横轴对应列，纵轴对应行；bin(j+1,i+1)=matrix(i,j)。
// 直方图脱离当前 ROOT 文件目录，由调用者管理生命周期。
// 要求：矩阵非空且所有元素有限。
inline TH2D MatrixHistogram(const TMatrixD& mat_matrix, const char* name,
                            const char* title = "Matrix;Column;Row") {
    // ROOT 直接从矩阵填充 bin，随后只设置显示样式。
    TH2D h2_mat(mat_matrix);
    h2_mat.SetNameTitle(name, title);
    h2_mat.GetXaxis()->SetLimits(-.5, mat_matrix.GetNcols() - .5);
    h2_mat.GetYaxis()->SetLimits(-.5, mat_matrix.GetNrows() - .5);
    h2_mat.SetDirectory(nullptr);
    h2_mat.SetStats(false);
    h2_mat.SetMarkerSize(.9);
    return h2_mat;
}

// DrawCopy 让 pad 保留副本，局部直方图销毁后画布仍可显示。
// 数值格式设置在 ROOT 全局样式中，保证画布重绘时保持格式。
// 要求：矩阵满足 MatrixHistogram 约定，name/title/number_format 为有效字符串。
inline TH2D* DrawMatrix(const TMatrixD& mat_matrix, const char* name, const char* title,
                        const char* number_format = ".3g", bool is_correlation = false) {
    if (!gPad)
        new TCanvas();
    TH2D h2_mat = MatrixHistogram(mat_matrix, name, title);
    if (is_correlation) {
        h2_mat.SetMinimum(-1.);
        h2_mat.SetMaximum(1.);
    }
    gStyle->SetPaintTextFormat(number_format);
    gPad->SetRightMargin(.16);
    auto* h2_drawn = static_cast<TH2D*>(h2_mat.DrawCopy("COLZ TEXT"));
    gPad->Modified();
    gPad->Update();
    return h2_drawn; // 返回对象归 pad 所有，不单独删除。
}

} // namespace SimAnalysis
#endif
