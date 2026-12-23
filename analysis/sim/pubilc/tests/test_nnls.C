#include "../MatrixUtils.h"
#include <TRandom3.h>
#include <TSystem.h>
#include <sys/stat.h>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace nnls_checks {
inline void require(bool is_ok) {
    if (!is_ok)
        throw std::runtime_error("NNLS validation failed");
}
inline void check_kkt(const TMatrixD& mat_a, const TVectorD& vec_b) {
    auto fit = SimAnalysis::SolveNNLSLawHanson(vec_b, mat_a);
    TVectorD vec_residual = vec_b - mat_a * fit.first;
    TVectorD vec_w = TMatrixD(TMatrixD::kTransposed, mat_a) * vec_residual;
    double scale = 1. + std::sqrt(vec_b.Norm2Sqr()) * std::sqrt(mat_a.E2Norm());
    for (int i_col = 0; i_col < mat_a.GetNcols(); ++i_col) {
        require(fit.first(i_col) >= 0.);
        require(vec_w(i_col) <= 1.e-9 * scale);
        if (fit.first(i_col) > 1.e-9)
            require(std::abs(vec_w(i_col)) < 1.e-9 * scale);
    }
    require(std::abs(fit.second - std::sqrt(vec_residual.Norm2Sqr())) < 1.e-12 * scale);
}
} // namespace nnls_checks

void test_nnls(const char* matrix_file = "data/template/matrix_drift500_uniform_total_AIinit.root") {
    using namespace nnls_checks;
    TMatrixD mat_a(2, 2);
    mat_a(0, 0) = 1.;
    mat_a(0, 1) = 1.;
    mat_a(1, 1) = 1.;
    TVectorD vec_b(2);
    vec_b(1) = 1.;
    auto result = SimAnalysis::SolveNNLSLawHanson(vec_b, mat_a);
    require(result.first(0) == 0. && std::abs(result.first(1) - .5) < 1.e-12);
    auto vector_result = SimAnalysis::SolveNNLSLawHanson(std::vector<double>{0., 1.}, mat_a);
    require(std::abs(vector_result.first[1] - .5) < 1.e-12);
    vec_b.Zero();
    check_kkt(mat_a, vec_b);
    vec_b(0) = -1.;
    vec_b(1) = -1.;
    check_kkt(mat_a, vec_b);
    TRandom3 random(20261019);
    for (int i_trial = 0; i_trial < 200; ++i_trial) {
        TMatrixD mat_response(12, 5);
        TVectorD vec_samples(12);
        for (int i_row = 0; i_row < 12; ++i_row) {
            vec_samples(i_row) = random.Gaus();
            for (int i_col = 0; i_col < 5; ++i_col)
                mat_response(i_row, i_col) = random.Gaus();
        }
        check_kkt(mat_response, vec_samples);
    }
    // 重复列与欠定系统仍满足同一目标函数。
    TMatrixD mat_duplicate(3, 2);
    for (int i_row = 0; i_row < 3; ++i_row)
        mat_duplicate(i_row, 0) = mat_duplicate(i_row, 1) = i_row + 1.;
    TVectorD vec_same(3);
    vec_same(0) = 1.;
    vec_same(1) = 2.;
    vec_same(2) = 3.;
    check_kkt(mat_duplicate, vec_same);
    TMatrixD mat_wide(2, 3);
    mat_wide(0, 0) = 1.;
    mat_wide(1, 1) = 1.;
    mat_wide(0, 2) = mat_wide(1, 2) = 1.;
    TVectorD vec_positive(2);
    vec_positive(0) = 1.;
    vec_positive(1) = 2.;
    check_kkt(mat_wide, vec_positive);
    std::cout << "synthetic checks passed" << std::endl;
    FileStat_t matrix_stat;
    const bool is_matrix_regular = matrix_file && *matrix_file &&
                                   gSystem->GetPathInfo(matrix_file, matrix_stat) == 0 &&
                                   S_ISREG(matrix_stat.fMode);
    if (is_matrix_regular) {
        for (int i_direction = 0; i_direction < 2; ++i_direction) {
            std::cout << "real direction " << i_direction << std::endl;
            auto mat_response = SimAnalysis::BuildA(matrix_file, i_direction);
            TVectorD vec_q(5);
            vec_q(0) = 10.;
            vec_q(2) = 20.;
            vec_q(4) = 5.;
            TVectorD vec_samples = mat_response * vec_q;
            auto fit = SimAnalysis::SolveNNLSLawHanson(vec_samples, mat_response);
            require(std::sqrt((fit.first - vec_q).Norm2Sqr()) < 1.e-7);
            check_kkt(mat_response, vec_samples);
        }
    } else {
        std::cout << "real matrix file not present, skipped real-matrix check: "
                  << (matrix_file ? matrix_file : "") << std::endl;
    }
    std::cout << "NNLS TESTS PASSED" << std::endl;
}
