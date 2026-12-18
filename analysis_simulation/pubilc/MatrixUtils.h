#ifndef MICROTPC_SIM_MATRIX_UTILS_H
#define MICROTPC_SIM_MATRIX_UTILS_H

#include <TDecompChol.h>
#include <TDecompSVD.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraph.h>
#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace SimAnalysis {
// matrix_tree 每条记录对应一层；A 的行是采样时间，列是层。
// 沿用线性插值、默认幅度缩放 4200 和 Y 方向反号约定。
// 要求：direction 为 0/1，samples>=1，dt>0，scale 有限；各层 t 与信号等长、有限，时间范围覆盖采样点。
inline TMatrixD BuildA(const char* path, int direction, int samples = 28,
                       double dt = 25., double scale = 4200.) {
    TDirectory::TContext context;
    TFile file(path);
    auto* tree = file.Get<TTree>("matrix_tree");
    if (!tree || tree->GetEntries() < 1)
        throw std::runtime_error("Missing matrix_tree");
    std::vector<double>* time = nullptr;
    std::vector<double>* signal = nullptr;
    tree->SetBranchAddress("t", &time);
    tree->SetBranchAddress(direction == 0 ? "sigx_conv" : "sigy_conv", &signal);
    TMatrixD a(samples, tree->GetEntries());
    for (int tier = 0; tier < a.GetNcols(); ++tier) {
        if (tree->GetEntry(tier) <= 0)
            throw std::runtime_error("Cannot read template entry");
        TGraph graph(time->size(), time->data(), signal->data());
        for (int i = 0; i < samples; ++i)
            a(i, tier) = graph.Eval(i * dt) * scale * (direction == 0 ? 1. : -1.);
    }
    return a;
}

// 将方阵按 (A+Aᵀ)/2 对称化，供 ROOT 对称矩阵分解使用。
// 要求：输入为有限方阵。
inline TMatrixDSym Symmetric(const TMatrixD& a) {
    TMatrixDSym result(a.GetNrows());
    for (int i = 0; i < a.GetNrows(); ++i) {
        for (int j = 0; j < a.GetNcols(); ++j)
            result(i, j) = .5 * (a(i, j) + a(j, i));
    }
    return result;
}

inline bool Finite(const TVectorD& a) {
    for (int i = 0; i < a.GetNrows(); ++i) {
        if (!std::isfinite(a(i)))
            return false;
    }
    return true;
}

// 样本逐行排列，变量（采样点或层电荷）逐列排列。
// 要求：至少一行样本，所有元素有限。
inline TVectorD Mean(const TMatrixD& rows) {
    TVectorD result(rows.GetNcols());
    for (int i = 0; i < rows.GetNrows(); ++i)
        result += TVectorD(TMatrixDRow_const(rows, i));
    result *= 1. / rows.GetNrows();
    return result;
}

// 减去样本均值，以 N−1 为分母计算无偏样本协方差。
// 要求：至少两行样本，所有元素有限。
inline TMatrixD Covariance(const TMatrixD& rows) {
    TVectorD mean = Mean(rows);
    TMatrixD centered(rows);
    for (int i = 0; i < rows.GetNrows(); ++i) {
        TVectorD row = TVectorD(TMatrixDRow_const(rows, i));
        TMatrixDRow(centered, i) = row - mean;
    }
    return (1. / (rows.GetNrows() - 1)) * (TMatrixD(TMatrixD::kTransposed, centered) * centered);
}

// 要求：输入为有限方阵，方差非负；零方差变量的相关系数定义为零。
inline TMatrixD Correlation(const TMatrixD& covariance) {
    TMatrixD result(covariance);
    for (int i = 0; i < result.GetNrows(); ++i) {
        for (int j = 0; j < result.GetNcols(); ++j) {
            result(i, j) = covariance(i, i) > 0. && covariance(j, j) > 0.
                ? covariance(i, j) / std::sqrt(covariance(i, i) * covariance(j, j))
                : 0.;
        }
    }
    return result;
}

// 三角回代/前代只求解需要的右端，不显式求逆；ROOT Cholesky 给出 V=UᵀU。
// 要求：triangle 为三角方阵且对角元非零，rhs 行数匹配；lower 指明上下三角。
inline TMatrixD TriangularSolve(const TMatrixD& triangle, const TMatrixD& rhs, bool lower) {
    const int n = triangle.GetNrows();
    TMatrixD result(rhs);
    for (int column = 0; column < rhs.GetNcols(); ++column) {
        for (int step = 0; step < n; ++step) {
            int i = lower ? step : n - 1 - step;
            for (int j = lower ? 0 : i + 1; j < (lower ? i : n); ++j)
                result(i, column) -= triangle(i, j) * result(j, column);
            result(i, column) /= triangle(i, i);
        }
    }
    return result;
}

// GLS 重建矩阵 M、电荷模型协方差 C，以及白化后的左零空间投影 N。
struct GLSModel {
    TMatrixD M, C, N;
    double conditionV, conditionA; // 输入 V 的有效子矩阵、白化后 A 的二范数条件数。
};

// 要求：A 为 m×n、m>=n>0；V 为同采样维度的有限对称矩阵，有效子块正定。
// A 满列秩；V 的零方差行及对应 A 行均为零，保留的有效行数不少于 n。
inline GLSModel Whiten(const TMatrixD& A, const TMatrixD& V) {
    std::vector<int> keep;
    for (int i = 0; i < A.GetNrows(); ++i) {
        if (V(i, i) > 0.) {
            keep.push_back(i); // 保留有效行。
        }
    }
    const int m = keep.size(), n = A.GetNcols();
    TMatrixD Aactive(m, n), Vactive(m, m);
    for (int i = 0; i < m; ++i) {
        // 将 A 的有效行复制到 Aactive。
        TMatrixDRow(Aactive, i) = TVectorD(TMatrixDRow_const(A, keep[i]));
        for (int j = 0; j < m; ++j)
            Vactive(i, j) = V(keep[i], keep[j]);
    }
    TDecompChol chol(Vactive);
    if (!chol.Decompose())
        throw std::runtime_error("V is not positive definite");
    TMatrixD Uchol(chol.GetU()); // Cholesky 上三角因子，Vactive=Ucholᵀ*Uchol。
    TMatrixD Awhite = TriangularSolve(TMatrixD(TMatrixD::kTransposed, Uchol), Aactive, true);// Awhite=Uchol⁻ᵀ*Aactive，通过三角求解实现白化。
    TDecompSVD svd(Awhite); // Awhite=Usvd*diag(singularValues)*Vsvdᵀ。
    if (!svd.Decompose())
        throw std::runtime_error("SVD failed");
    TVectorD singularValues(svd.GetSig());
    if (singularValues(n - 1) <= singularValues(0) * m * 2.3e-16)
        throw std::runtime_error("A lacks full column rank");
    const TMatrixD& Usvd = svd.GetU(); // ROOT 给出 m×m 的完整 U，剩余列为左零空间。
    const TMatrixD& Vsvd = svd.GetV(); 
    TMatrixD Qnull; // Usvd 中与响应列空间正交的列。
    if (m > n)
        Qnull.ResizeTo(m, m - n);
    TMatrixD Mwhite(n, m), C(n, n);
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < m - n; ++j)
            Qnull(i, j) = Usvd(i, n + j);
    }
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < m; ++j) {
            for (int k = 0; k < n; ++k)
                Mwhite(i, j) += Vsvd(i, k) * Usvd(j, k) / singularValues(k);// Mwhite=Vsvd*diag(1/singularValues)*Usvdᵀ
        }
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k)
                C(i, j) += Vsvd(i, k) * Vsvd(j, k) / (singularValues(k) * singularValues(k));
        }
    }
    TMatrixD Mactive = TMatrixD(TMatrixD::kTransposed,
                               TriangularSolve(Uchol, TMatrixD(TMatrixD::kTransposed, Mwhite), false));//Mwhite*Uchol⁻¹
    TMatrixD Nactive;
    if (m > n) {
        TMatrixD Ntemp = TMatrixD(TMatrixD::kTransposed, TriangularSolve(Uchol, Qnull, false));// Ntemp=Qnull*Uchol⁻¹
        Nactive.ResizeTo(Ntemp);
        Nactive = Ntemp;
    }
    TMatrixDSymEigen eigen(Symmetric(Vactive)); // 特征值按降序排列。
    TVectorD eigenvalues(eigen.GetEigenValues());
    GLSModel model{TMatrixD(n, A.GetNrows()), C, TMatrixD(m - n, A.GetNrows()),
        eigenvalues(0) / eigenvalues(m - 1), singularValues(0) / singularValues(n - 1)};
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j)
            model.M(j, keep[i]) = Mactive(j, i);
        for (int j = 0; j < m - n; ++j)
            model.N(j, keep[i]) = Nactive(j, i);
    }
    // 核对 M*A=I、N*A=0、N*V*Nᵀ=I，以及电荷估计与白化残差不相关。
    if (TMatrixD(model.M * A - TMatrixD(TMatrixD::kUnit, TMatrixD(n, n))).Abs().Max() > 1.e-9 ||
        (m > n &&
         (std::sqrt((model.N * A).E2Norm()) > 1.e-8 ||
          std::sqrt((model.N * V * TMatrixD(TMatrixD::kTransposed, model.N) -
                     TMatrixD(TMatrixD::kUnit, TMatrixD(m - n, m - n))).E2Norm()) > 2.e-5 ||
          std::sqrt((model.M * V * TMatrixD(TMatrixD::kTransposed, model.N)).E2Norm()) > 2.e-5))) {
        throw std::runtime_error("Whitening / null-space validation failed");
    }
    return model;
}//这个N比我想的有用，还想可以用看（Nb）T（Nb) 然后看协方差是不是接近I来弄

// A 为采样×层，Vwave 为波形协方差。正方差子矩阵正定，全部采样合起来能区分各层。
// 把有响应的零方差采样作为精确条件，先解决受约束的电荷分量，再白化求自由分量。
inline GLSModel WhitenWithExactConstraints(const TMatrixD& A, const TMatrixD& Vwave) {
    const int nSamples = A.GetNrows();
    const int nLayers = A.GetNcols();
    std::vector<int> exactSamples;
    for (int sample = 0; sample < nSamples; ++sample) {
        if (Vwave(sample, sample) == 0. && TVectorD(TMatrixDRow_const(A, sample)).Norm2Sqr() > 0.)
            exactSamples.push_back(sample);
    }
    if (exactSamples.empty())
        return Whiten(A, Vwave);

    // ===== 1. 用精确采样求特解和剩余电荷方向 =====
    const int nExact = exactSamples.size();
    TMatrixD Aexact(nExact, nLayers);
    for (int sample = 0; sample < nExact; ++sample)
        TMatrixDRow(Aexact, sample) = TVectorD(TMatrixDRow_const(A, exactSamples[sample]));
    // ROOT 的 SVD 要求行数不少于列数；转置时交换左右奇异向量的用途。
    const bool transpose = nExact <= nLayers;
    const TMatrixD svdInput = transpose ? TMatrixD(TMatrixD::kTransposed, Aexact) : Aexact;
    TDecompSVD svd(svdInput);
    if (!svd.Decompose())
        throw std::runtime_error("精确采样响应 SVD 分解失败");
    const TVectorD& singularValues = svd.GetSig();
    const TMatrixD& layerDirections = transpose ? svd.GetU() : svd.GetV();
    const TMatrixD& sampleDirections = transpose ? svd.GetV() : svd.GetU();
    const double rankTolerance = singularValues(0) * std::max(nExact, nLayers) * 2.3e-16;
    int rankExact = 0;
    while (rankExact < singularValues.GetNrows() && singularValues(rankExact) > rankTolerance)
        ++rankExact;
    if (rankExact == 0)
        throw std::runtime_error("精确采样响应无有效方向");

    // 【定义】Mexact 为层×采样，用 Aexact 的伪逆给出特解；正方差采样列为零。
    TMatrixD Mexact(nLayers, nSamples);
    for (int sample = 0; sample < nExact; ++sample) {
        for (int layer = 0; layer < nLayers; ++layer) {
            for (int k = 0; k < rankExact; ++k)
                Mexact(layer, exactSamples[sample]) += layerDirections(layer, k) * sampleDirections(sample, k) / singularValues(k);
        }
    }
    const TMatrixD I(TMatrixD::kUnit, TMatrixD(nSamples, nSamples));
    const TMatrixD afterExact = I - A * Mexact; // 从原观测扣除特解的回代波形。

    // ===== 2. 白化求自由电荷，再并入固定重建矩阵 =====
    const int nFree = nLayers - rankExact;
    if (nFree > 0) {
        // 从层空间的后 nFree 列独立复制自由方向，Z 的尺寸为层×nFree。
        const TMatrixD Z = layerDirections.GetSub(0, nLayers - 1, rankExact, nLayers - 1);
        TMatrixD Afree = A * Z;
        const TVectorD zeroResponse(nFree);
        for (const int sample : exactSamples)
            TMatrixDRow(Afree, sample) = zeroResponse;
        const auto freeGLS = Whiten(Afree, Vwave);
        const TMatrixD M = Mexact + Z * freeGLS.M * afterExact;
        const TMatrixD Vcharge = M * Vwave * TMatrixD(TMatrixD::kTransposed, M);
        if (freeGLS.N.GetNrows() == 0)
            return {M, Vcharge, freeGLS.N, freeGLS.conditionV, freeGLS.conditionA};
        return {M, Vcharge, freeGLS.N * afterExact, freeGLS.conditionV, freeGLS.conditionA};
    }

    // 精确条件已确定全部电荷。正方差采样只用于白化剩余波形。
    std::vector<int> positiveSamples;
    for (int sample = 0; sample < nSamples; ++sample) {
        if (Vwave(sample, sample) > 0.)
            positiveSamples.push_back(sample);
    }
    const int nPositive = positiveSamples.size();
    const TMatrixD Vcharge(nLayers, nLayers);
    if (nPositive == 0)
        return {Mexact, Vcharge, TMatrixD(0, nSamples), 1., 1.};
    TMatrixDSym Vactive(nPositive);
    TMatrixD residualActive(nPositive, nSamples);
    for (int i = 0; i < nPositive; ++i) {
        TMatrixDRow(residualActive, i) = TVectorD(TMatrixDRow_const(afterExact, positiveSamples[i]));
        for (int j = 0; j < nPositive; ++j)
            Vactive(i, j) = Vwave(positiveSamples[i], positiveSamples[j]);
    }
    TDecompChol chol(Vactive);
    if (!chol.Decompose())
        throw std::runtime_error("有效波形协方差 Cholesky 分解失败");
    const TMatrixD Lchol(TMatrixD::kTransposed, chol.GetU());
    const TMatrixD N = TriangularSolve(Lchol, residualActive, true);
    const TVectorD eigenvalues = TMatrixDSymEigen(Vactive).GetEigenValues();
    return {Mexact, Vcharge, N, eigenvalues(0) / eigenvalues(nPositive - 1), 1.};
}

// 白化前做等价的对角缩放以改善数值尺度，不加 ridge 或截断特征值。
// 输入要求同 Whiten；对角缩放仅改变数值尺度。
inline GLSModel StableWhiten(const TMatrixD& A, const TMatrixD& V) {
    TMatrixD S = TMatrixD(TMatrixD::kUnit, TMatrixD(V.GetNrows(), V.GetNrows()));
    std::vector<int> keep;
    for (int k = 0; k < V.GetNrows(); ++k)
        if (V(k, k) > 0.) {
            S(k, k) = 1. / std::sqrt(V(k, k));
            keep.push_back(k);
        }
    GLSModel model = Whiten(S * A, S * V * S);
    model.M = model.M * S;
    if (model.N.GetNrows() > 0)
        model.N = model.N * S;
    // 条件数使用原始 V 的有效子矩阵，不使用缩放后的相关矩阵。
    TMatrixD Vactive(keep.size(), keep.size());
    for (int i = 0; i < int(keep.size()); ++i)
        for (int j = 0; j < int(keep.size()); ++j)
            Vactive(i, j) = V(keep[i], keep[j]);
    TMatrixDSymEigen eigen(Symmetric(Vactive));
    TVectorD eigenvalues(eigen.GetEigenValues());
    model.conditionV = eigenvalues(0) / eigenvalues(eigenvalues.GetNrows() - 1);
    return model;
}
// 用白化方法求解 GLS 问题
struct GLSFit {
    TVectorD charge;
    TMatrixD Vcharge;
    TVectorD residual;
    double chi2;
    int degreesOfFreedom;
};

// V 是波形协方差；返回的 Vcharge 是重建电荷的模型协方差。
// 要求：A/V 满足 Whiten 约定，waveform 有限且长度等于 A 行数；被移除零行的观测值也为零。
inline GLSFit FitGLS(const TMatrixD& a, const TMatrixD& v, const TVectorD& waveform) {
    GLSModel model = StableWhiten(a, v);
    TVectorD q = model.M * waveform;
    TVectorD residual = waveform - a * q;
    // 白化会移除无信息的零方差行，这些行的观测值也必须为零。
    std::vector<int> active;
    for (int i = 0; i < v.GetNrows(); ++i) {
        if (v(i, i) > 0.)
            active.push_back(i);
    }
    TMatrixD vv(active.size(), active.size());
    TVectorD r(active.size());
    for (int i = 0; i < int(active.size()); ++i) {
        r(i) = residual(active[i]);
        for (int j = 0; j < int(active.size()); ++j)
            vv(i, j) = v(active[i], active[j]);
    }
    TDecompChol chol(Symmetric(vv));
    TVectorD weighted(r);
    if (!chol.Solve(weighted))
        throw std::runtime_error("GLS residual solve failed");
    return {q, model.C, residual, r * weighted, int(active.size()) - a.GetNcols()};
}

struct ErrorStatistics {
    TVectorD bias, stddev, rmse;
    TMatrixD covariance, correlation;
};

// 要求：重建值与真值尺寸相同，每行一个事件，至少两个事件，所有元素有限。
inline ErrorStatistics SummarizeErrors(const TMatrixD& reconstructed, const TMatrixD& truth) {
    TMatrixD errors = reconstructed - truth;
    TMatrixD covariance = Covariance(errors);
    TVectorD bias = Mean(errors), sd(bias.GetNrows()), rmse(bias.GetNrows());
    for (int j = 0; j < bias.GetNrows(); ++j) {
        sd(j) = std::sqrt(std::max(0., covariance(j, j)));
        double square = 0.;
        for (int i = 0; i < errors.GetNrows(); ++i)
            square += errors(i, j) * errors(i, j);
        rmse(j) = std::sqrt(square / errors.GetNrows());
    }
    return {bias, sd, rmse, covariance, Correlation(covariance)};
}
struct Metrics {
    double maximum = 0., mean = 0., squares = 0.;
};

// 要求：输入满足 Correlation 的协方差约定。
inline Metrics CorrelationMetrics(const TMatrixD& covariance) {
    TMatrixD correlation = Correlation(covariance);
    Metrics result;
    int pairs = 0;
    for (int i = 0; i < correlation.GetNrows(); ++i) {
        for (int j = i + 1; j < correlation.GetNcols(); ++j) {
            double value = std::abs(correlation(i, j));
            result.maximum = std::max(result.maximum, value);
            result.mean += value;
            result.squares += value * value;
            ++pairs;
        }
    }
    if (pairs)
        result.mean /= pairs;
    return result;
}

// 沿用 AnalysisUtils 的 Lawson–Hanson 活跃集 NNLS：
// 在 q>=0 下最小化 ||A*q-waveform||₂，不加波形权重或 ridge。
// 返回电荷与残差的 L2 范数；被动集子问题使用 ROOT SVD，允许线性相关列。
// 要求：A 为非空 m×n 有限矩阵，waveform 为 m 维有限向量，tolerance>0，maximumIterations>=1。
inline std::pair<TVectorD, double> SolveNNLSLawHanson(const TVectorD& waveform, const TMatrixD& a,
                                                      double tolerance = 1.e-12, int maximumIterations = 10000) {
    const int m = a.GetNrows(), n = a.GetNcols();
    TVectorD x(n);
    const TMatrixD at(TMatrixD::kTransposed, a);
    std::vector<int> passive, active;
    for (int j = 0; j < n; ++j)
        active.push_back(j);
    auto remove = [](std::vector<int>& indices, int value) {
        indices.erase(std::remove(indices.begin(), indices.end(), value), indices.end());
    };
    const double responseNorm = std::sqrt(a.E2Norm());
    const double observationNorm = std::sqrt(waveform.Norm2Sqr());
    int iterations = 0;
    TVectorD w = at * (waveform - a * x);
    while (true) {
        int candidate = -1;
        // 精确拟合时，SVD/QR 舍入误差仍可能留下正梯度。
        // 使用与数值尺度有关的下限，避免零电荷列反复入集而不收敛。
        double largest = std::max(tolerance,
            64. * std::numeric_limits<double>::epsilon() * responseNorm *
                (observationNorm + responseNorm * std::sqrt(x.Norm2Sqr())));
        for (int j : active)
            if (w(j) > largest) {
                largest = w(j);
                candidate = j;
            }
        if (candidate < 0)
            break;
        remove(active, candidate);
        passive.push_back(candidate);
        while (!passive.empty()) {
            if (++iterations > maximumIterations)
                throw std::runtime_error("NNLS iteration limit exceeded");
            // ROOT SVD 要求行数不小于列数，补零不改变最小二乘目标。
            const int rows = std::max(m, int(passive.size()));
            TMatrixD response(rows, passive.size());
            TVectorD observation(rows);
            for (int i = 0; i < m; ++i) {
                observation(i) = waveform(i);
                for (int j = 0; j < int(passive.size()); ++j)
                    response(i, j) = a(i, passive[j]);
            }
            TDecompSVD decomposition(response);
            Bool_t ok = false;
            TVectorD z = decomposition.Solve(observation, ok);
            if (!ok)
                throw std::runtime_error("NNLS passive-set least squares failed");
            TVectorD next(n);
            bool positive = true;
            for (int j = 0; j < int(passive.size()); ++j) {
                if (!std::isfinite(z(j)))
                    throw std::runtime_error("Nonfinite NNLS subsolution");
                next(passive[j]) = z(j);
                if (z(j) <= 0.)
                    positive = false;
            }
            if (positive) {
                x = next;
                break;
            }
            double alpha = 1.;
            for (int j : passive)
                if (next(j) <= 0. && x(j) - next(j) > 0.)
                    alpha = std::min(alpha, x(j) / (x(j) - next(j)));
            x += alpha * (next - x);
            std::vector<int> toMove;
            for (int j : passive)
                if (x(j) <= tolerance) {
                    x(j) = 0.;
                    toMove.push_back(j);
                }
            for (int j : toMove) {
                remove(passive, j);
                active.push_back(j);
            }
        }
        w = at * (waveform - a * x);
    }
    TVectorD residual = waveform - a * x;
    return {x, std::sqrt(residual.Norm2Sqr())};
}

// 非负GLS：在q>=0下最小化(y-Aq)ᵀ*Vwave⁻¹*(y-Aq)，复用Lawson–Hanson NNLS。
// 要求：A为非空m×n有限矩阵，waveform为m维有限向量，Vwave为m×m有限对称正定矩阵；
// tolerance>0，maximumIterations>=1。分解失败或NNLS不收敛时抛出求解错误。
// 返回电荷与白化残差范数sqrt(rᵀ*Vwave⁻¹*r)，不是原始波形残差范数。
// 每次调用均分解Vwave；对角缩放只改善数值尺度，不加ridge或改变协方差模型。
inline std::pair<TVectorD, double> SolveGLSNNLS(const TVectorD& waveform, const TMatrixD& A,
                                               const TMatrixD& Vwave, double tolerance = 1.e-12,
                                               int maximumIterations = 10000) {
    TMatrixD S(TMatrixD::kUnit, TMatrixD(Vwave.GetNrows(), Vwave.GetNrows()));
    for (int i = 0; i < S.GetNrows(); ++i)
        S(i, i) = 1. / std::sqrt(Vwave(i, i));
    TDecompChol chol(S * Vwave * S);
    if (!chol.Decompose())
        throw std::runtime_error("GLS NNLS covariance is not positive definite");
    TMatrixD Uchol(chol.GetU()); // S*Vwave*S=Ucholᵀ*Uchol。
    TMatrixD Lchol(TMatrixD::kTransposed, Uchol);
    TMatrixD Awhite = TriangularSolve(Lchol, S * A, true);
    TMatrixD samples(waveform.GetNrows(), 1);
    TMatrixDColumn(samples, 0) = S * waveform;
    TMatrixD whiteSamples = TriangularSolve(Lchol, samples, true);
    TVectorD ywhite = TVectorD(TMatrixDColumn_const(whiteSamples, 0));
    return SolveNNLSLawHanson(ywhite, Awhite, tolerance, maximumIterations);
}

// 使用与实验分析相同的波形/电荷容器，响应矩阵仍为 ROOT 矩阵。
inline std::pair<std::vector<double>, double> SolveNNLSLawHanson(const std::vector<double>& waveform,
                                                                 const TMatrixD& a, double tolerance = 1.e-12,
                                                                 int maximumIterations = 10000) {
    TVectorD samples(waveform.size(), waveform.data());
    auto result = SolveNNLSLawHanson(samples, a, tolerance, maximumIterations);
    std::vector<double> charge(result.first.GetMatrixArray(),
                               result.first.GetMatrixArray() + result.first.GetNrows());
    return {charge, result.second};
}

} // namespace SimAnalysis
#endif
