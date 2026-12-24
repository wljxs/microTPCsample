#pragma once

#include "model/data_model_AIinit.h"
#include <utility>
#include <vector>
#include <Eigen/Dense>

/**
 * @brief 分析工具函数命名空间
 *
 * 提供通用的分析算法和辅助函数，供脚本和分析模块使用
 */
namespace AnalysisUtils {

Track FitTrack(const std::vector<TVector3>& hits);

// 按逐层位置协方差拟合 micro-TPC 直线；positionBias 在拟合前逐层扣除。
ClusterTrack FitClusterTrack(const ClusterResidual& cluster,
                             const Eigen::MatrixXd& covariance,
                             const Eigen::VectorXd& positionBias,
                             double referenceZ);

// 在任意时间坐标上对离散信号做线性插值，超出定义域时返回 0。
double InterpolateSignal(const std::vector<double>& time,
                         const std::vector<double>& signal,
                         double sampleTime);

std::pair<double, double> GetRange(const std::vector<double>& v);

template <typename T>
std::vector<double> DelaySignal(const std::vector<T>& signal, double delay_index);

template <typename T>
bool InterpLinear(const std::vector<T>& v, double index, double& out);

// 基于 Lawson-Hanson 活动集求解 min_{x>=0} ||A*x - b||_2
std::pair<std::vector<double>, double> SolveNNLSLawHanson(
    std::vector<double> vec_b, const Eigen::MatrixXd& A);

// 用各层模板波形构建反卷积响应矩阵
Eigen::MatrixXd DeconvBaseMatrix(
    std::vector<std::vector<double>> vec_sigzeros, int n_sig_track);

}  // namespace AnalysisUtils
