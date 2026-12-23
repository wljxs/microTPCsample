# ROOT 宏共用函数

目录名沿用 `pubilc`。基础工具函数均为 `inline`，位于 `SimAnalysis` 命名空间，只依赖 ROOT 和 C++ 标准库。解释执行、ACLiC 均可使用，不需要单独编译库。

`WaveformProcessing.h` 提供不固定层数和采样网格的基础处理；`SimulationResponse.h` 在此基础上构建当前模拟的整形响应、真值残差及波形协方差，使用 `SimWaveform` 命名空间。

从 `macro/<分类>/` 中引用：

```cpp
#include "../../pubilc/MatrixUtils.h"
#include "../../pubilc/WaveformProcessing.h"
#include "../../pubilc/RootPlotUtils.h"
```

| 头文件 | 函数 | 用途 |
|---|---|---|
| `MatrixUtils.h` | `Mean`、`Covariance`、`Correlation` | 均值、无偏样本协方差、相关矩阵 |
| | `StableWhiten`、`Whiten`、`WhitenWithExactConstraints` | 白化、GLS 重建矩阵 M、电荷模型协方差 C、白化零空间 N |
| | `FitGLS` | 返回重建系数、模型协方差、波形残差、chi² 和自由度 |
| | `SummarizeErrors` | 相对逐事件真值的偏移、样本标准差、RMSE、协方差和相关矩阵 |
| | `CorrelationMetrics` | 非对角相关系数的绝对值最大值、均值和平方和 |
| | `SolveNNLSLawHanson` | Lawson–Hanson 活跃集非负最小二乘反卷积 |
| | `BuildA(matrixFile, direction, samples, dt, scale)` | 从 `matrix_tree` 的各层响应插值构造 A |
| `WaveformProcessing.h` | `TemplateData`、`ReadMeanTemplates` | 读取全条带或中心条带的平均模板 |
| | `WaveformPeak`、`WaveformIntegral` | 波形的带符号峰值和等间隔积分 |
| | `BuildSamplingResponse(kernel, rawDt, sampleDt)` | 构建包含离散积分步长的卷积与采样矩阵 H |
| `RootPlotUtils.h` | `MatrixHistogram` | 创建带矩阵数值的 TH2D，交给调用者管理 |
| | `DrawMatrix` | 在当前 pad 上绘制 `COLZ TEXT`，颜色和格内数值同时显示 |
| `TrackLineFit_AIinit.h` | `TrackLine`、`FitTrackLine` | 五层电荷加权直线拟合（`zRef` 处中点与斜率） |
| `ResidualStats_AIinit.h` | `Percentile`、`ComputeResidualSummary` | 线性插值百分位数与基础残差统计（bias、SD、RMSE） |

函数的参数范围、矩阵尺寸和数据格式要求写在各函数开头，由调用者保证；公共函数只保留实际输入输出失败、分解求解失败和必要的数值结果检查。

## 直接使用 ROOT 的操作

转置用 `TMatrixD(TMatrixD::kTransposed, A)`；单位阵用 `UnitMatrix()`；行访问用 `TMatrixDRow`/`TMatrixDRow_const`；Frobenius 范数用 `sqrt(A.E2Norm())`；对角求和用 `TVectorD(TMatrixDDiag_const(A)).Sum()`。这些操作不再额外包装。

协方差函数保留“每事件一行、减均值、N−1 分母”的统计约定；GLS 函数组合 ROOT 的 Cholesky/SVD，保留零采样点处理、白化零空间、秩、数值残差与求解成功状态检查。绘图函数只统一矩阵坐标、数值显示和对象归属。

## 计算约定

- A 的行是波形采样点，列是待重建的层；批量波形、真值和统计样本均为一事件一行。
- 从 `matrix.root` 构建 A 时默认 28 点、25 ns、比例 4200；direction=0 为 X，direction=1 为 Y 并反号。读取的是 `sigx_conv`/`sigy_conv`。
- 原始模板整形直接使用 ROOT 矩阵乘法 `A = H * rawTemplates`；模板的初级电子/雪崩电子归一化定义仍由调用者明确选择。
- `Covariance` 减均值后除以 N−1，至少需要两个事件。零方差变量的相关系数定义为零。
- GLS 的输入 V 是波形协方差；返回 `M*A=I`、`C=M*V*Mᵀ`。`Whiten` 在正方差采样上做 Cholesky/SVD，约定舍去的零方差采样对应的 A 行为零。
- `WhitenWithExactConstraints` 用方差恰为零且 A 行非零的采样建立精确条件。先求特解，再对白化后的自由分量求解，两部分合成固定的 M。精确条件的秩阈值为最大奇异值乘矩阵最大尺寸乘 `2.3e-16`。
- 反卷积直接使用 ROOT 的 `q = M * waveform`；一事件一行的批量波形使用 `waveforms * TMatrixD(TMatrixD::kTransposed, M)`。这些运算保留负电荷，不额外截零或标定。
- `SummarizeErrors` 计算经验误差统计，与 GLS 返回的模型协方差分别使用。
- 绘图横轴为列、纵轴为行，bin(j+1,i+1)=matrix(i,j)。绘图函数设置全局数值格式；相关矩阵显式调用 `Correlation` 计算，绘制时向 `DrawMatrix` 传入 `correlation=true`，固定色标为 −1 到 1。
- `MatrixHistogram` 按值返回脱离 ROOT 文件目录的 `TH2D`；`DrawMatrix` 在 pad 内保留副本，返回的指针由 pad 管理。保存总画布即可，不自动生成 PDF、图片或重复写入独立直方图。

## 使用示例

在包含上述头文件的宏函数中：

```cpp
using namespace SimAnalysis;
auto A = BuildA("data/template/matrix_drift500_uniform_total_AIinit.root", 0);
auto V = Covariance(trainingResiduals); // 一事件一行
// 如需独立 ADC 噪声，调用者显式增加 V 的对角元素。
auto model = StableWhiten(A, V);
TVectorD charges = model.M * observedWaveform;
TMatrixD reconstructed = validationWaveforms * TMatrixD(TMatrixD::kTransposed, model.M);
auto stats = SummarizeErrors(reconstructed, validationTruth);

TCanvas canvas("charge_covariance", "Charge covariance", 1200, 600);
canvas.Divide(2, 1);
canvas.cd(1);
DrawMatrix(stats.covariance, "covariance", "Charge error covariance;Layer;Layer");
canvas.cd(2);
DrawMatrix(Correlation(stats.covariance), "correlation", "Charge error correlation;Layer;Layer", ".3f", true);
// 在已打开的输出 TFile 中保存：
canvas.Write();
```

`study_shaper_covariance.C` 已直接使用这些头文件。去相关宏通过 using 声明兼容原来的基础函数名；去相关专用的优化和研究入口继续留在宏中。

## NNLS 非负电荷重建

A 矩阵构建、GLS 和 NNLS 均由 `MatrixUtils.h` 提供。

```cpp
#include "../../pubilc/MatrixUtils.h"

auto [charge, residualNorm] = SimAnalysis::SolveNNLSLawHanson(waveform, A);
```

`waveform` 可为 `TVectorD` 或 `std::vector<double>`，返回电荷使用相同的容器类型；A 为 `TMatrixD`。参数顺序与实验分析的 `AnalysisUtils::SolveNNLSLawHanson(waveform, A)` 一致。`residualNorm` 是 `||waveform-A*charge||₂`，不是其平方。

求解目标为 `min ||A*q-waveform||₂², q>=0`，采用与实验分析一致的 Lawson–Hanson 活跃集逻辑。实验版本的被动集子问题使用 Eigen 列主元 QR；公共宏版本使用 ROOT `TDecompSVD`。秩亏时电荷解可以不唯一，不要求两种分解给出相同的系数分配。

可选第三、四参数为容差（默认 `1e-12`）和子问题迭代上限（默认 10000）。梯度停止阈值还包含机器精度相关的尺度下限，避免精确拟合时由舍入误差导致反复入集；达到迭代上限会抛异常。

该入口不加 V 权重、不加正则化，不执行时间平移或电荷标定，也不是把 GLS 的负值截零。现有整形宏仍使用原 GLS 流程，没有自动切换到 NNLS。

验证宏从项目根目录运行：

```sh
root -l -b -q 'analysis/sim/pubilc/tests/test_nnls.C()'
# 也可在文件名后加 +，使用 ACLiC。
```

## 读取平均模板

```cpp
#include "../../pubilc/WaveformProcessing.h"

// 参数是模拟样本目录，包含 mean_total/ 和 mean/，不是单个 ROOT 文件。
auto total = SimAnalysis::ReadMeanTemplates("data/sim/<sample_dir>");
auto central = SimAnalysis::ReadMeanTemplates("data/sim/<sample_dir>", 0, false);
```

同一个读取器通过 `total` 选择全条或中心条数据，返回 `SimAnalysis::TemplateData`：

| 字段 | 内容 |
|---|---|
| `time` | 文件中的实际时间网格 |
| `A[0/1]` | X/Y 原始平均响应矩阵，行是采样点，列是层 |
| `Aconv[0/1]` | X/Y 已整形平均响应矩阵 |
| `Aunit[0/1]`、`AunitConv[0/1]` | 全条带模板的单位雪崩电子响应，分别为原始/已整形 |
| `gain` | 全条带模板的各层平均增益，按 ne>0 统计 |

默认从层0发现连续编号的文件，使用文件中的采样点数，乘4200并翻转Y。参数依次为 `(simulationDir, layers=0, total=true, scale=4200., flipY=true)`；`layers>0` 时必须存在指定数量的层。若要模拟原始单位和极性，传入 `scale=1., flipY=false`。

`ReadMeanTemplates(..., total=true, ...)` 读取 `mean_total/mean_totalN.root` 的 `tree_mean_total`，要求模板按 ne>0 选择生成，且平均响应=单位响应×平均增益、平均增益有限且为正。
`ReadMeanTemplates(..., total=false, ...)` 读取 `mean/meanN.root` 的 `tree_mean`，中心条带由 `mean.C` 决定（目前为第2根条带）。它保留原选择口径，不额外过滤ne；该文件没有增益和单位雪崩电子响应，所以 `gain`、`Aunit`、`AunitConv` 留空。

模板文件要求只有一条记录，所有向量长度等于 `t` 的长度，数值有限，各层时间网格相同且严格递增。全条模板需要 `t`、`sigx_raw`、`sigy_raw`、`sigx_conv`、`sigy_conv`、`unitx_raw`、`unity_raw`、`unitx_conv`、`unity_conv` 和 `mean_gain`；中心条模板需要 `t`、`sigzero_ori`、`sigy_ori`、`sigzero` 和 `sigy`。读取器不固定五层或140点；整形研究使用五层、140点、5 ns网格。中心条带参考数据通过 `total=false` 单独加载。

验证：`root -l -b -q 'analysis/sim/pubilc/tests/test_template_readers.C()'`，也支持加 `+` 编译。

## 波形峰值和积分

```cpp
double peak = SimAnalysis::WaveformPeak(waveform);
double integral = SimAnalysis::WaveformIntegral(waveform, sampleDt);
```

两者均支持 `TVectorD` 和 `std::vector<double>`；也可传入连续数组指针与采样点数。
峰值是最大采样值，不取绝对值、不截零；全负波形返回最接近零的负值。积分按等间隔矩形求和 `sum(sampleDt * waveform[k])`，保留信号符号，所有采样点权重相同，与整形研究原来的计算顺序一致，不使用梯形积分。调用者负责波形极性、基线扣除和积分区间选择。调用前应保证波形非空、采样值有限，采样间隔有限且大于零，积分结果在 double 可表示范围内。

整形宏的逐事件积分/峰值及模板标定均已调用这些函数；电荷标定仍由研究宏负责。
验证：`root -l -b -q 'analysis/sim/pubilc/tests/test_waveform_statistics.C()'`，支持ACLiC。

## 模拟输入与 microTPC 记录

`SimulationResponse.h` 使用 `SimWaveform` 命名空间，提供五层、140点、5 ns原始波形的
`BuildResponse`、`ReadWaveformResiduals` 和 `EstimateWaveformCovariance`。
文件和分支由研究入口直接管理，不再定义输入包装结构。

`ReadWaveformResiduals(tree, templates, nEvents, scale)` 直接绑定事件树的波形、方向和雪崩电子数分支，
返回前 `nEvents` 个事件的 X/Y 原始波形残差矩阵。它读取完后解除本阶段绑定；后续分析再绑定自己的变量。
`EstimateWaveformCovariance(tree, templates, models, scale)` 用全部事件的同一份残差批量构建各组 V，
先整形每个残差样本再统计协方差，数值顺序不变。

`study_shaper_covariance.C` 的电荷任务直接绑定波形和初级电离真值，局部 `EventTruth` 仅保存该研究的真值统计。
`microtpc/track_analysis.C` 直接打开文件、绑定分支并构造残差，只复用整形响应构建。各宏直接调用 `ReadMeanTemplates`；本研究要求固定的五层、140点、5 ns时间网格。
原始模板读取仍由 `WaveformProcessing.h` 提供。

`MicroTPCData.h` 只保留历史 `AnalysisSettings` 参数树格式及读取，保留旧结果的字典支持；当前 `comparison_draw.C` 不再依赖它。
新版径迹分析直接保存已有的 `ClusterResidual`、`ClusterDeconv`、`ClusterTrack`，不增加公共记录结构。

`SimWaveform::BuildResponse(setting, templates)` 直接按配置公式生成整形核，使用传入的模板构建 A。
要求整形分量非空，阶数 n>=1、tau 有限且大于零、权重有限，核采样值有限。
`BuildSamplingResponse` 要求核非空且有限、rawDt 有限且大于零，sampleDt 为 rawDt 的正整数倍；`BuildResponse` 的采样间隔还须不超过700 ns。调用者从返回矩阵取得采样点数。
`ReadMeanTemplates`、`ReadWaveformResiduals`、`EstimateWaveformCovariance` 支持显式传入波形缩放，
默认仍为4200。整形研究宏也直接使用原生核；历史等面积归一化结果保留原条件，不能当作当前流程的结果。

`ReadWaveformResiduals` 要求有效事件树含 `types`、`waveforms`、`tier_avalanche_ne`，读取事件数不少于2且不超过树记录数；方向为0/1、每条波形140点、雪崩真值五层，单位响应为140×5，数据及缩放有限。该函数会改动分支状态并解除分支地址，后续读取需重新绑定。

历史 `ReadAnalysisSettings` 要求参数树仅有一条完整记录（`complete=true`），字段类型与 `AnalysisSettings` 相同。

矩阵命名：`H` 为整形采样矩阵，`A` 为逐层响应，`M` 为电荷重建矩阵；`Vwave`、`Vcharge`、`Vpos` 分别表示波形、电荷、位置协方差。模板中的 `Aconv` 表示已卷积响应，`Aunit`/`AunitConv` 表示单位雪崩电子的原始/已卷积响应。通用统计和线性代数函数不预设结果的物理量。

`GLSModel::conditionV` 表示正方差子矩阵的二范数条件数；`StableWhiten` 按缩放前的协方差计算。`conditionA` 表示白化后自由响应矩阵的二范数条件数，精确条件已确定全部电荷时记为 1。

`SolveGLSNNLS(waveform, A, Vwave, tolerance, maximumIterations)` 在非负电荷约束下求解GLS，
与 `SolveNNLSLawHanson` 的无权目标区分。要求协方差对称正定，尺寸与波形采样点数一致；
先做等价的对角缩放，再经Cholesky三角求解同时白化响应和波形，不显式求逆、不加ridge。
返回值为电荷和白化残差范数 `sqrt(rᵀ Vwave⁻¹ r)`。
当前接口每次调用分解协方差。逐条电荷分析配置 `useGLSNNLS=true` 时使用此函数；
默认仍使用原无权NNLS，试比较结果独立保存。
