# ROOT 宏用法

在项目根目录运行：

```bash
root -l -b -q 'analysis_simulation/macro/decorrelation/study_linear_decorrelation.C+()'
root -l -b -q 'analysis_simulation/macro/decorrelation/study_decorrelation_tracks.C+()'
```

也可以交互运行，每个 ROOT 会话加载需要的一个宏：

```cpp
.L analysis_simulation/macro/decorrelation/study_linear_decorrelation.C+
study_linear_decorrelation();
```

```cpp
.L analysis_simulation/macro/decorrelation/study_decorrelation_tracks.C+
study_decorrelation_tracks();
```

径迹宏直接包含左逆宏，复用 Cholesky、SVD、零空间参数化、BFGS 多起点优化。全部矩阵采用 ROOT 的 `TMatrixD`、`TMatrixDSym`、`TVectorD`，分解采用 `TDecompChol`、`TDecompSVD`、`TMatrixDSymEigen`；不需要 Eigen、Python、SciPy、Matplotlib 或 Python 生成的 CSV。使用 `SetBranchAddress` 和 `GetEntry` 读取数据。

左逆宏参数依次为 matrix.root、残差 covariance.root、输出目录；径迹宏参数依次为模拟目录、残差 truth_waveforms.root、输出目录。参数默认指向 x20/y0 的一万个事件。

默认输出：

- `analysis_simulation/result/decorrelation/linear_decorrelation_x20_y0_macro/`：各个解的 M/K/covariance/correlation CSV、特征值、传播残差均值、lambda_scan.csv、holdout.csv、report.txt、results.root、Pareto PNG/PDF。
- `analysis_simulation/result/decorrelation/decorrelation_tracks_signed_peak75/`：当前径迹宏默认结果，峰值cut=75，保留负电荷，同时输出同cut截断对照；包含 M、位置 bias/covariance CSV、metrics.csv、charge_diagnostics.csv、report.txt、results.root、径迹误差 PNG/PDF。旧的无幅值cut截断结果保留在 `decorrelation_tracks_x20_y0_macro/`。

`results.root` 保存矩阵；径迹文件还包含 `track_residuals` 树，分支 method=0—6 按 GLS、strict_diagonal、lambda_0.1、lambda_0.3、lambda_1、lambda_3、lambda_10 排列，7—13是同一矩阵的截断对照。fit=0/1/2 对应 OLS/diagonal/full_covariance，correction=0/1 对应 raw/train_bias_subtracted。event 是输入树的条目序号。

径迹比较保持前5000训练、后5000验证，所有signed/clipped方法使用共同的五层有限位置事件；保存全部 raw/扣训练 bias、三种拟合的指标及P68/P95、1mm尾部比例。对观测波形做条带峰值cut，不根据反卷积q做正负筛选。signed重心允许负电荷及负总电荷，只排除分母为零或数值抵消。无生产聚类或相位修正。V来自事件叠加残差，只作为每条带的权重模型。

径迹宏第四个参数为峰值cut，例如 `study_decorrelation_tracks(simulationDir, residualFile, outputDir, 25.)`。交互加载径迹宏后调用 `study_decorrelation_cut_scan()` 可扫描0、25、50、75、100、150，输出到 `analysis_simulation/result/decorrelation/decorrelation_tracks_signed_cut_scan/`。`plot_signed_charge_scan()` 可直接重画扫描图而不重复重建事件。

`plot_decorrelation_charges()` 使用默认峰值75的已保存训练M绘制各层电荷分布，保留负电荷，比较GLS和完全去相关。每方向图上排是通过幅值cut的单条带电荷，下排是事件内这些条带的电荷之和；只统计后5000个验证事件，不要求径迹拟合有效。空事件不进入事件总电荷图。输出PNG/PDF、`charge_distributions.root`和`charge_distribution_stats.csv`。参数依次为结果目录、峰值cut、模拟目录；会检查重算的事件电荷与结果文件一致，避免cut或M用错。

计算检查包括随机模型、解析梯度、零空间白化、每个解的 MA=I 和直接 MVMᵀ。V无正则化；零采样点精确移除，导出M该列为0。完全去相关解通过符号对偶证书检查最小总方差，正lambda的BFGS结果只称数值候选。

原 Python 计算的结果目录保留作为对照。GLS和完全对角化的理论协方差一致；因零空间基和因子方向不唯一，不同优化器可产生不同M和径迹结果。宏目录记录本次实际M及其验证结果，不覆盖历史结果。
