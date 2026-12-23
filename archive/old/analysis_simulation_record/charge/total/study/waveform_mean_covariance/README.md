# Garfield 波形减平均波形后的协方差

旧版 τ=50 ns、25 ns 采样的主分析 ROOT 已清理。下文旧路径仅作历史记录，当前结果见 [shaped_replay](../../../../../result/microtpc/charge/track/shaped_replay)。

研究问题：直接将每个事例的整形总波形减去训练平均波形后，所得协方差是否严格正定？
同时与既有 MC 模型残差协方差对照。这里只诊断已有数据，不修改 GLS 模型，也不重新运行模拟。

## 样本和定义

2026-11-02 运行。直入射与 X/Y 投影角均 20° 两组，均不含 delta 电子。
沿用各组总波形分析的前 5000 个训练事例，电子学 n=1、τ=50 ns、采样间隔 25 ns、700 ns 窗口。
H 为已有 28×140 整形采样矩阵，时间点为 0,25,...,675 ns；幅度缩放 4200，Y 极性翻转。
模板和 A 直接来自已有结果，原始数据来自其中 configuration.inputFile。

设 y_i=H raw_i 为未额外加 ADC 噪声的整形总波形，Q_i 为真实逐层雪崩电子数：

- 新试验：Vmean=Σ_i(y_i-mean_y)(y_i-mean_y)^T/(N-1)。
- 原模型：r_i=y_i-A Q_i，Vmodel=Σ_i(r_i-mean_r)(r_i-mean_r)^T/(N-1)。

协方差函数本身已中心化，不需要再对 y 手动减一次均值。
Vmean 包含事例间电荷、形状及时间等全部波形变化；Vmodel 是扣除各事例真实电荷预测后剩余的模型波形涨落。
二者物理含义不同，此试验没有将 Vmean 替代现有电荷重建中的 Vmodel。

另对各矩阵解析增加 adcSigma² I，原配置 adcSigma=5；不重新生成随机 ADC 噪声。

## 正定性结果

| 条件 | 方向 | Vmean 最小本征值 | 删除零方差点后的最小本征值 | Vmean 最大本征值 | Vmodel 最大本征值 |
|---|---|---:|---:|---:|---:|
| 直入射 | X | 0 | 2.09123e-6 | 160277 | 9593.17 |
| 直入射 | Y | 0 | 6.35507e-7 | 168389 | 9235.90 |
| 双20° | X | 0 | 2.26152e-6 | 177811 | 4755.93 |
| 双20° | Y | 0 | 7.09469e-7 | 187544 | 4826.64 |

所有未额外加 ADC 噪声的完整 28×28 矩阵都有一个零方差点（t=0），完整矩阵 Cholesky 失败，
因此是半正定而非严格正定。仅保留正方差采样点后，27×27 子矩阵均通过 Cholesky。
有效子矩阵仍有很大的本征值跨度，正定不代表数值条件良好。
Vmodel 的完整矩阵同样存在该零方差点，正方差子块也通过 Cholesky。

各矩阵加 25 I 后最小本征值均变为 25，完整矩阵 Cholesky 成功。
换成减平均波形并未消除零方向，但总体波形协方差显著大于模型残差协方差。

## 程序和 ROOT 输出

宏：`analysis_simulation/macro/microtpc/charge/track/study/garfield_waveform_mean_covariance_AIinit.C`。
参数为已有总波形分析文件、独立输出路径、训练事例数（0 表示沿用已有训练数）。
在项目根目录运行默认直入射：

```bash
root -l -b -q 'analysis_simulation/macro/microtpc/charge/track/study/garfield_waveform_mean_covariance_AIinit.C()'
```

双20°输入为
`analysis_simulation/result/microtpc/charge/track/total/inclined_x20_y20/tau50ns/dt25ns/inclined_x20_y20_n1_tau50_25ns_wave_residual_mean.root`。

两个结果位于
`analysis_simulation/result/microtpc/charge/track/total/study/waveform_mean_covariance/{normal,inclined_x20_y20}/tau50ns/dt25ns/waveform_mean_covariance.root`。
每个文件包含 `covarianceMeanComparison_X`、`covarianceMeanComparison_Y` 两个 2×2 大画布：
上排为减平均波形的协方差/相关矩阵，下排为原 MC 模型残差的协方差/相关矩阵。
图中都不含额外 ADC 噪声，相关系数色标为 [-1,1]，协方差各用独立色标并标明单位。
数值矩阵、均值、本征值、正定性 summary 和来源配置同时保存，子图不重复单独写出。

先用 100 个事例试跑，再对两组分别使用完整的 5000 个训练事例。
复算的原模型协方差与已有结果的最大绝对差不超过 1.82e-12。
已核对无 delta 元数据、训练数、矩阵对称性、相关系数范围、零方差计数、
加 ADC 方差的对角位移、完整/有效子块的 Cholesky 状态及画布保存。
