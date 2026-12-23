# 五层电荷分析改版

从项目根目录运行。逐条准备沿用原 [track](../track/README.md) 配置。各入口显式接收输出文件路径，已有同名结果时会报错。

## 逐条波形的独立方法入口

沿用[单电子分析](../singleelectron/README.md#样本准备与分析的接点)里上游保存观测和训练标定、下游读取它们求解的组织方式。准备只跑一次。输出的 `observations` 每事例一行，保存原事例顺序、训练标记、条号、方向和按原始条顺序展开的含噪 ADC 波形。训练标定保存中心条单位响应 `A_X/Y`、模型残差协方差及加 ADC 方差后的 `Vwave_X/Y`、每条残差均值。条与事例的训练真值仍沿用原电荷定义，五层事件真值参与训练标定和验证评分。

| 入口 | 读取与产物 |
|---|---|
| [准备](data/strip/garfield_strip_charge_prepare_AIinit.C) | 读原逐条分析配置，写共用的逐条波形和训练标定。 |
| [GLS signed](data/strip/gls_signed/garfield_strip_charge_gls_signed_AIinit.C) | 逐条用固定 `M` 求五层带符号电荷，再按方向相加。 |
| [GLS clipped](data/strip/gls_clipped/garfield_strip_charge_gls_clipped_AIinit.C) | 每条先从固定 `M` 求出五层电荷，逐层截零后再相加。 |
| [NNLS](data/strip/nnls/garfield_strip_charge_nnls_AIinit.C) | 逐条用原 Lawson–Hanson 等权非负求解。 |
| [GLSNNLS](data/strip/glsnnls/garfield_strip_charge_glsnnls_AIinit.C) | 按方向缓存训练协方差的白化分解，再逐条非负求解。 |
| [积分](data/strip/integral/garfield_strip_charge_integral_AIinit.C) | 对同方向条波形求和，依配置扣均值，计算有符号矩形积分并由训练事例标定总电荷。 |
| [峰值](data/strip/peak/garfield_strip_charge_peak_AIinit.C) | 同样先求和再修正，取采样最大值并由训练事例标定总电荷。 |

六个方法各在 `data/strip/` 下有自己的子目录。每个方法的 `.C` 直接写读入、事例计算和输出。ROOT 对象按上游文件约定直接用 `TFile::Get` 读取。五层重建共用[验证统计代码](data/strip/StripChargeStatistics_AIinit.h)。

例如，只运行 GLSNNLS 和积分：

```bash
macros=analysis/sim/macro/microtpc/charge/track1/data/strip
config=已有逐条配置.json
work=$(mktemp -d /tmp/track1-methods.XXXXXX)
root -l -b -q "$macros/garfield_strip_charge_prepare_AIinit.C(\"$config\",\"$work/prepared.root\")"
root -l -b -q "$macros/glsnnls/garfield_strip_charge_glsnnls_AIinit.C(\"$work/prepared.root\",\"$work/glsnnls.root\")"
root -l -b -q "$macros/integral/garfield_strip_charge_integral_AIinit.C(\"$work/prepared.root\",\"$work/integral.root\")"
```

四个五层方法各保存自己的 `strip_charges`、`charges`、验证统计 `summary` 和协方差。积分、峰值各保存 X/Y 标定系数与独立验证的逐事件总电荷。由训练数据决定标定，由验证事件真值计算评分。准备配置里的 `useGLSNNLS` 由各方法入口的显式选择取代。

拆分验证使用 DLC560 无 delta 直入射和双 20° 输入，各取 128 事例，前 64 条训练、后 64 条验证，τ=50 ns、ADC 间隔 25 ns、窗口 700 ns、每条 ADC σ=5，扣训练均值并使用同一批噪声。四个五层方法的逐条电荷、事件电荷、求解状态和分层统计与联合入口对应方法逐值一致，残差及真值、重建电荷协方差通过 `1e-10 × max(1, 原矩阵的 Frobenius 范数)` 对照。积分、峰值的训练系数及验证观测量、总电荷与从旧结果复算的值逐值一致。

## 比较独立方法

[逐条数值比较](data/strip/garfield_strip_charge_methods_comparison_AIinit.C)接收同一逐条准备文件派生的任意两个或更多不同方法。保留准备文件供比较入口核对验证事例号和 MC 真值。总电荷用本次所有方法共同成功的事例，分层用本次五层方法共同成功的事例，X/Y 各自配对。总电荷先逐事例相加，再计算残差。

```bash
plot=analysis/sim/macro/microtpc/charge/track1/plot/strip
root -l -b -q "$macros/garfield_strip_charge_methods_comparison_AIinit.C({\"$work/glsnnls.root\",\"$work/integral.root\"},\"$work/comparison.root\")"
root -l -b -q "$plot/garfield_strip_charge_methods_plot_AIinit.C(\"$work/comparison.root\",\"$work/summary_charge_plots.root\")"
```

比较文件中的 `coverage` 保存各方法的验证数、有结果数、成功数以及总量和分层的配对数。`paired_charges` 保存比较用的逐事例数值。`summary` 保存偏差、样本标准差、RMSE 和 Gaussian 核心拟合的参数、误差与状态，`layer=-1` 表示总电荷，`quantity=0/1` 分别表示电子数和仅对正真值计算的相对残差。`residual_lines` 保存残差对真值和对重建值的无权直线拟合。`status=-1` 表示样本不足或横轴无变化。

[汇总绘图](plot/strip/garfield_strip_charge_methods_plot_AIinit.C)每次读取一种条件的比较文件。X/Y 各画电荷谱和绝对残差谱。每张画布沿用旧版的 3×2 布局，同一格叠加各方法，五个物理层共用坐标和分箱，总电荷单独定范围。电荷谱叠加配对样本的 MC，残差谱沿用已保存的 Gaussian 核心拟合。直入射和双 20° 各输出自己的 ROOT 文件。

```bash
plot=analysis/sim/macro/microtpc/charge/track1/plot/strip
data=result/sim/microtpc/charge/track1/data/strip
work=$(mktemp -d /tmp/track1-summary.XXXXXX)
root -l -b -q "$plot/garfield_strip_charge_methods_plot_AIinit.C(\"$data/normal/tau50ns/dt25ns/comparison.root\",\"$work/normal_summary_charge_plots.root\")"
root -l -b -q "$plot/garfield_strip_charge_methods_plot_AIinit.C(\"$data/inclined_x20_y20/tau50ns/dt25ns/comparison.root\",\"$work/inclined_summary_charge_plots.root\")"
```

### 各方法单独绘图

[单方法绘图](plot/strip/garfield_strip_charge_method_plot_AIinit.C)直接读取一个方法的 ROOT 结果及其关联的准备文件。五层方法各自生成五层和总电荷谱、绝对和相对残差谱、二维残差图、协方差和相关矩阵以及 X/Y 电荷对照。积分和峰值各自生成总电荷谱和残差图。画图使用该方法的成功验证事例，汇总使用所选方法的共同成功事例。第三个参数传同批 `summary_charge_plots.root`，电荷谱和绝对残差谱就复用汇总图对应格子的 bin 边界。省略时沿用[旧版绘图实现](../track/GarfieldChargeDrawing_AIinit.h)按单方法估计坐标范围的做法。

单方法文件中的 `charge_residual_vs_track_y_X` 和 `charge_residual_vs_track_y_Y` 展示电荷残差与真值径迹中点 Y 的关系。横轴取原模拟树的 `track_mid_y`，单位 mm，按事例号匹配。纵轴为该读出方向的 `Qreco−QMC`，每个点对应一个成功的验证事例。五层方法各画五层和总电荷，积分和峰值各画总电荷。原模拟树需保存 `track_mid_y`。

```bash
plot=analysis/sim/macro/microtpc/charge/track1/plot/strip
sample=result/sim/microtpc/charge/track1/data/strip/preview/normal/tau50ns/dt25ns
work=$(mktemp -d /tmp/track1-plots.XXXXXX)
root -l -b -q "$plot/garfield_strip_charge_methods_plot_AIinit.C(\"$sample/comparison.root\",\"$work/summary_charge_plots.root\")"
root -l -b -q "$plot/garfield_strip_charge_method_plot_AIinit.C(\"$sample/glsnnls.root\",\"$work/glsnnls_plots.root\",\"$work/summary_charge_plots.root\")"
```

小样本的数值结果存入 `data/strip/`，包括准备文件、六个方法结果和数值比较。画布存入 `plot/strip/`，包括六份单方法图和一份 `summary_charge_plots.root`。

| 条件 | 数值结果 | 绘图结果 |
|---|---|---|
| 直入射 | [data](../../../../result/microtpc/charge/track1/data/strip/preview/normal/tau50ns/dt25ns) | [plot](../../../../result/microtpc/charge/track1/plot/strip/preview/normal/tau50ns/dt25ns) |
| 双 20° | [data](../../../../result/microtpc/charge/track1/data/strip/preview/inclined_x20_y20/tau50ns/dt25ns) | [plot](../../../../result/microtpc/charge/track1/plot/strip/preview/inclined_x20_y20/tau50ns/dt25ns) |

每个条件有 64 个验证事例。五层方法各 13 张画布，积分、峰值各 8 张。两组均验证了画布重读，原直入射联合绘图入口的 28 张画布和 72 行统计也通过回归检查。

## 5000 个验证事例的完整逐条结果

直入射和双 20° 各用 DLC560 无 delta 样本的 10000 个事例，前 5000 训练、后 5000 验证。沿用原逐条配置的 50 ns 预整形波形、25 ns 采样、每条 ADC σ=5、随机种子和训练残差均值修正。六个独立方法在每个方向均成功覆盖 5000 个验证事例。

| 条件 | 数值比较 | 旧版布局汇总 |
|---|---|---|
| 直入射 | [comparison.root](../../../../result/microtpc/charge/track1/data/strip/normal/tau50ns/dt25ns/comparison.root) | [summary_charge_plots.root](../../../../result/microtpc/charge/track1/plot/strip/normal/tau50ns/dt25ns/summary_charge_plots.root) |
| 双 20° | [comparison.root](../../../../result/microtpc/charge/track1/data/strip/inclined_x20_y20/tau50ns/dt25ns/comparison.root) | [summary_charge_plots.root](../../../../result/microtpc/charge/track1/plot/strip/inclined_x20_y20/tau50ns/dt25ns/summary_charge_plots.root) |

每组输出八份数值 ROOT 文件和七份绘图 ROOT 文件。与旧版共有的 GLS signed、GLS clipped 和无权 NNLS，每组 72 行统计的样本数、偏差、样本标准差和 RMSE 逐值一致。新结果中 GLSNNLS 在直入射 X/Y 的五层和双 20° X/Y 的首末层合计 14 项单层条件下 RMSE 最低。总电荷按电子数 RMSE 比较，直入射 X 由 GLS signed 最低，其余三个条件由积分最低。

## 总波形分析

[总波形准备](data/total/garfield_total_charge_prepare_AIinit.C)先按 X/Y 方向合并条波形，再整形采样并对每个方向的总波形加一次 ADC 噪声。训练使用全条单位响应和事件五层 MC 电荷，输出总波形残差均值、协方差及含噪观测。准备文件的 `observations` 每个事例一行，带有 `observed_X/Y`、五层真值和训练标记。

| 方法入口 | 输出 |
|---|---|
| [GLS signed](data/total/gls_signed/garfield_total_charge_gls_signed_AIinit.C) | 每个方向的五层带符号电荷。 |
| [GLS clipped](data/total/gls_clipped/garfield_total_charge_gls_clipped_AIinit.C) | 用总波形求得五层电荷后逐层截零。 |
| [NNLS](data/total/nnls/garfield_total_charge_nnls_AIinit.C) | 在总波形上做无权非负最小二乘。 |
| [积分](data/total/integral/garfield_total_charge_integral_AIinit.C) | 总波形的矩形积分，经训练换算为事件总电荷。 |
| [峰值](data/total/peak/garfield_total_charge_peak_AIinit.C) | 总波形最大采样值，经训练换算为事件总电荷。 |

[总波形数值比较](data/total/garfield_total_charge_methods_comparison_AIinit.C)读取同一总波形准备文件派生的独立方法结果，按事例号和 X/Y 方向配对。逐条和总波形各有自己的准备与比较入口，使用各自的观测格式，并共用[拟合计算](data/ChargeComparisonFits_AIinit.h)。绘图仍共用上文的入口，单方法图读各自的电荷 ROOT，汇总图读该流程的比较 ROOT。比如复算直入射的 GLS signed 和积分：

```bash
base=analysis/sim/macro/microtpc/charge/track1
config=simulation_dlc560/config/analysis/charge/total/normal/tau50ns/dt25ns/garfield_total_charge_analysis_AIinit.json
work=$(mktemp -d /tmp/track1-total.XXXXXX)
root -l -b -q "$base/data/total/garfield_total_charge_prepare_AIinit.C(\"$config\",\"$work/data/prepared.root\")"
root -l -b -q "$base/data/total/gls_signed/garfield_total_charge_gls_signed_AIinit.C(\"$work/data/prepared.root\",\"$work/data/gls_signed.root\")"
root -l -b -q "$base/data/total/integral/garfield_total_charge_integral_AIinit.C(\"$work/data/prepared.root\",\"$work/data/integral.root\")"
root -l -b -q "$base/data/total/garfield_total_charge_methods_comparison_AIinit.C({\"$work/data/gls_signed.root\",\"$work/data/integral.root\"},\"$work/data/comparison.root\")"
root -l -b -q "$base/plot/strip/garfield_strip_charge_methods_plot_AIinit.C(\"$work/data/comparison.root\",\"$work/plot/summary_charge_plots.root\")"
root -l -b -q "$base/plot/strip/garfield_strip_charge_method_plot_AIinit.C(\"$work/data/gls_signed.root\",\"$work/plot/gls_signed_plots.root\",\"$work/plot/summary_charge_plots.root\")"
```

完整样本沿用旧总波形配置。直入射和双 20° 各 5000 个训练、5000 个验证事例，50 ns 预整形、25 ns 采样，总波形 ADC σ=5，扣除训练残差均值。三个五层方法的电荷、残差、求解状态和统计树与旧版逐值一致，三类电荷协方差通过 Frobenius 范数容差对照。积分和峰值的逐事例电荷及标定系数与旧观测按原公式复算的结果逐值一致。另用直入射预整形、双 20° 原始波形各 128 事例验证了小样本链。

| 条件 | 数值结果 | 单方法图 | 旧版布局汇总 |
|---|---|---|---|
| 直入射 | [data](../../../../result/microtpc/charge/track1/data/total/normal/tau50ns/dt25ns) | [plot](../../../../result/microtpc/charge/track1/plot/total/normal/tau50ns/dt25ns) | [summary_charge_plots.root](../../../../result/microtpc/charge/track1/plot/total/normal/tau50ns/dt25ns/summary_charge_plots.root) |
| 双 20° | [data](../../../../result/microtpc/charge/track1/data/total/inclined_x20_y20/tau50ns/dt25ns) | [plot](../../../../result/microtpc/charge/track1/plot/total/inclined_x20_y20/tau50ns/dt25ns) | [summary_charge_plots.root](../../../../result/microtpc/charge/track1/plot/total/inclined_x20_y20/tau50ns/dt25ns/summary_charge_plots.root) |

五种方法在每组 X/Y 各配对 5000 个验证事例。总电荷绝对 RMSE 在四个条件里均以 GLS signed 最低。分层 RMSE 的 20 个方向、角度和层组合中，NNLS 最低 14 次，GLS clipped 最低 6 次。

## 早期验证记录

- 使用仓库已有 DLC560 无 delta 直入射和双 20° 样本，各取前 128 事例，64 训练、64 验证。共用样本库模板，τ=50 ns、采样间隔 25 ns、窗口 700 ns、ADC σ=5，新旧入口使用相同的种子和训练均值修正。逐条与事件电荷、求解状态及统计树按绝对容差 `1e-10` 加相对容差 `1e-12` 核对，有限值最大绝对差为 0。每个条件下六种方向与方法组合的电荷残差协方差均通过 Frobenius 范数检查，容差为 `1e-10 × max(1, 原矩阵的 Frobenius 范数)`。直入射无权 NNLS 对照的有限值最大绝对差也为 0。
- 当时对联合入口的白化缓存做了原始波形小样本计时。同一 ROOT 进程内预热后交替运行，各平均四次，计时含文件读写。加权重建的 CPU 时间在直入射约由 0.108 s 降至 0.068 s，在双 20° 约由 0.198 s 降至 0.103 s。
