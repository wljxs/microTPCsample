# 单条与双条模拟分析

## 研究问题

独立单条读出改变条间距后，有效通道数、波形总量及径迹位置/角度误差如何变化？本节是 100 事例的小样本检查。

> 数值对应本文所列样本与条件；结论的适用范围见各节说明。

本文保留最初的 100 事例检查结果。已完成的正式运行见
[10000 事例比较](SINGLE_COMPARISON_10000.md)，包含相同统计量模板和 5000/5000 校准、验证划分。

## 入口和结果目录

两个入口保持相同的反卷积、聚类、校准和拟合步骤，几何读取独立：

| 数据 | 源文件 | 可执行文件 | 结果目录 |
|---|---|---|---|
| `simulation/` 双条通道 | `src/simualtion/garfield/garfield_track_analysis.C` | `GarfieldAnalysis2` | `result/simulation/` |
| `comsolunit2/` 单条读出 | `src/simualtion/garfield/garfield_track_analysis_single.C` | `GarfieldAnalysis2Single` | `result/single/` |

双条入口读 `pitch`，X/Y 均为 0.4 mm，通道中心偏移为 0.2 mm。
单条入口读 `pitchX/pitchY` 和各自偏移，X 为 0.2/0.1 mm，Y 为 0.4/0.2 mm。
入口选错会在写输出之前报错。单条入口还检查矩阵与事例的条间距一致。

单条配置采用 `config/garfield_analysis2_single_<name>.jsonc` 命名。
两个入口输出中附有 `readoutGeometry`、`inputFile`、`matrixFile`、
`analyzedEvents` 和 `calibrationEvents`，便于追溯。

## 本次比较条件

- 双条输入：`simulation/result/apv25_experiment_shaper_y20_x0/events.root` 的前100个事例。
- 单条输入：`comsolunit2/result/smoke/events.root` 的100个事例。
- 各用对应目录中的 `matrix.root`；没有交叉使用另一几何的模板。
- 都是 Y 方向20°、X 方向0°入射；相同气体、漂移场和混合成形配置。
- 波形间隔5 ns，电子学采样25 ns，总窗口700 ns，五层模板。
- 分析设置相同：`waveformScale=4200`、`clusterMinTierCharge=3`、
  `minCovarianceTiers=3`；前50个事例用于偏差/协方差校准，后50个用于拟合验证。
- 两套数据是独立的随机模拟样本，同号事件不代表同一条物理径迹。

比较结果：

- 双条：[garfield_track_analysis_compare100.root](../result/simulation/garfield_track_analysis/garfield_track_analysis_compare100.root)
- 单条：[garfield_analysis2_single_compare100.root](../result/single/garfield_analysis2_single/garfield_analysis2_single_compare100.root)
- 数值：[metrics.csv](../../analysis_simulation/result/comparison/comparison_single/metrics.csv)
- ROOT画布与平均波形：[comparison.root](../../analysis_simulation/result/comparison/comparison_single/comparison.root)

## 初步差异

有效通道定义：该通道波形的绝对峰值超过同一事例、同一方向最大通道绝对峰值的1%。
这是比较时统一采用的描述指标，不替代反卷积的选条条件。

| 指标，100事例平均 | 双条 | 单条 |
|---|---:|---:|
| X 有效通道数 | 2.83 | 6.32 |
| Y 有效通道数 | 5.56 | 5.54 |
| X 成形波形总积分 | 22.6618 | 24.9814 |
| Y 成形波形总积分 | 23.2750 | 25.2289 |

积分为每个方向所有条的成形波形之和，再对100事例取平均；单位为原始波形数值×ns，
未乘分析中的4200，Y已反转符号。
单条样本的 X/Y 积分均值分别高约10.24%和8.39%，不能仅归因于条数变化：
两套抽样库及随机样本不同，且新流程统一了模板与事例的分数时间延迟处理。

下表只统计各自50个验证事例。位置是漂移区中点处的重建减真值；
SD为未分箱残差的样本标准差，分母为 `N-1`，不是高斯拟合的分辨率。

| 拟合 | 方向 | 双条位置偏差/μm | 单条位置偏差/μm | 双条位置SD/μm | 单条位置SD/μm |
|---|---|---:|---:|---:|---:|
| method=0，对角协方差 | X | 2.91 | −5.17 | 36.57 | 28.75 |
| method=0，对角协方差 | Y | 4.58 | −0.78 | 29.62 | 36.21 |
| method=1，完整协方差 | X | 9.91 | −3.90 | 45.01 | 35.76 |
| method=1，完整协方差 | Y | 5.75 | 6.89 | 37.66 | 41.45 |

| 拟合 | 方向 | 双条角度残差SD/° | 单条角度残差SD/° |
|---|---|---:|---:|
| method=0 | X | 1.148 | 1.212 |
| method=0 | Y | 1.449 | 1.574 |
| method=1 | X | 1.265 | 1.334 |
| method=1 | Y | 1.569 | 1.244 |

当前观察：X独立读出后，有效通道数明显增多；Y通道数基本不变。
这个小样本中X中心位置残差更窄，但X角度残差并未同时变小；Y也没有一致改善。
因此不能概括为单条方案在所有指标上更好。

## 统计限制和后续比较

双条各层模板有效事例数为9985、9979、9986、9986、9982；
单条各层仅100、99、100、100、100。拟合协方差也仅由前50个事例估计。
当前比较完成了入口、几何和链路检查，不能据此给出最终性能结论。

后续已运行单条10000事例及相同统计量的模板，并保持角度、选条条件和
校准/验证划分一致；结果见 [10000 事例报告](SINGLE_COMPARISON_10000.md)。
