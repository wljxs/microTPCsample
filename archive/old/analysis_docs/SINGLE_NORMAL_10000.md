# 单条直入射 10000 事例：analysis10 诊断

## 研究问题

直入射下的条内相位、电荷共享与位置量化如何影响分辨率，独立验证中的相位修正能改善多少？

> 数值对应本文所列样本与条件；结论的适用范围见各节说明。

已完成 X/Y 均为 0° 的单条模拟、模板、analysis2 重建和 analysis10 相位诊断，并用已有双条直入射数据作对照。
观察到 Y 方向仍明显偏向条中心，残差随真实条内相位变化；X 单条层比例明显降低，但仍有周期性响应，不能说量化影响完全消失。
在相同的多条层验证径迹上，相位修正明显改善 Y 位置残差，X 位置变化很小。

## 数据与入口

- 新模拟：`comsolunit2/result/apv25_experiment_shaper_xy_normal/events.root`，10000 个事例。逐事例检查 `kx=ky=0`。
- 新矩阵：同目录的 `matrix.root`，五层各尝试 10000 次模板漂移，共保存 49911 个模板。
- 分析入口：`src/simualtion/garfield/garfield_track_analysis_single.C`、`src/simualtion/garfield/garfield_position_correction_single.C`。
- 单条 analysis2：[ROOT](../result/single/garfield_analysis2_single/garfield_analysis2_single_apv25_experiment_shaper_xy_normal.root)。
- 单条 analysis10：[ROOT](../result/single/garfield_position_correction_single/garfield_position_correction_single_apv25_experiment_shaper_xy_normal.root)、[日志](../result/single/garfield_position_correction_single/garfield_position_correction_single_apv25_experiment_shaper_xy_normal.log)。
- 单条图片：目录。
- 双条输入：`simulation/result/apv25_experiment_shaper_xy_normal/events.root`，已有的 10000 事例。
- 双条直入射目录无独立矩阵，沿用其原配置的 `simulation/result/apv25_experiment_shaper_x20_y0/matrix.root`；analysis2 的层位置匹配检查通过。模板是按层独立漂移生成，不是带入射角的整条径迹。
- 双条结果：[analysis2](../result/simulation/garfield_track_analysis/garfield_track_analysis_compare10000_normal.root)、[analysis10](../result/simulation/garfield_position_correction/garfield_position_correction_compare10000_normal.root)。
- 两套各按输入顺序前 5000 事例校准、后 5000 验证。旧双条 event 编号为 110000–119999，单条为 0–9999；校验按真实 event 列表确定划分。
- X 条间距为单条 0.2 mm、双条 0.4 mm；Y 都为 0.4 mm。两套各在一个条周期内均匀抽样，物理采样宽度随条间距变化。

新模拟共产生 279031 个原初电子，成功漂移 278544 个，其中 34 个终点超出库覆盖范围而被跳过（约 0.0122%）；空分箱为 0，实际抽样 278510 个响应。
径迹事件循环耗时 1756.85 s（约 29.3 分钟），此外还有模板和分析耗时。

## 未作相位修正的径迹结果

以下使用 analysis2 验证集全部成功拟合径迹。SD 为未分箱残差样本标准差（N−1），不是高斯核心宽度。
method=0 为对角协方差拟合，method=1 为完整协方差拟合。

| 方法 | 方向 | 双条/单条拟合数 | 双条位置 SD/μm | 单条位置 SD/μm | 双条角度 SD/° | 单条角度 SD/° |
|---|---|---:|---:|---:|---:|---:|
| 0 | X | 4999/5000 | 35.65 | 28.71 | 1.313 | 1.128 |
| 0 | Y | 5000/4999 | 47.09 | 45.93 | 0.810 | 0.885 |
| 1 | X | 4999/5000 | 47.97 | 36.59 | 1.712 | 1.293 |
| 1 | Y | 5000/4999 | 48.78 | 48.48 | 1.411 | 1.468 |

这次直入射中 X 位置残差明显收窄，Y 位置残差与旧方案接近，不能直接沿用此前 Y 20° 样本中“Y 变宽”的结论。两套库及部分波形处理不同，比较结果描述完整流程，不能全部归因于条间距。

## 单条层和条内相位

有效条定义：该条的正重建电荷超过本层正总电荷的 1%；仅一条满足时记为单条层。
下表使用所有可诊断层记录，包括校准集和验证集；各层因无效重建而有不同的有效数，完整计数见 CSV。层号 0–4 对应从靠近读出端到较远的层中心。

| 层号 | 双条 X 单条层比例 | 单条 X 单条层比例 | 双条 Y 单条层比例 | 单条 Y 单条层比例 |
|---:|---:|---:|---:|---:|
| 0 | 3.16% | 0.22% | 34.80% | 34.09% |
| 1 | 5.40% | 2.54% | 30.52% | 33.08% |
| 2 | 8.51% | 0.34% | 23.60% | 24.61% |
| 3 | 48.21% | 19.14% | 38.02% | 35.54% |
| 4 | 6.70% | 0.04% | 5.79% | 7.35% |

X 的有效电荷共享条数增多，单条层比例整体降低；但 tier 3 仍有 19.14%，值得单独关注。
Y 的 tier 0–3 单条层比例约 25%–36%，重建相位在条中心明显堆积。若位置被锁定在某一条中心，残差会随真实相位呈负斜率；图中的负斜向密集带与这一效应一致。
这支持条内响应和电荷共享是 Y 残差的重要来源，但不能把带有尾部和多条层混合的分布直接当作纯均匀分布。
X 相位图也有周期结构，与 Y 的中心堆积形态不同。

## 相位修正：比较相同的验证径迹

沿用原 analysis10：只用校准集的多条层，按重建相位的正负两侧分别拟合三次多项式。
X 拟合排除 |重建相位/pitch|<0.05，Y 仅排除恰好位于条中心的点；这些选择未针对新样本重新调参。
剔除单条层后重新拟合径迹，再与相位修正后的拟合比较；修正前后 event/type/method 键集合已验证完全一致。
单条 X 保留 5000 个验证事例，Y 保留 4032 个（占全部 5000 验证事例的 80.64%）。修正结果不代表全部 Y 事例的性能。
修正后偏差/协方差估计使用五层均为多条层的校准径迹：X 3732 个、Y 1273 个。

| 方法 | 方向 | 相同验证径迹数 | 修正前位置 SD/μm | 修正后位置 SD/μm | 修正前角度 SD/° | 修正后角度 SD/° |
|---|---|---:|---:|---:|---:|---:|
| 0 | X | 5000 | 29.56 | 29.73 | 1.143 | 1.124 |
| 0 | Y | 4032 | 48.15 | 20.73 | 1.070 | 0.790 |
| 1 | X | 5000 | 35.85 | 35.06 | 1.269 | 1.229 |
| 1 | Y | 4032 | 46.44 | 26.09 | 1.202 | 0.869 |

Y 对角拟合的位置 SD 从 48.15 降至 20.73 μm，完整协方差拟合从 46.44 降至 26.09 μm。
X 位置 SD 则为 29.56→29.73 μm、35.85→35.06 μm，改善有限。
作为对照，旧双条相同筛选后的 Y 位置 SD 为 48.92→20.07 μm、46.85→25.10 μm，说明 Y 的相位效应在旧方案也存在。
相位修正使用模拟真值训练并在独立模拟验证集检查；应用到实验时仍需相应标定，不能直接把这些数值当作实验分辨率。

原程序图注/日志中的 RMS 来自直方图，σ_G 是高斯核心拟合；本报告 SD 从逐径迹记录计算并包含尾部。两种口径不混用，个别角度尾部可能落在图的范围之外。

## 数据记录与一致性检查

- [track_metrics.csv](../../analysis_simulation/result/comparison/comparison_single_normal_10000/track_metrics.csv)：三种阶段的未分箱位置/角度均值和 SD。
- [quantizationSummary.csv](../../analysis_simulation/result/comparison/comparison_single_normal_10000/quantizationSummary.csv)：逐层单条比例、电荷共享和相位相关性。
- [recoPhaseCorrectionSummary.csv](../../analysis_simulation/result/comparison/comparison_single_normal_10000/recoPhaseCorrectionSummary.csv)：逐层修正前后直方图 RMS 和高斯核心宽度。
- [phaseCorrectedTrackSummary.csv](../../analysis_simulation/result/comparison/comparison_single_normal_10000/phaseCorrectedTrackSummary.csv)：原程序径迹修正摘要。
- [middlePositionPhaseSummary.csv](../../analysis_simulation/result/comparison/comparison_single_normal_10000/middlePositionPhaseSummary.csv)：中点残差对真实相位的回归摘要。

已验证：10000 个事例和全部 49911 个模板逐波形检查、五层矩阵平均值、单条重建 X=10000/Y=9999 条记录的几何、两套真实斜率、方向独立的相位范围，以及验证集键和修正前后样本一致性。
新入口修正了原 analysis10 从首条记录取一个全局 pitch/offset 的假设；逐层物理相位图、中点相位图和多条层中点相位分别使用所属方向的几何。
旧 `garfield_position_correction.C` 保持原样。单条入口会在写输出前拒绝双条或非直入射数据。
