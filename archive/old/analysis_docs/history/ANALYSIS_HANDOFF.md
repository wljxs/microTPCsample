# 模拟数据定义与协方差重建验证

## 研究问题

如何使模拟真值、模板层中心与重建径迹使用一致的单位、采样和数据定义，避免把坐标或模板不一致解释成探测器分辨率？

## simulation 输出的单位

simulation 内部和 JSONC 配置中的长度仍使用 cm，写入 ROOT 文件的长度统一使用
mm。时间使用 ns，能量使用 eV，斜率无量纲。

`events.root` 中已经改为 mm 的量包括：

- `tree`：`bx`、`by`、`track_x0`、`track_y0`、`track_mid_x`、
  `track_mid_y`；
- `tree2`：`xe1`、`ye1`、`ze1`；
- `tree3`：`xe0`、`ye0`、`ze0`；
- `simulation_metadata`：`gap`、`pitch`、`tierLower`、`tierUpper`、
  `tierCenter`。

`kx` 和 `ky` 不需要乘 10。读取 simulation ROOT 文件时应检查顶层的
`lengthUnit`，当前值为 `mm`。

## metadata 和动态参数

几何及采样参数从 `events.root/simulation_metadata` 读取：

- `nStrips`
- `pitch`
- `gap`
- `tierLower`
- `tierUpper`
- `tierCenter`
- `simulationSampleInterval`
- `electronicsSampleInterval`
- `totalTime`

层数使用 `tierCenter.size()`，不要固定为 5。电子属于哪一层，应使用相应的
`tierLower[tier]` 和 `tierUpper[tier]` 判断。最后一层的上边界可以包含等号。

`pitch` 已经移入 simulation JSONC。配置中的单位是 cm，metadata 中的单位是
mm，analysis 里不要再固定写成 `0.04 cm` 或 `0.4 mm`。

## 模板和矩阵文件

- `tiers/tierN.root/templateZ` 的单位是 mm。
- `mean/meanN.root/templateZ` 的单位是 mm。
- `matrix.root/matrix_tree` 的层位置分支名是 `templateZ`，单位是 mm。
- 旧分支名 `template_z_mm` 已不再由当前 simulation 流程生成。
- tier、mean 和 matrix 文件均写有 `lengthUnit = "mm"`。
- 实验专用矩阵位于 `simulation/result/experiment_apv25/matrix.root`；其中的
  `templateZ` 来自 `experiment.C` 使用 Garfield 气体和电场推导的层中心，`t` 保存
  模板时间轴。
- `DeconvAnalysisScript` 从矩阵条目数设置 `cuts.n_tier`，从 `templateZ` 设置
  `cuts.z_vec`，并在矩阵 `t` 时间轴上线性插值到可配置的实验电子学采样间隔；
  不要求内部模拟采样间隔与实验采样间隔为固定整数比。
- `AnalyzeWaveformFeatures` 已接收采样间隔参数；实验脚本中的 t0、延迟换算和波形
  横轴不再固定写成25 ns。

响应矩阵的层数应使用 `matrix_tree->GetEntries()`，并与
`simulation_metadata.tierCenter.size()` 核对。每条矩阵记录的 `templateZ` 应与
对应的 `tierCenter` 核对。

## 重建与统计定义

- 聚类阶段计算逐层电荷与位置；径迹拟合在独立阶段完成。
- `ClusterDeconv.pos`、`chargeposition` 使用 strip 编号；拟合前转换成 mm。
- `ClusterDeconv.z_vec` 和径迹截距使用 mm；斜率为无量纲 mm/mm。
- 标定半样本相对 MC 真值估计逐层偏差和协方差，验证半样本比较 L/Q 对角误差与完整协方差拟合。
- 协方差每个元素使用对应两层共同有效的事例；不同层对的样本数可能不同，应与矩阵一起解释。
- 噪声在降采样、幅度缩放和极性统一后、NNLS 前加入；标定与验证均使用相同噪声条件。结果需记录 X/Y 噪声及随机种子。

## 历史验证结果（2026-09-11）

2026-09-11 使用 `clusterMinTierCharge = 3` 和 `minCovarianceTiers = 3` 重新运行：

- `GarfieldAnalysis2` 和 `GarfieldAnalysis3` 均正常结束；
- `clusterResiduals` 和 `deconvClusters` 各有 19999 条记录；
- X 协方差使用 4999 个 calibration cluster，各元素的共同有效事例数为
  4360--4998；
- Y 协方差使用 5000 个 calibration cluster，各元素的共同有效事例数为
  4986--4999；
- `GarfieldAnalysis3` 写入 1000 个逐事例径迹比较画布。

协方差的每个元素使用对应两层都有效的事例统计，因此不要求一个 cluster 的全部
层都建立成功。cluster 只需满足至少三层有电荷。

## 结论与限制

统一单位和层定义是比较位置、角度残差的前提。原初电子层计数、波形反卷积电荷和径迹位置是不同的观测量，不能混为同一种真值。
本节计数对应当时的数据和筛选，不表示所有后续样本都具有相同有效率。
矩阵实现迁移的独立验证见 [ROOT 矩阵说明](../ROOT_MATRIX_MIGRATION.md)。
