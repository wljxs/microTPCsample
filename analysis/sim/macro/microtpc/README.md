# microTPC 分析入口

- [track/](track/README.md)：逐条波形重建层位置、径迹拟合、结果比较及位置相位研究。
- [charge/](charge/README.md)：总波形/逐条五层电荷重建及专项研究。
- [posrelation/](posrelation/README.md)：位置相关逐条重建专题（`prepare` → 多方法 → `comparison` → `plot`）。

从项目根目录运行。历史参考配置见 `simulation/config/reference/dlc560/analysis/`，专题配置位于各子目录 `config/`；
结果统一写入 `result/sim/microtpc/`。
历史条件与数值结论归档在 [record](../../../../archive/old/analysis_simulation_record/track_results.md)。

## 物理量与 ROOT 结果

- 代码里的矩阵名对应公式。常用 `H` 表示整形采样矩阵，`A` 表示响应矩阵，`M` 表示电荷重建矩阵。波形、电荷和位置协方差分别用 `Vwave`、`Vcharge`、`Vpos`。定义处写清行列对应的物理量和尺寸，分解中间量按来源和阶段命名，例如 `Uchol` 或 `Awhite`。
- 说明参考波形来自哪批样本、如何归一化。区分 `inputWaveform`、`unitNeTotalResponse` 和 `trainingMeanWaveform`，逐条与总量用成对的 `Strip`、`Total` 命名。关键量首次出现时用 `【定义】` 就近说明，计算有多个阶段时用 `// ===== 1. 阶段名称 =====` 标出。额外通道和 ROOT 分支注明用途及单位。
- 参考平面位置用 `microTPC_pos`，其残差用 `microTPC_posRes`。`residual` 表示残差，`error` 表示估计量的不确定度。位置分辨默认报告偏差、标准差、RMSE 和 Gaussian sigma。分位统计按研究要求另报。
- 说明训练协方差来自 MC 真值残差、观测波形还是拟合残差，明确真值在标定与验证中的用途。逐条求解再求和、先求和再求解等处理分别注明。随机加噪时记录种子及参数。
- Garfield 模拟分析文件用 `garfield_`，理想构造用 `toy_`。`_single` 表示单条独立读出几何。单条件按角度、成形时间和采样间隔归档，跨条件比较放在研究目录顶层。ROOT 文件保存总画布与必要数据树、矩阵，重复子图留在总画布上。

默认验证样本、电子学条件和具体运行入口见 [模拟分析说明](../../README.md)。代码拆分与复用的项目实例见 [科研代码怎么组织](../../../../CODE_PHILOSOPHY.md)。
