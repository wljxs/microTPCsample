# 五层电荷分析

| 文件 | 作用 |
|---|---|
| `garfield_total_charge_analysis.C` | 先合并条波形，再重建五层电荷；全条单位响应 |
| `garfield_strip_charge_analysis.C` | 各条独立重建后逐层相加；中心条单位响应 |
| `garfield_charge_draw.C` | 共用电荷谱、残差、协方差及积分/峰值总电荷对比 |
| `garfield_comparison.C` | 不同电子学、入射条件的比较 |
| `garfield_comparison_test.C` | 直入射与双20°的专门比较，输入为扣均值比较summary |
| `study/garfield_charge_mean_comparison.C` | 读取已有结果，比较扣波形平均残差前后 |
| `study/garfield_charge_xy_combination_study.C` | X/Y电荷组合及其协方差研究 |
| `study/garfield_strip_residual_integral_AIinit.C` | 平均残差与积分电荷关系，以及条件均值修正的独立验证 |
| `study/garfield_strip_residual_shape_AIinit.C` | X/Y独立检验固定残差形状乘随电荷变化幅度的近似 |
| `study/garfield_individual_strip_residual_AIinit.C` | 按初始源条归组雪崩量，逐条计算中心模板残差并检查事件加和 |
| `study/garfield_individual_strip_residual_shape_AIinit.C` | 单条积分电荷分组的平均残差及归一化形状，独立训练和验证 |
| `study/garfield_individual_strip_quintic_correction_AIinit.C` | 训练单条五次幅度模型，独立验证波形修正与逐条电荷重建 |
| `study/garfield_total_waveform_residual_shape_AIinit.C` | 全条响应的总波形残差分组图及积分电荷—幅度关系，不除条数 |
| `study/garfield_waveform_mean_covariance_AIinit.C` | 直接减平均波形的协方差，与原 MC 模型残差协方差及正定性对照 |
| `study/test/` | 尚待确认的邻条响应、非负性及固定矩阵试验 |

从项目根目录运行；输入为五层、140点、5 ns原始模拟波形。X/Y分别处理，幅度缩放和Y极性按配置/源码约定。
电荷及MC真值单位为雪崩电子数，残差定义为重建减真值。前半训练、后半验证；随机噪声种子由配置指定。
逐条输出的MC真值是事件逐层总电子数，不虚构每条MC真值。

主流程的研究量是每个方向的五层电荷向量，单位为雪崩电子数；全事例总电荷是五层之和的标量。
总波形宏先按方向叠加原始条波形，再整形、采样、加噪和求解；逐条宏先对每条独立完成这些步骤，
再将同一方法的五层重建电荷逐层相加。截零和非负求解均在各自求解阶段完成，不能交换求解与求和顺序。

三个方法共用同一批含噪观测及配置指定的训练残差均值修正：

| 方法 | 求解与约束 | 输出 |
|---|---|---|
| `GLS_signed` | 使用训练协方差构建 `M`，直接计算 `M*y`，允许负电荷 | 五层电荷向量 |
| `GLS_clipped` | 将同一 `GLS_signed` 结果逐层截零 | 五层非负电荷向量 |
| `NNLS` / `GLSNNLS` | 独立执行非负最小二乘；逐条宏可配置协方差加权 | 五层非负电荷向量 |

`H` 为 `Nsample×140` 的整形采样矩阵，`A` 为 `Nsample×5` 的单位电子响应，`M` 为 `5×Nsample` 的 GLS 重建矩阵。
`Vwave` 为 `Nsample×Nsample` 的训练模型残差协方差加 ADC 方差；输出的 `VchargeRes` 是独立验证样本中
重建电荷减 MC 真值的层间协方差。两者分别描述波形模型与电荷重建，不由残差 Gaussian 拟合得到。

绘图宏另用训练事件标定积分、峰值到总电荷的换算系数，再在验证事件上统计；这两种方法不提供逐层电荷。
Gaussian 核心拟合与残差—电荷直线拟合用于评价重建结果，不参与上述标定或修改重建电荷。
总电荷残差逐事件形成后再统计、拟合，以保留层间关联；不能将各层标准差或 Gaussian sigma 直接相加。

逐条宏默认使用无权NNLS。配置 `useGLSNNLS=true` 时方法2改为协方差加权非负GLS，图中标为GLS NNLS。
目前Vwave仍为事件总波形模型残差协方差复用于单条的近似，不能当作实测单条协方差。

```cpp
.L analysis/sim/macro/microtpc/charge/track/garfield_strip_charge_analysis.C
garfield_strip_charge_analysis("<config.json>");
.L analysis/sim/macro/microtpc/charge/track/garfield_charge_draw.C
garfield_charge_draw("result/sim/microtpc/charge/track/study/waveform_mean_comparison_strip/original/normal/tau50ns/dt25ns/normal_n1_tau50_25ns.root");
```

上例用于复现既有含delta电子的研究，不是新代码的默认测试样本；新验证条件遵守项目主README。
默认总波形配置位于 `config/microtpc/charge/track/total/normal/tau50ns/dt25ns/garfield_total_charge_analysis.json`，详细输入要求在函数开头。
该配置已启用 `subtractWaveResidualMean=true`：仅用训练样本估计平均波形残差，再从各方法的重建输入中扣除。
同目录 `garfield_total_charge_analysis_original.json` 保留不扣均值的对照；两者输出文件名不同。
本次直入射、不含delta电子的5000训练/5000验证结果见
[扣除前后比较](../../../../record/charge/total/normal/tau50ns/dt25ns/waveform_mean_subtraction.md)。
同条件逐条重建再叠加的配置单独放在 `config/microtpc/charge/track/strip/normal/tau50ns/dt25ns/`，对照配置为 `garfield_strip_charge_analysis_original.json` 和
`garfield_strip_charge_analysis_wave_residual_mean.json`；结果见
[逐条叠加扣均值比较](../../../../record/charge/strip/normal/tau50ns/dt25ns/strip_waveform_mean_subtraction.md)。
运行会写配置指定的结果，整理目录不自动执行这些命令。

X/Y组合输入需位于 `result/microtpc/charge/track/` 内，结果自动放到
`study/xy_charge_combination_strip/` 或 `_total/`；通过源文件是否含 `strip_charges` 区分，保留源条件层级。
扣均值比较宏显式接收原始目录、校正目录和输出路径。

逐条残差与积分电荷诊断读取 `strip/` 下已有分析结果，默认以未扣均值波形定义积分电荷，
仅训练样本标定积分换算系数和逐时间点条件均值，验证样本比较不修正、固定均值和按电荷修正。
默认另存 `residual_integral_correction.root`，保留首次诊断文件。运行：

```cpp
.L analysis/sim/macro/microtpc/charge/track/study/garfield_strip_residual_integral_AIinit.C
garfield_strip_residual_integral_AIinit();
```

[直入射残差与积分电荷关系](../../../../record/charge/strip/study/residual_integral/normal/tau50ns/dt25ns/residual_integral.md)。
[按积分电荷修正的验证统计](../../../../record/charge/strip/study/residual_integral/normal/tau50ns/dt25ns/residual_integral_correction.md)。
[分电荷组归一化残差形状检验](../../../../record/charge/strip/study/residual_integral/normal/tau50ns/dt25ns/residual_shape.md)，
结果保存在同条件研究目录的 `residual_shape.root`，只诊断波形形状，尚未用于电荷重建。
[单条波形残差诊断](../../../../record/charge/strip/study/residual_integral/normal/tau50ns/dt25ns/individual_strip_residual.md)
保存在 `individual_strip_residual.root`；初始源条电荷不等于读出条收集电子数，零初始源条标签不能直接解释为纯感应信号。
其中 `individual_strip_residual_vs_integral` 为单条残差时间均值与同一条积分电荷的二维图，
`individual_strip_conditional_waveforms` 为按该条积分电荷分组的残差波形；X/Y及源条标签分别统计。
[单条分组平均残差与归一化四格图](../../../../record/charge/strip/study/residual_integral/normal/tau50ns/dt25ns/individual_strip_shape.md)
保存在 `individual_strip_shape.root` 的 `residual_shape_comparison`，分组使用每条自己的积分电荷。
当前按筛选后的训练电荷分为12个等频组，X/Y分别确定边界；验证样本沿用训练边界。
同一文件的 `amplitude_vs_integral_charge` 单独保存X/Y的Q与残差形状投影幅度图，
当前对12个分组均值作五次描述性GLS拟合，保留组间事件相关协方差；图内标注六个参数、误差及chi2/ndf，仅保留Q>=0。
[五次单条修正试验](../../../../record/charge/strip/study/residual_integral/normal/tau50ns/dt25ns/quintic_strip_correction.md)
另存 `quintic_strip_correction.root`：仅训练事件确定修正模型，保留原A/M和无权NNLS，三种方案使用同一批Q>=0条观测。
[全条响应总波形残差图](../../../../record/charge/total/study/residual_integral/normal/tau50ns/dt25ns/total_waveform_residual_shape.md)
另存在 `charge/track/total/study/residual_integral/normal/tau50ns/dt25ns/total_waveform_residual_shape.root`，与逐条求和后除条数的残差图区分。
[无delta双20度斜入射总波形图](../../../../record/charge/total/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/total_waveform_residual_shape.md)
沿用相同模板和电子学，结果放在对应 `inclined_x20_y20/tau50ns/dt25ns/`，与历史含delta研究分开。
总波形幅度宏当前采用二次拟合并另存 `total_waveform_residual_shape_quadratic.root`；
直入射和双20度的二次对照均已生成，原五次结果保留；
[统一二次拟合记录](../../../../record/charge/total/study/residual_integral/quadratic_fit_comparison.md)汇总四个方向/条件的参数及chi2/ndf。
[单条双20度斜入射分析](../../../../record/charge/strip/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/individual_strip_shape.md)
已补齐同样的12组残差、归一化形状及Q—幅度图；斜入射另存二次对照 `individual_strip_shape_quadratic.root`，旧五次保留。
单条形状宏第4个参数 `amplitudeDegree=2` 指定二次，默认5保持直入射原结果。
第5个参数 `minIntegralCharge` 指定训练/验证共用的单条积分电荷下限，单位为电子等效，默认0。
当前单条斜入射先用200，结果另存 `individual_strip_shape_quadratic_qmin200ne.root`，
依据和筛选量见[Q下限选择](../../../../record/charge/strip/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/individual_strip_qmin.md)。
[其他条件的Q下限扫描](../../../../record/charge/qmin_comparison.md)补充直入射单条200/700对照及两组总波形训练扫描；总波形无需追加200下限，直入射单条Y仍存在形状差异。
[总波形/单条、直入射/斜入射总索引](../../../../record/charge/residual_shape_overview.md)集中列出四种主结果。

[结果与生成代码索引](../../../../record/charge_results.md)。
[研究条件和历史结论](../../../../record/charge/history.md)保留旧流程的有用记录，历史路径不表示当前仍有相应产物。

跨条件Q—残差幅度汇总图可用以下宏重新生成（只排版，沿用源统计与拟合）：

```cpp
.L analysis/sim/macro/microtpc/charge/track/study/garfield_charge_correlation_comparison_AIinit.C
garfield_charge_correlation_comparison_AIinit();
```

结果为`charge/track/study/residual_integral_comparison/correlation_comparison.root`，含总波形、单条及直入射单条下限对照三张四格画布。

[成形25 ns、采样5 ns对照](../../../../record/charge/electronics_tau25ns_dt5ns.md)补充四种情况的新相关图、残差波形和独立验证电荷统计，结果另存`tau25ns/dt5ns/`。

## 抽样库分析

入口统一放在 [`../study/sample_library/`](../study/sample_library/README.md)，现已合并为信号相关统计、参考与残差、修正与验证、PCA四个宏。峰值与积分共用一次读取，残差参考在一个入口内构建；每个入口集中输出一个ROOT。运行顺序和数据说明见该目录README。

当前使用τ=50 ns、采样25 ns和邻条有符号积分比>1%的筛选；X/Y与各条独立。直接均值对照的总体及分电荷组图中，棒为事件标准差；其他诊断的SEM另有说明。平均偏差B与事件协方差分开评价。

[完整逐条重建的残差影响优化](../../../../record/charge/strip/study/residual_reconstruction_optimization/summary.md)：独立入口`study/garfield_strip_residual_reconstruction_optimization_AIinit.C`，直入射/双20°斜入射各5000事件训练、5000验证，固定同批含噪观测。比较原模型、单改协方差、全条归一化响应并重新训练均值/协方差，均逐条求解后相加；推荐候选GLSNNLS的总RMSE在四组方向/角度下减小34%–83%。未叠加抽样库MC-ne模板扣除，未改变默认重建。结果位于`strip/study/residual_reconstruction_optimization/角度/tau50ns/dt25ns/`。
