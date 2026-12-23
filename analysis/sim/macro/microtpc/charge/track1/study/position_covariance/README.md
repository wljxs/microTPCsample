# 径迹位置相关的电荷残差校正

检验直入射总电荷残差随真实径迹中点 Y 的 U 形偏差。输出独立存放在 `track1/study/position_covariance`。现有逐条和总波形分析入口可继续直接使用。

## 样本与方法

沿用 DLC560 无 delta 直入射和双 20° 样本，两组各有原顺序前 5,000 个训练事例和后 5,000 个验证事例。使用现有 τ=50 ns 预整形、25 ns 间隔、700 ns 窗口和 ADC σ=5 的准备文件。输入总波形、逐条波形和原始模拟树按原事例顺序及事例号核对。两种准备文件各自沿用现有 ADC 模拟方式，总波形加一次噪声，条波形逐条加噪。

固定五层响应 `A`。训练时对每个方向构造波形残差 `r = observed − A × Q_MC`，分别求全局和分组的残差均值 `b`、分母为 `N−1` 的样本协方差 `V`。`r` 使用已加噪的准备波形，`V` 已含噪声涨落。使用仓库的 `StableWhiten` 构造带符号 GLS 的 `M`，电荷按 `Q = M × (observed − b)` 计算。沿用求解器的零方差处理、等价对角缩放和分解检查，无额外正则化。组内不足两条时标记该组，分解异常记录在标定状态中。

- 真实 Y 相位以 3.8 mm 为原点、0.4 mm 为周期，分成四个 0.1 mm 区间，用于诊断位置可知时的效果。真实 Y 也用于验证分相位评分。
- 可观测分组用 Y 条电荷共享比例 `s = 1 − 最大正积分 / 正积分之和`。每条对 28 个有符号采样点积分，保留正积分，采样间隔在比值中约去。没有正积分时记录该方案失败。分组边界取训练序列的三个相邻次序统计量的中点，边界值归入较高的组。直入射边界约为 0.03022、0.10155、0.25678，双 20° 约为 0.63285、0.67623、0.71151。用同一事例的 Y 侧共享比例为 X 和 Y 重建选择各自标定。共享方案在验证求电荷时只读取观测量，验证真值电荷只用于评分。
- 两种分组各比较只换 `b`、只换 `M(V)`、二者都换。原 GLS 与同一批带噪训练残差的全局模型都保留作对照。验证无额外事例筛选。

## 结果

表内为总电荷残差 RMSE，单位为雪崩电子数。每项 X/Y 各有 5,000 个验证事例，全局和局部标定均成功，无无正积分事例或验证失败。

| 模型 | 直入射 X | 直入射 Y | 双 20° X | 双 20° Y |
|---|---:|---:|---:|---:|
| 原 GLS | 507.76 | 503.64 | 194.31 | 187.35 |
| 带噪训练全局模型 | 510.66 | 504.93 | 194.80 | 187.49 |
| 真实 Y，只换均值 | 305.58 | 284.69 | 191.73 | 184.47 |
| 真实 Y，只换协方差 | 517.33 | 511.25 | 195.33 | 188.06 |
| 真实 Y，同时换均值和协方差 | 291.52 | 276.08 | 192.34 | 185.02 |
| Y 条共享，只换均值 | 239.93 | 209.25 | 193.77 | 186.54 |
| Y 条共享，只换协方差 | 521.34 | 512.34 | 197.18 | 188.88 |
| Y 条共享，同时换均值和协方差 | 208.66 | 186.13 | 196.09 | 187.90 |

直入射的改善主要来自扣除条件均值，加入条件协方差继续降低总电荷 RMSE。Y 读出在四个真实 Y 区间的平均残差由约 `+427, −412, −388, +438` 变为 `+25, −29, −21, +32` 个电子。真实 Y 分组校正在 3.9 和 4.1 mm 的分箱边界留下可见跳变，按共享比例分组的曲线在这两个位置连续得多。直入射共享联合校正下，首层 RMSE 约下降 2%，其余四层约上升 0.3% 到 0.7%。双 20° 的共享联合校正使总量 RMSE 略升。当前结果支持直入射总电荷的校正，仅检验了这两批模拟样本及当前电子学设置。

| 条件 | 数值 ROOT | 绘图 ROOT |
|---|---|---|
| 直入射 | [position_covariance.root](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/normal/tau50ns/dt25ns/position_covariance.root) | [position_covariance_plots.root](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/normal/tau50ns/dt25ns/position_covariance_plots.root) |
| 双 20° | [position_covariance.root](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/inclined_x20_y20/tau50ns/dt25ns/position_covariance.root) | [position_covariance_plots.root](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/inclined_x20_y20/tau50ns/dt25ns/position_covariance_plots.root) |

数值文件保存逐事例结果、480 行整体与分相位统计、分组边界和各模型的均值、协方差、重建矩阵、训练计数与状态。绘图文件保存 `total_charge_residual_vs_y` 及两张 `charge_bias_by_y_X/Y`，散点图同一读出方向的纵轴范围一致。

## 运行与核对

从仓库根目录运行。用新输出路径复算，两侧所需准备文件须来自同一事件样本。

```bash
macro=analysis/sim/macro/microtpc/charge/track1/study/position_covariance
input=result/sim/microtpc/charge/track1/data
angle=normal
cond=$angle/tau50ns/dt25ns
sim=simulation_dlc560/result/sampled/raw/tracks/without_delta/$angle/events.root
work=$(mktemp -d /tmp/track1-position.XXXXXX)

root -l -b -q "$macro/garfield_charge_position_covariance_AIinit.C(\"$input/total/$cond/prepared.root\",\"$input/strip/$cond/prepared.root\",\"$sim\",\"$input/total/$cond/gls_signed.root\",\"$work/position_covariance.root\")"
root -l -b -q "$macro/garfield_charge_position_covariance_plot_AIinit.C(\"$work/position_covariance.root\",\"$work/position_covariance_plots.root\")"
```

直入射先用 16 个验证事例做试跑，再跑完整两组。每组 80,000 行验证结果，原 GLS 的 50,000 个逐层电荷与现有结果逐值一致。用验证树独立复算每组 480 行统计，最大绝对差 2.73×10⁻¹² 个电子，容差 10⁻⁹ 个电子。检查 36 个新重建矩阵的 `M × A` 与单位矩阵，最大元素差 7.44×10⁻¹⁵，容差 10⁻¹⁰。重读两组各三张画布，核对散点与分相位点数。

## 观测波形边际协方差

沿用本页两组样本、训练验证划分、五层响应、组别、均值修正与求解器。将 GLS 权重矩阵的输入改为训练总波形的边际协方差 `Cov(observed)`，逐采样点减掉训练观测均值并以 `N−1` 为分母。全局与每个分组分别计算 28×28 矩阵；已加噪的观测直接进入，沿用无额外正则化的白化过程。估计该矩阵只需要观测波形。均值修正仍使用原模拟训练残差均值，因此整个联合方案还包含一次用真值电荷的标定。验证使用原样本，真值电荷用于评分，真实 Y 用于位置诊断组与位置分段汇总。

表内为总电荷 RMSE，单位为雪崩电子数。所谓只换局部权重仍扣全局训练残差均值；局部与全局的区别在于是否按 Sharing 使用各档参数。

| 方法 | 直入射 X | 直入射 Y | 双 20° X | 双 20° Y |
|---|---:|---:|---:|---:|
| 原 GLS | 507.76 | 503.64 | 194.31 | 187.35 |
| 全局边际协方差 | 582.59 | 563.97 | 346.33 | 311.36 |
| Sharing 分组均值 + 全局边际协方差 | 388.06 | 342.93 | 343.93 | 308.81 |
| Sharing 分组边际协方差 + 全局均值 | 711.94 | 669.65 | 463.15 | 467.29 |
| Sharing 分组均值 + 分组边际协方差 | 517.54 | 450.68 | 461.10 | 465.07 |
| 上轮对照，Sharing 分组均值 + 分组残差协方差 | 208.66 | 186.13 | 196.09 | 187.90 |

直入射 Y 侧在四个位置区间的平均偏差，采用分组均值和分组边际协方差后，从约 `+427, −412, −388, +438` 变为 `+14, −42, −16, +81` 个电子。边际协方差在这两组上增加了电荷散布。两种角度各 5,000 个验证事例，全部标定与验证成功。

在上文分析命令最后给第六、第七个参数传入 `0,true`，输出另存为 `position_marginal_covariance.root`。绘图调用方式与上文相同。输出元数据 `covariance_source` 记录协方差口径。

| 条件 | 数值 ROOT | 绘图 ROOT |
|---|---|---|
| 直入射 | [position_marginal_covariance.root](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/normal/tau50ns/dt25ns/position_marginal_covariance.root) | [position_marginal_covariance_plots.root](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/normal/tau50ns/dt25ns/position_marginal_covariance_plots.root) |
| 双 20° | [position_marginal_covariance.root](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/inclined_x20_y20/tau50ns/dt25ns/position_marginal_covariance.root) | [position_marginal_covariance_plots.root](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/inclined_x20_y20/tau50ns/dt25ns/position_marginal_covariance_plots.root) |

先用 16 个验证事例试跑，再完成两组全量验证。逐事例核对训练前后调用的原基线电荷、验证分组和 36 条均值波形，均逐值一致。用长双精度的二阶矩直接复算各组实验条件的全局边际协方差，最大元素差 (1.98×10⁻⁹) ADC²，容差 (10⁻⁸) ADC²。36 个新矩阵的 `M × A` 元素最大误差 (5.11×10⁻¹⁵)，容差 (10⁻¹⁰)。两组各 480 行统计从逐事例数据复算，最大差 (2.28×10⁻¹²) 个电子，容差 (10⁻⁹) 个电子。重读两组各三张画布，核对点数。

## Sharing 分档均值的 NNLS 对照

[NNLS 验证宏](garfield_charge_sharing_nnls_AIinit.C)读取上轮已标定的四档均值、全局边际协方差和验证分档。应用同一组 28 点带噪总波形与固定五层响应。两个 NNLS 方案都先扣所属档的波形残差均值。一个直接求等权 NNLS，另一个用同一个全局边际协方差白化波形和响应，再求 NNLS。沿用 Lawson–Hanson 活跃集求解器，梯度容差下限为 10⁻¹²，迭代上限 10,000。白化沿用等价对角缩放和现有 Cholesky 分解，要求协方差正定，失败单列。真值仅用于本轮评分，已保存的分档均值仍源自模拟真值训练。

原总波形等权 NNLS 和上一轮的分档均值加全局边际 GLS 从其验证结果逐事例读取。各条件两个方向均使用相同的 5,000 个验证事例。表内为总电荷 RMSE，单位为雪崩电子数。

| 方法 | 直入射 X | 直入射 Y | 双 20° X | 双 20° Y |
|---|---:|---:|---:|---:|
| 原等权 NNLS | 546.23 | 519.51 | 199.87 | 190.09 |
| Sharing 分档均值 + 等权 NNLS | 230.48 | 187.85 | 198.69 | 188.96 |
| Sharing 分档均值 + 全局边际 GLS | 388.06 | 342.93 | 343.93 | 308.81 |
| Sharing 分档均值 + 全局边际加权 NNLS | 421.13 | 385.73 | 379.67 | 350.52 |

同用边际协方差时，加入非负约束后两种角度、两个方向的总电荷 RMSE 均上升，五层的单层 RMSE 则均下降。直入射 X/Y 总电荷偏差由约 +2.6/+11.1 个电子升至 +67.5/+75.8 个电子。等权 NNLS 配合分档均值在四组总电荷比较中均最低；其 20 项单层 RMSE 相对原等权 NNLS 均有小幅降低。

| 条件 | 数值 ROOT | 绘图 ROOT |
|---|---|---|
| 直入射 | [position_sharing_nnls.root](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/normal/tau50ns/dt25ns/position_sharing_nnls.root) | [position_sharing_nnls_plots.root](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/normal/tau50ns/dt25ns/position_sharing_nnls_plots.root) |
| 双 20° | [position_sharing_nnls.root](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/inclined_x20_y20/tau50ns/dt25ns/position_sharing_nnls.root) | [position_sharing_nnls_plots.root](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/inclined_x20_y20/tau50ns/dt25ns/position_sharing_nnls_plots.root) |

沿用上文命令中的 `macro`、`input`、`cond` 与临时结果目录 `work`，从仓库根目录运行。

```bash
study=result/sim/microtpc/charge/track1/study/position_covariance
root -l -b -q "$macro/garfield_charge_sharing_nnls_AIinit.C(\"$input/total/$cond/prepared.root\",\"$study/data/$cond/position_marginal_covariance.root\",\"$input/total/$cond/nnls.root\",\"$work/position_sharing_nnls.root\")"
root -l -b -q "$macro/garfield_charge_position_covariance_plot_AIinit.C(\"$work/position_sharing_nnls.root\",\"$work/position_sharing_nnls_plots.root\")"
```

先用 16 个直入射验证事例试跑，再完整运行两组，四种方法均无验证失败。逐层核对原 NNLS 和 GLS 的读入电荷，和原文件逐值相同。独立检查所有新 NNLS 解的最优性条件，最大梯度条件偏差 1.30×10⁻¹¹，容差 10⁻⁸。另用 SciPy 独立复算两组共 128 个求解，电荷最大绝对差 1.80×10⁻⁹ 个电子，容差 10⁻⁶。两组各 240 行统计重算最大差 2.39×10⁻¹² 个电子，容差 10⁻⁹。重读两组各三张画布并核对点数。

## 全局边际协方差与无均值修正

验证时将带噪准备总波形直接传给求解器。协方差仍复用同一批训练观测总波形的全局中心化样本协方差，五层响应、采样、分割和求解条件沿用上节。无均值修正的 GLS 和 NNLS 均无需 Sharing 档位求电荷，保存的 Sharing 和真实位置可用于诊断，真值电荷用于评分。原等权 NNLS 仍从已有结果读取作参考。

表内为总电荷 RMSE，单位为雪崩电子数。

| 求解 | 均值处理 | 直入射 X | 直入射 Y | 双 20° X | 双 20° Y |
|---|---|---:|---:|---:|---:|
| 全局边际 GLS | 不扣均值 | 588.06 | 565.44 | 363.69 | 328.39 |
| 全局边际 GLS | 扣全局残差均值 | 582.59 | 563.97 | 346.33 | 311.36 |
| 全局边际 GLS | 扣 Sharing 档内残差均值 | 388.06 | 342.93 | 343.93 | 308.81 |
| 全局边际加权 NNLS | 不扣均值 | 606.16 | 589.78 | 386.91 | 357.63 |
| 全局边际加权 NNLS | 扣 Sharing 档内残差均值 | 421.13 | 385.73 | 379.67 | 350.52 |
| 等权 NNLS | 不扣均值 | 545.52 | 518.70 | 201.00 | 191.50 |
| 等权 NNLS | 扣 Sharing 档内残差均值 | 230.48 | 187.85 | 198.69 | 188.96 |

直入射 Y 读出的全局边际 GLS 在四个位置区间的平均残差依次约为 `+317, −484, −457, +358` 个电子。不扣均值时两种加权求解均保留明显的条内位置偏差；用全局残差均值仅带来很小的直入射总电荷 RMSE 变化。

在上节 NNLS 分析命令的末尾追加 `0,false` 关闭重建时的均值修正，输出另存为 `position_marginal_no_mean.root`。绘图入口沿用上节。元数据 `subtract_sharing_mean=0` 记录该设置。

| 条件 | 数值 ROOT | 绘图 ROOT |
|---|---|---|
| 直入射 | [position_marginal_no_mean.root](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/normal/tau50ns/dt25ns/position_marginal_no_mean.root) | [position_marginal_no_mean_plots.root](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/normal/tau50ns/dt25ns/position_marginal_no_mean_plots.root) |
| 双 20° | [position_marginal_no_mean.root](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/inclined_x20_y20/tau50ns/dt25ns/position_marginal_no_mean.root) | [position_marginal_no_mean_plots.root](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/inclined_x20_y20/tau50ns/dt25ns/position_marginal_no_mean_plots.root) |

直入射先试跑 16 个验证事例。默认开启均值修正的试跑与上节结果逐值一致。两组全量各 40,000 行，均无失败，所有事例和上节逐值配对，原 NNLS 电荷逐值一致。以原始观测独立核对全部解，GLS 最大梯度误差 2.93×10⁻¹⁵，NNLS 最大最优性条件偏差 1.17×10⁻¹¹，容差为 10⁻⁸。两组各 240 行汇总的最大复算差 2.51×10⁻¹² 个电子，容差 10⁻⁹ 个电子。重读六张画布并核对散点及分相位点数。

## 四档与十档对照

同一批训练和验证事例重新分档。真实 Y 在一个 0.4 mm 条距内分为十个 0.04 mm 的等宽区间，Sharing 按训练样本的十分位点分档，每档恰有 500 个训练事例。各档边际协方差按档内观测波形的均值中心化。全局边际协方差与原四档逐元素一致。全部求解沿用同一批五层模板、噪声、求解器和验证评分，验证样本及状态逐事例配对。额外的三个带符号 GLS 结果关闭重建时的波形均值修正，分别用全局、真实 Y 分档和 Sharing 分档的边际协方差。NNLS 对照仍使用等权或全局边际权重。

| 方法 | 直入射四档 X/Y | 直入射十档 X/Y | 双 20° 四档 X/Y | 双 20° 十档 X/Y |
|---|---:|---:|---:|---:|
| 全局边际 GLS，不扣均值 | 588.06 / 565.44 | 588.06 / 565.44 | 363.69 / 328.39 | 363.69 / 328.39 |
| 真实 Y 分档边际 GLS，不扣均值 | 681.11 / 657.44 | 859.90 / 836.12 | 474.26 / 453.49 | 648.44 / 679.91 |
| Sharing 分档边际 GLS，不扣均值 | 725.72 / 688.57 | 871.47 / 835.86 | 476.47 / 485.35 | 648.01 / 642.46 |
| Sharing 分档均值 + Sharing 分档边际 GLS | 517.54 / 450.68 | 686.04 / 637.47 | 461.10 / 465.07 | 638.45 / 630.00 |
| Sharing 分档均值 + 全局边际 GLS | 388.06 / 342.93 | 378.05 / 330.09 | 343.93 / 308.81 | 343.90 / 308.41 |
| Sharing 分档均值 + 全局边际加权 NNLS | 421.13 / 385.73 | 411.76 / 374.30 | 379.67 / 350.52 | 380.01 / 350.44 |
| Sharing 分档均值 + 等权 NNLS | 230.48 / 187.85 | 206.53 / 159.84 | 198.69 / 188.96 | 198.65 / 188.94 |

表中为总电荷 RMSE，单位为雪崩电子数。十档 Sharing 只换协方差时，直入射 Y 在两个中央真实位置区间的偏差约为 −928、−934 个电子，在最左和最右两档分别约为 +473、+511 个电子。细分局部边际协方差加重了直入射的位置偏差；只细分均值表，直入射总电荷 RMSE 下降。

| 条件 | GLS 数值与画布 | NNLS 数值与画布 |
|---|---|---|
| 直入射 | [ROOT 数值](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/normal/tau50ns/dt25ns/position_marginal_10_groups.root) · [ROOT 画布](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/normal/tau50ns/dt25ns/position_marginal_10_groups_plots.root) | [ROOT 数值](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/normal/tau50ns/dt25ns/position_sharing_nnls_10_groups.root) · [ROOT 画布](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/normal/tau50ns/dt25ns/position_sharing_nnls_10_groups_plots.root) |
| 双 20° | [ROOT 数值](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/inclined_x20_y20/tau50ns/dt25ns/position_marginal_10_groups.root) · [ROOT 画布](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/inclined_x20_y20/tau50ns/dt25ns/position_marginal_10_groups_plots.root) | [ROOT 数值](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/inclined_x20_y20/tau50ns/dt25ns/position_sharing_nnls_10_groups.root) · [ROOT 画布](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/inclined_x20_y20/tau50ns/dt25ns/position_sharing_nnls_10_groups_plots.root) |

复算十档 GLS 时，将首个分析命令最后四个参数设为 `0,true,10,true`。改用 `0,true,4,true` 可复算表中的四档无均值 GLS 对照。NNLS 入口从新的 GLS 数值 ROOT 读取分档元数据，仍沿用上节调用方式。绘图按结果内的档数取均值点。

先试跑 16 个直入射验证事例，再完整运行两组。原四档 GLS 的逐事例结果复算逐值一致，四档和十档的全局协方差及无均值全局结果逐值一致。每组十档 GLS 110,000 行、NNLS 40,000 行，均无失败。检查十档 GLS 的 84 个重建矩阵，最大 `M × A` 元素误差 5.42×10⁻¹⁵，容差 10⁻¹⁰。对十档 NNLS 的所有新解核对最优性条件，最大偏差 1.14×10⁻¹¹，容差 10⁻⁸。从逐事例结果复算各汇总，最大差 2.73×10⁻¹² 个电子，容差 10⁻⁹。重读两类输出的散点图和分档均值画布，点数一致。

## 只更换第 0 层的 Y 相位模板

用十档正式单电子模板检查响应矩阵本身能解释多少位置偏差。比较固定五层响应与只替换 `tier0` 响应的带符号 GLS。两者都用同一份全局边际协方差（前 5,000 条含噪总波形各自中心化，分母 N−1），直接拟合后 5,000 条验证观测。波形在 τ=50 ns 预整形后每 25 ns 取样，保留原 ADC 噪声，两种拟合均不扣波形残差均值。响应的单位为 ADC/雪崩电子数，沿用固定响应的幅度比例和 Y 极性。其余四层保持原响应。白化沿用 `StableWhiten`，无额外正则化或事例筛选。

直入射发射 Y 用模拟径迹中点坐标，以 0.80 mm 为原点对 0.40 mm 取模，和单电子模板的发射区间一一对应。旧位置汇总采用 3.80 mm 为原点，两种图的相位原点相差半条距。真实 Y 用于本轮诊断选档，五层真实雪崩电子数只用于验证评分。各档模型需要实验可测的选档量才能用于实测。

| 电荷 RMSE（雪崩电子数） | 固定响应 X / Y | 换第 0 层响应 X / Y |
|---|---:|---:|
| 第 0 层 | 538.81 / 538.33 | 516.45 / 514.99 |
| 第 1 层 | 968.18 / 962.48 | 969.04 / 963.40 |
| 第 2 层 | 1054.52 / 1054.83 | 1055.10 / 1055.22 |
| 第 3 层 | 932.80 / 931.34 | 933.07 / 931.58 |
| 第 4 层 | 539.83 / 549.53 | 539.92 / 549.58 |
| 总电荷 | 588.06 / 565.44 | 507.40 / 477.58 |

总电荷 RMSE 在 X/Y 分别下降 13.7% / 15.5%。Y 侧总电荷偏差在两端档从约 −728 个电子缩至 −537 / −541，中间两档从 +462 / +443 缩至 +335 / +321，位置依赖仍明显。

- [数值 ROOT](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/normal/tau50ns/dt25ns/tier0_phase_response.root)
- [绘图 ROOT](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/normal/tau50ns/dt25ns/tier0_phase_response_plots.root) 中的 `charge_bias_by_y_X`、`charge_bias_by_y_Y` 各有五层及总电荷的分档偏差。

分析和绘图命令从仓库根目录执行，使用新输出路径。

```bash
macro=analysis/sim/macro/microtpc/charge/track1/study/position_covariance
track1=result/sim/microtpc/charge/track1
study=$track1/study/position_covariance
cond=normal/tau50ns/dt25ns
sim=simulation_dlc560/result/sampled/raw
work=$(mktemp -d /tmp/tier0-phase.XXXXXX)
root -l -b -q "$macro/garfield_charge_tier0_phase_AIinit.C(\"$track1/data/total/$cond/prepared.root\",\"$study/data/$cond/position_marginal_10_groups.root\",\"$sim/tracks/without_delta/normal/events.root\",\"$sim/templates/y0_phase/tier0\",\"$work/tier0_phase_response.root\")"
root -l -b -q "$macro/garfield_charge_tier0_phase_plot_AIinit.C(\"$work/tier0_phase_response.root\",\"$work/tier0_phase_response_plots.root\")"
```

先试跑 16 个验证事例，再完成全量。22 个重建矩阵均通过 `M × A = I` 的 10⁻¹⁰ 绝对容差检查。两种方法和两个读出方向合计 20,000 条验证记录，均成功。固定响应的 50,000 个逐层电荷与十档研究中全局边际 GLS 不扣均值的结果逐值一致。核对原始径迹起点和中点 Y 相同，逐事例复算档号。独立重算 264 行汇总，最大差 1.59×10⁻¹² 个电子，容差 10⁻⁹ 个电子。重读两张画布，核对 24 条曲线各有十个点。

## 从首层波形平移构造每档五层响应

[独立模板宏](garfield_charge_phase_templates_AIinit.C)读取正式的十档 `y0_binN/mean_total/mean_total0.root`。对每档、每种读出方向，取首层的每雪崩电子整形响应，沿用 4200 的 ADC 缩放、Y 极性和 25 ns 采样。矩阵 `A(g)` 的第 `layer` 列向后移 `layer` 个 ADC 样点，对应 0、25、50、75、100 ns。窗口前端补零，超出 0–675 ns 窗口的尾部自然截去。该模型把层间变化近似为时延。模板生成只读取正式单电子模板与发射 Y 档边界，不读取径迹事例。

[模板 ROOT](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/normal/tau50ns/dt25ns/tier0_shifted_phase_templates.root) 保存 `A_X_0` 至 `A_X_9` 和 `A_Y_0` 至 `A_Y_9`。每个矩阵为 28 个采样点 × 5 层，单位为 ADC/雪崩电子。ROOT 中的 `injection_y_edges_mm`、`phase_origin_mm` 和 `pitch_mm` 供下游确定档号，`sample_times_ns` 和 `layer_delays_ns` 分别给出行与列对应的时间。

```bash
macro=analysis/sim/macro/microtpc/charge/track1/study/position_covariance
templates=simulation_dlc560/result/sampled/raw/templates/y0_phase/tier0
work=$(mktemp -d /tmp/charge-phase-templates.XXXXXX)
root -l -b -q "$macro/garfield_charge_phase_templates_AIinit.C(\"$templates\",\"$work/tier0_shifted_phase_templates.root\")"
```

从输入 ROOT 的整形单位波形直接取值复核 20 个矩阵的 2,800 个元素，逐值一致。各档第一列也与上一节试验逐值一致。核对了采样时刻、延迟和 Y 档边界。本次完成模板生成与数值核对。

### 五层平移响应的电荷验证

沿用只替换首层试验的 5,000 个直入射验证事例、全局观测波形边际协方差和带符号 GLS，三个方案都不扣均值。新方案直接读取已保存的 `A(g)`，用同一真值 Y 档号选择完整响应。真值电荷只用于评分。各方案均无额外筛选，前两项与上轮逐事例完全一致。

| 电荷 RMSE（雪崩电子数） | 固定模板 X / Y | 只换首层 X / Y | 五层平移 X / Y |
|---|---:|---:|---:|
| 第 0 层 | 538.81 / 538.33 | 516.45 / 514.99 | 486.58 / 485.19 |
| 第 1 层 | 968.18 / 962.48 | 969.04 / 963.40 | 910.74 / 904.62 |
| 第 2 层 | 1054.52 / 1054.83 | 1055.10 / 1055.22 | 1007.99 / 1000.81 |
| 第 3 层 | 932.80 / 931.34 | 933.07 / 931.58 | 935.63 / 936.80 |
| 第 4 层 | 539.83 / 549.53 | 539.92 / 549.58 | 598.25 / 595.14 |
| 总电荷 | 588.06 / 565.44 | 507.40 / 477.58 | 416.97 / 376.45 |

相对固定模板，五层平移的 X/Y 总电荷 RMSE 下降 29.1% / 33.4%。Y 侧十档中最大的总电荷绝对偏差从 728 降到 208 个电子。两端档偏差由约 −728 变为 +208 / +51 个电子，中央两档由 +462 / +443 变为 −134 / −120。第 4 层的 RMSE 增加，且本轮仍用模拟 Y 选档。

沿用本页前段的 [分析宏](garfield_charge_tier0_phase_AIinit.C)，在输出路径后加 `0,"<模板 ROOT 路径>"` 即可加入第三种响应。原 [绘图宏](garfield_charge_tier0_phase_plot_AIinit.C)可读取两方案或三方案的结果。

- [三方案数值 ROOT](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/normal/tau50ns/dt25ns/tier0_shifted_phase_comparison.root)
- [三方案绘图 ROOT](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/normal/tau50ns/dt25ns/tier0_shifted_phase_comparison_plots.root)

先试跑 16 个验证事例，再用全量验证。三种模型共 30,000 条重建记录，均成功。逐值配对已有两种方法的 20,000 条验证记录及档号。独立重算 396 行汇总和 42 个 `M × A`，最大绝对差分别为 2.16×10⁻¹² 个电子和 4.2×10⁻¹⁵，容差为 10⁻⁹ 个电子和 10⁻¹⁰。重读两张画布，36 条曲线各有十个点。

## 五层逐层模拟的 Y 分档响应

各 Y 档的第 0 列沿用此前每档 10,000 条的首层模板。第 1–4 列取各层各档 2,000 条成功单电子事例的全条平均单位响应，振幅、Y 极性、25 ns 采样与原分析一致。所有列使用模拟给出的时间轴。对照包含固定模板、只换首层、五层平移和五层逐层模拟。四种方法共用直入射的 5,000 条验证事例、全局波形边际协方差及不扣均值的带符号 GLS。真值 Y 只用于选档，真值电荷只用于评分。

```bash
macro=analysis/sim/macro/microtpc/charge/track1/study/position_covariance
track1=result/sim/microtpc/charge/track1
data=$track1/study/position_covariance/data/normal/tau50ns/dt25ns
sim=simulation_dlc560/result/sampled/raw
phase=$sim/templates/y0_phase
work=$(mktemp -d /tmp/independent-phase.XXXXXX)
root -l -b -q "$macro/garfield_charge_phase_templates_AIinit.C(\"$phase/tier0\",\"$work/independent_layer_phase_templates.root\",\"$phase/layers1_4_2000\")"
root -l -b -q "$macro/garfield_charge_tier0_phase_AIinit.C(\"$track1/data/total/normal/tau50ns/dt25ns/prepared.root\",\"$data/position_marginal_10_groups.root\",\"$sim/tracks/without_delta/normal/events.root\",\"$phase/tier0\",\"$work/independent_layer_phase_comparison.root\",0,\"$data/tier0_shifted_phase_templates.root\",\"$work/independent_layer_phase_templates.root\")"
root -l -b -q "$macro/garfield_charge_tier0_phase_plot_AIinit.C(\"$work/independent_layer_phase_comparison.root\",\"$work/independent_layer_phase_comparison_plots.root\")"
```

| 层 | 平移平均偏差 X / Y | 逐层模拟平均偏差 X / Y | 平移 RMSE X / Y | 逐层模拟 RMSE X / Y |
|---|---:|---:|---:|---:|
| 0 | +24.94 / +25.85 | +48.19 / +50.97 | 486.58 / 485.19 | 515.62 / 514.34 |
| 1 | +134.25 / +140.58 | −151.41 / −143.81 | 910.74 / 904.62 | 960.30 / 951.69 |
| 2 | −242.60 / −239.04 | +157.76 / +172.09 | 1007.99 / 1000.81 | 1045.44 / 1045.77 |
| 3 | +378.33 / +382.99 | −157.15 / −145.26 | 935.63 / 936.80 | 923.63 / 921.18 |
| 4 | −352.18 / −351.41 | −7.00 / −8.89 | 598.25 / 595.14 | 538.96 / 544.41 |
| 总电荷 | −57.27 / −41.03 | −109.60 / −74.90 | 416.97 / 376.45 | 431.73 / 366.49 |

单位为雪崩电子数。逐层模拟消除了平移结果中第 3 层高估与第 4 层低估达三百多个电子的配对偏差。相对平移模板，Y 侧最大分档总电荷绝对偏差由 207.6 降至 118.3 个电子，十档偏差均为负值，整体偏差由 −41.03 变为 −74.90。X 侧同样出现更平坦的分档曲线，最大绝对偏差由 178.9 降至 137.0 个电子，整体偏差由 −57.27 变为 −109.60。逐层模拟是在固定全局权重下的真值位置诊断。

- [逐层响应矩阵 ROOT](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/normal/tau50ns/dt25ns/independent_layer_phase_templates.root)
- [四方案数值 ROOT](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/normal/tau50ns/dt25ns/independent_layer_phase_comparison.root)
- [四方案绘图 ROOT](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/normal/tau50ns/dt25ns/independent_layer_phase_comparison_plots.root) 中绿色曲线为逐层模拟。

先用 16 条事例试跑，再完成 40,000 条重建，均成功。独立核对第 1–4 层矩阵元素来自各层各档模板，共 2,240 个元素逐值一致。前三个方案的 30,000 条验证记录与前一轮逐值相同。重算 528 行统计和 62 个 `M × A`，最大绝对差分别为 2.16×10⁻¹² 个电子和 4.2×10⁻¹⁵，容差为 10⁻⁹ 个电子和 10⁻¹⁰。重读两张画布，48 条曲线各包含十个 Y 档。

[逐事例散点 ROOT](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/normal/tau50ns/dt25ns/independent_layer_phase_scatter.root) 中，`tier0_charge_residual_vs_y` 至 `tier4_charge_residual_vs_y` 各对应一层，`total_charge_residual_vs_y` 对应总电荷。横轴为真实径迹中点 Y（mm），纵轴为重建减真值的雪崩电子数。每张画布上排为 X 读出、下排为 Y 读出，四列依次为固定响应、只换首层、五层平移、逐层模拟。每张画布八个面板共用横纵坐标范围，每个面板 5,000 个成功事例。由 [散点绘图宏](garfield_charge_phase_scatter_AIinit.C) 从四方案数值 ROOT 生成，重读六张画布，将 240,000 个点与验证树逐值核对。

### 用原版 GLS 的残差协方差重建

四方案响应和验证样本保持一致，只把权重换成原版总电荷 GLS 准备文件的 `Vwave_X/Y`，其中模型残差协方差已经加过一次 ADC 方差。按各自的 `A(g)` 和新权重重新计算 `M(g)`，两组均不扣波形残差均值。运行上节分析命令时把第二个参数换成与第一个相同的总波形准备文件。

逐层模拟方案的中间区间为 3.96–4.04 mm，两端合并 3.80–3.84 mm 和 4.16–4.20 mm。分别用区间内残差的样本标准差衡量散点宽度，单位为雪崩电子数。中间和两端分别包含 921、1,080 个事例。

| 读出与权重 | 中间标准差 | 两端标准差 | 全体总电荷 RMSE |
|---|---:|---:|---:|
| X 全局波形边际协方差 | 569.64 | 312.61 | 431.73 |
| X 原版 GLS 残差协方差 | 216.37 | 161.92 | 212.34 |
| Y 全局波形边际协方差 | 484.14 | 265.69 | 366.49 |
| Y 原版 GLS 残差协方差 | 181.71 | 121.13 | 178.27 |

原边际权重下，Y 侧各层残差方差之和在中间与两端分别约为 342 万和 337 万电子²。误差互相抵消的协方差项在中间较弱。按已知独立 ADC 噪声 σ=5 和总电荷 GLS 权重传播，Y 侧只由 ADC 贡献的标准差在中间／两端为 332／217 个电子，换权重后为 72／57 个电子。

先试跑 16 条，再验证全部 5,000 个事例。配对核对四套响应和 40,000 条记录。固定响应下的 `M` 与原版 GLS 的 `M` 逐值一致，各方案 `M × A` 最大绝对误差 3.8×10⁻¹⁵，容差 10⁻¹⁰。独立复算统计最大绝对差 1.93×10⁻¹² 个电子，容差 10⁻⁹。

- [原 GLS 权重数值 ROOT](../../../../../../result/microtpc/charge/track1/study/position_covariance/data/normal/tau50ns/dt25ns/independent_layer_phase_residual_covariance.root)
- [原 GLS 权重四方案散点](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/normal/tau50ns/dt25ns/independent_layer_phase_residual_covariance_scatter.root)
- [两种权重同坐标散点对照](../../../../../../result/microtpc/charge/track1/study/position_covariance/plot/normal/tau50ns/dt25ns/independent_layer_phase_weight_comparison_scatter.root) 只比较逐层模拟模板。上排 X、下排 Y，左列用全局波形边际协方差，右列用原 GLS 残差协方差。六张画布的 120,000 个点与验证树逐值一致。
