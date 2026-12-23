# 对应条等积分残差的训练模板扣除验证

> 合并接口更新：本文数值、ROOT路径及旧参数布局保留作历史条件说明；当前四个入口及运行顺序见[统一分析说明](../../../../../../../macro/microtpc/charge/study/sample_library/README.md)。旧的分步命令已撤下，新运行输出到`cut_1percent/merged/`。

评价更新（2026-10-29）：用户明确主指标为不分电荷组的同条总体平均残差，并要求统计不确定度。[完整评价记录](residual_evaluation.md)已补齐。本文原分组均值尺度只作辅助；虽然部分范围内结果改善，但包含未修正尾部的整批正ne总体B反而增大，不能据原表认定总体修正有效。

本次在“每条自己的训练平均形状、按该条积分缩放”的基础上，实际训练平均残差模板，并在独立验证记录上逐点扣除。
宏：`analysis_simulation/macro/microtpc/charge/study/sample_library/garfield_sample_library_correction_validation_AIinit.C`，当前默认已切换到本定义。
输出目录：`analysis_simulation/result/microtpc/charge/study/sample_library_residual/tau50ns/dt25ns/cut_1percent/equal_integral_own/template_subtraction/`。
X/Y分别为`library_residual_correction_X.root`和`library_residual_correction_Y.root`。

## 训练和验证

固定参考来自`equal_integral_own/library_equal_integral_own_X/Y.root`中的`training_channel_mean_reference`。
这些是每根条通过cut的正ne偶数来源记录的平均波形，已独立从原始库核对；Y已翻转为主正极性。
初始残差为`r_k=S_k-(I_k/I_mean_k)*mean_k`，完整28点、25 ns矩形积分。
固定参考在修正前后不变，不再重新改变形状。

tau50 ns、dt25 ns、700 ns窗口，无噪声。邻条独立`I_neighbor/I_center>1%`，无C条件；中心和X两条之间组合不施加此cut。
偶数source_entry、ne>0训练平均残差，奇数来源独立验证，同一来源的多条不跨集合。
沿用既有训练ne的六个分位区间，各条用自身组平均ne作节点。
每组逐采样点求平均残差b_g(t)，在验证事件的ne处对相邻训练节点线性插值，再扣除`r_after=r_before-b_hat(t,ne)`。
对应的信号修正为`S_after=S_before-b_hat`，不再对修正后信号重新求alpha或迭代参考。

本次是受控可行性试验：初始参考缩放不依赖MC ne，但残差模板的选择和插值仍依赖MC ne。
节点范围约ne=24..270；范围外不外推，低端、高端和ne0保持原残差，单独计数。
主画布和下表仅比较同一批节点范围内的正ne验证事件，覆盖约85%–86%的各条正ne保留样本。
模板、cut、分组和插值方法均未根据本次验证结果调整。

## 同样本结果

平均残差尺度为六组验证均值按计数加权的RMS。逐事件RMS计算25..675 ns的27点，不将t0恒零计入归一化。

|通道|范围内事件数|平均残差尺度，扣前→扣后|平均残差尺度降低|逐事件RMS，扣前→扣后|
|---|---:|---:|---:|---:|
|X中心|35899|8.63398e-6 → 3.40300e-6|60.6%|3.00035e-4 → 2.99898e-4|
|X左邻|35622|7.73166e-6 → 8.81666e-7|88.6%|4.61048e-5 → 4.54409e-5|
|X右邻|35639|7.72345e-6 → 8.35588e-7|89.2%|4.59673e-5 → 4.53028e-5|
|X两条之间左|35899|1.18300e-5 → 1.01514e-5|14.2%|7.00233e-4 → 7.00202e-4|
|X两条之间右|35899|6.35381e-6 → 1.09858e-5|-72.9%|7.05137e-4 → 7.05195e-4|
|Y中心|35899|1.02775e-5 → 3.96460e-6|61.4%|2.88089e-4 → 2.87927e-4|
|Y左邻|13069|1.77116e-6 → 1.80192e-6|-1.7%|6.81164e-5 → 6.81181e-5|
|Y右邻|13098|1.73639e-6 → 9.24416e-7|46.8%|6.54065e-5 → 6.53852e-5|

中心条和X中心组合邻条的平均偏差减小明显；Y右邻有一定改善，Y左邻基本不变。
X两条之间右侧的平均残差反而增大，不能把本方案视为所有条统一有效的正式修正。
逐事件RMS大多几乎不变，X中心组合左右邻约降低1.4%；改善主要是平均偏差。
Y左邻的1.7%变化是此次样本效果量，不作为显著退化的结论。

初始残差逐条积分近零，训练组平均残差及其线性插值也近零，所以本次扣除保持观测积分至数值精度。
这只说明完整窗口积分保持，不保证任何后续电荷求解器的重建结果不变。

## ROOT查看

- `corrected_mean_residual_X_all_charge_groups`或`corrected_mean_residual_Y_all_charge_groups`：每个pad固定同一根条，只画一条扣除后的总体平均残差及SEM，不再按电荷分组，不与别的条相加。沿用实际执行插值扣除的范围内验证事件。
- `all_charge_group_mean`：每根条修正前/后的总体均值与SEM，version0/1分别为前/后。总体均值按逐事件计算，等价于六组均值按事件数加权；总体SEM由原二阶矩合并，包含组间差异，不能直接平均六组SEM。
- `training_residual_templates`：各条六个训练平均残差及SEM。
- `channel_N_mean_residual_comparison`：左扣前、右扣后，相同范围内验证事件、相同纵轴；六条曲线按训练ne分组。
- channel0/1/2为中心/左邻/右邻，X的3/4为两条之间左右侧。
- `validation_corrections`：逐事件前后28点残差、ne、来源、范围类别及残差积分。
- `validation_group_means`：分组均值和SEM；`mean_residual_metrics`：平均残差尺度。
- `correction_metrics`：范围内、低端、高端、ne0、全部正ne的计数及逐事件RMS。
- `training_templates`：训练节点、计数、平均残差及SEM。
- `fixed_channel_mean_reference`：固定对应条平均波形；H及训练分组边界集中保存。

均值SEM仅反映验证波动，未加入训练参考和残差模板估计的不确定度；没有据此进行联合显著性判断。

## 验证

先每区20条检查，再全库运行。独立核对正ne验证事件的初始残差与上一版对应条等积分结果一致。
逐条检验节点插值、范围外和ne0原值保持、前后积分、组均值/SEM、逐事件RMS和组均值尺度。
另外从原始正ne偶数来源训练记录重算八路六组平均残差与SEM，以核对训练/验证隔离及1%cut。
全部48组模板及SEM与独立计算一致；修正前后残差积分最大绝对值为X7.48e-15、Y3.89e-15。
重开检查X左邻、Y左右邻前后画布，前后坐标范围相同，未保存重复子图。
总体平均曲线已直接逐条遍历`validation_corrections`的category0记录核对，确认没有混合其他条，也没有对六个电荷组等权平均；小样本再次核对宏新输出的总体均值和SEM。
结果独立保存，未改动正式电荷重建和已有研究ROOT。
