# 平均残差波形修正的评价

> 合并接口更新：本文数值、ROOT路径及旧参数布局保留作历史条件说明；当前四个入口及运行顺序见[统一分析说明](../../../../../../../macro/microtpc/charge/study/sample_library/README.md)。旧的分步命令已撤下，新运行输出到`cut_1percent/merged/`。

日期：2026-10-29。主指标按用户要求不分电荷组，固定同一根条，对事件平均后计算波形离零的尺度；电荷分组只作辅助诊断。
入口：`analysis_simulation/macro/microtpc/charge/study/sample_library/garfield_sample_library_correction_validation_AIinit.C`。
只读取现有验证结果，不重新模拟，不改变修正模板或算法。

## 数据和评价范围

原始数据为`simulation/analysis/samplelibrary_avalanche.root`单电子雪崩抽样库，tau50 ns、采样25 ns、700 ns窗口，无额外ADC噪声。
参考为每根条自身的正ne训练平均波形，按该条实际积分缩放；初始残差再减去仅由偶数来源训练的六组平均残差插值。
奇数source_entry独立验证，邻条独立保留`I_neighbor/I_center>1%`，无C条件；中心及X两条之间组合不执行邻条cut。
修正只在训练组平均ne节点之间执行，范围约24..270；低端、高端及ne0保持原残差。

输入为`cut_1percent/equal_integral_own/template_subtraction/library_residual_correction_X/Y.root`。

为避免只看被处理的电荷区间而漏掉整批效果，保存两种实际评价：

1. **主结果，全部保留正ne验证事件**：包括范围外保持原值的尾部，评价整个现有流程的总体效果。默认`allPositive=true`。
2. **辅助对照，实际修正范围内事件**：只看category0，同一批事件修正前后严格配对。

ne0始终另列，不混入正ne主结果。原始区间外统计、全部正ne统计均在`selection_summary`中保留。

## 主指标与误差

每根条分别计算`mean_r(t)=sum_events r_i(t)/N`，再计算：

`B=sqrt(sum_{j=1..27} mean_r(t_j)^2/27)`。

时间为25..675 ns，t0恒零不参与RMS归一化。单位与原始信号幅度相同。
这是先平均事件、再算时间RMS；不是逐事件RMS，也不是六组均值RMS的加权平均。
改善量`delta_B=B_before-B_after`，正值表示总体平均偏差减小。

平均曲线只画样本SEM和零线，不叠加95%置信带。
SEM由事件二阶矩计算，不对电荷组SEM直接求平均；包含组间差异。
逐事件残差RMS作为辅助量另存。

不确定度采用1000次来源ID配对bootstrap，随机数TRandom3，种子20261029：

- 每次抽取完整来源记录，同源X/Y及各条使用同一份抽样次数；同一事件的前后28点时间向量也一起保留。
- 每根条按本次抽中的有效事件重新求均值及B，保留通道筛选造成的计数变化。
- 误差是bootstrap估计值的样本标准差，不是标准差除以sqrt(1000)。
- delta_B的误差保留修正前后相关性，即`Var(delta)=Var(Bbefore)+Var(Bafter)-2Cov(Bbefore,Bafter)`。
- 固定训练参考、残差模板和节点；目前只评价这套已训练方法在验证样本上的不确定度，不含重新训练造成的不确定度。

B为非负非线性量，bootstrap均值不必等于原始点估计；因此另存bootstrap均值及完整抽样记录，不把delta/error直接当严格高斯p值。

## 主结果：全部保留正ne事件

下表全部数值乘`1e-6 signal units`，±为配对bootstrap标准不确定度。

|条|N|B修正前|B修正后|delta_B ± error|
|---|---:|---:|---:|---:|
|X中心|41912|4.211|7.609|-3.398 ± 0.139|
|X左邻|41568|0.359|0.528|-0.169 ± 0.179|
|X右邻|41586|0.267|0.453|-0.186 ± 0.194|
|X两条之间左|41912|2.098|2.288|-0.190 ± 1.209|
|X两条之间右|41912|4.340|6.297|-1.957 ± 0.608|
|Y中心|41912|3.089|6.462|-3.373 ± 0.513|
|Y左邻|15308|1.194|1.714|-0.521 ± 0.081|
|Y右邻|15191|1.012|1.505|-0.492 ± 0.180|

**当前方法没有达到降低整批总体平均残差的目标。** 所有条的B点估计都增大，部分条的变化明显超过重抽样不确定度；X左右邻的变化则尚不能与统计波动清楚区分。
不应继续用此前分组指标降低88%或47%作为总体修正有效的结论。

## 范围内辅助结果

同样单位为`1e-6 signal units`。

|条|范围内N|B修正前|B修正后|delta_B ± error|
|---|---:|---:|---:|---:|
|X中心|35899|2.814|1.483|1.331 ± 2.102|
|X左邻|35622|0.886|0.476|0.410 ± 0.074|
|X右邻|35639|0.880|0.361|0.519 ± 0.072|
|X两条之间左|35899|6.108|4.249|1.859 ± 0.840|
|X两条之间右|35899|2.144|3.967|-1.823 ± 1.229|
|Y中心|35899|5.217|1.419|3.798 ± 1.167|
|Y左邻|13069|0.544|0.975|-0.431 ± 0.333|
|Y右邻|13098|0.694|0.604|0.090 ± 0.395|

X左右邻条在实际修正区间的改善比较稳定，但不足以代表全部正ne样本。
Y右邻的总体均值变化远小于其不确定度，不能从分组改善直接推出不分组均值也稳定改善。

范围选择会影响整体均值。当前流程在中间ne区间减去预测残差，而低/高端保持原值：

`mean_after=mean_before-(N_range/N_all)*mean_range(predicted_correction)`。

被实际扣除的修正量在全样本上并未保证均值为零，因此只改善中段也可能破坏原来不同电荷区间的平均抵消。
这是一项需要后续优化的结构问题，本次只完整评价，不据此再调模板或参数。

## ROOT文件与图

结果目录：
`analysis_simulation/result/microtpc/charge/study/sample_library_residual/tau50ns/dt25ns/cut_1percent/equal_integral_own/template_subtraction/evaluation/`。

主文件`residual_evaluation_all_positive.root`：

- `pooled_mean_residual_X_all_positive`、`pooled_mean_residual_Y_all_positive`：每根条修正前/后各一条总体均值，蓝前红后，SEM及零线，不分电荷组。
- `X/Y_channel_N_charge_groups_all_positive`：6个电荷组修正前/后曲线，SEM及零线，前后坐标一致。
- `primary_metric_summary_all_positive`：左列B前后及bootstrap误差，右列delta_B及配对误差；上排X，下排Y。

范围内对照`residual_evaluation.root`：对应画布名不带`_all_positive`后缀。

每文件均有：

- `primary_metrics`：八条的B前后、不确定度、delta及其不确定度、前后协方差、辅助逐事件RMS。
- `mean_residual_waveforms`：group=-1为逐条总体均值，group0..5为辅助分组；version0/1为前/后，保存SEM和计数。
- `selection_summary`：category0范围内、1低端、2高端、3ne0、4全部正ne，区间外点统计单列。
- `paired_bootstrap`：1000次的通道计数、B、delta及前后平均波形向量。
- `Vbootstrap_B`：16维前后B的协方差，列2c/2c+1为通道c前/后。
- `bootstrap_sources`：来源ID和重抽样索引；全部正ne41912个来源，范围内联合样本35905个来源。
- 随机种子、重复次数、主评价范围、输入路径和cut定义。

全部图保存总画布，不另存重复子图或PNG/PDF。


## 验证

先用source_entry<400的小样本、40次bootstrap核对入口，再分别使用全量样本和1000次bootstrap。
独立NumPy从逐事件原数组重算所有总体/分组均值、SEM、B、逐事件RMS及选择计数。
用同种子TRandom3独立重放前3次抽样，再以NumPy加权矩阵求和核对全部八条的前后均值和计数，确认没有拆开时间点、前后或同来源的条。
独立重算16x16 bootstrap协方差和delta的不确定度，并核对与已保存的逐条总体平均曲线一致。
训练模板没有重新估计，没有更改波形或重建方法；统计只来源于既有独立验证记录。
