# 双20度斜入射：单条残差分组与幅度关系

日期：2026-10-28。补齐与单条直入射相同的分析流程，未加入新的波形修正。当前斜入射已另存二次拟合对照，原五次结果保留，下方末节给出比较。

## 样本与口径

输入 `simulation/result/microtpc_position_angle_scan/inclined_x20_y20/events.root`，X/Y投影均20°，theta=27.2363134752°、phi=45°，不含delta电子，10000事件。前5000事件训练，后5000事件验证，先按事件划分再取条，训练/验证事件互斥。τ=50 ns，采样25 ns，700 ns窗口；每条ADC σ=5，X/Y种子20261019/20261020；模板沿用simulation/result/apv25_experiment_shaper_x20_y0。

源条电荷由tree3.avalanche_ne按初始条号及初始z层归组，单条残差r_s=y_s−Acentral Qinitial_source,s，不除事件条数。初始源条归属不是实际收集电子数；零初始源电荷条可能包含漂移跨条及邻条响应。

分组横轴为该条积分电荷Qint_s=c_d dt Σ y_s，c_d只用训练事件总积分对事件总MC电荷标定；为电子等效尺度，不是单条收集电荷真值。训练/验证均排除Qint_s<0，保留0。每方向分别由训练电荷十二分位边界分组。

训练单条平均残差归一化为s=μ_train/||μ_train||；组平均残差m的幅度c=<s,m>，归一化m/c。误差按事件聚类，包含同事件各条及不同电荷组的相关性，训练形状视作固定。|c|<=3倍聚类标准误的组不显示归一化曲线，数值和原始组均值仍保存。

## 筛选计数和幅度拟合

主图使用全部存储条；另外以MC初始源电荷标签作两类对照。五次曲线对12个验证组均值作描述性GLS拟合，不能将这些点再作为曲线的独立验证，也不作为已验证的修正模型。

|选择|方向|训练保留条数|验证保留条数|训练排除负Q|验证排除负Q|五次chi2 / ndf|
|---|---|---:|---:|---:|---:|---:|
|全部条|X|32076|32163|1443|1394|19.66582 / 6|
|全部条|Y|32110|32056|3995|4067|72.67891 / 6|
|初始源电荷非零|X|25296|25283|95|83|1.08582 / 6|
|初始源电荷非零|Y|25334|25323|25|19|7.13723 / 6|
|初始源电荷为零|X|6780|6880|1348|1311|6.06372 / 6|
|初始源电荷为零|Y|6776|6733|3970|4048|7.79101 / 6|

## 主样本的分组形状

|方向|平均单条Q [电子等效]|幅度c|组相对形状偏离|验证条数|独立事件数|归一化显示|
|---|---:|---:|---:|---:|---:|---|
|X|11.37|4.46978|31.48%|2628|2276|是|
|X|37.55|11.00313|22.32%|2732|2276|是|
|X|103.95|17.57450|28.97%|2642|2167|是|
|X|201.66|25.21677|20.43%|2583|2117|是|
|X|295.24|31.99773|13.19%|2572|2084|是|
|X|383.94|40.35924|8.07%|2784|2195|是|
|X|472.58|51.96452|3.71%|2718|2172|是|
|X|565.79|61.07725|2.82%|2801|2252|是|
|X|667.00|77.41107|2.24%|2666|2171|是|
|X|784.74|95.67870|3.61%|2691|2147|是|
|X|945.13|117.64736|4.40%|2748|2190|是|
|X|1290.46|173.07164|5.57%|2598|2047|是|
|Y|5.96|1.67086|56.42%|2800|2394|是|
|Y|21.40|5.47407|55.68%|2565|2196|是|
|Y|78.13|11.32493|31.98%|2576|2143|是|
|Y|183.50|7.96714|34.36%|2641|2124|是|
|Y|288.50|9.67989|18.84%|2669|2154|是|
|Y|385.52|10.86650|20.05%|2604|2113|是|
|Y|476.37|14.18283|12.18%|2637|2148|是|
|Y|570.44|18.05749|5.82%|2715|2191|是|
|Y|672.67|20.64953|9.22%|2706|2187|是|
|Y|796.56|25.95623|9.57%|2860|2236|是|
|Y|965.13|35.63069|8.38%|2603|2105|是|
|Y|1321.48|57.84696|14.79%|2679|2126|是|

## 判断

- 高电荷组主峰形状较接近，X在组平均Q约470电子等效以上的形状偏离约2.2%–5.6%；低电荷X组偏离可达约31%。
- Y低电荷组的归一化差异更大，最高约56%；高电荷组也保留前沿负瓣和约6%–15%的形状差异。低电荷区按含噪积分分组会产生噪声条件选择，不能将平坦偏移直接解释为真实脉冲。
- 主样本五次GLS的chi2/ndf约X=19.67/6、Y=72.68/6，不能在当前误差尺度内充分描述所有分组点。初始源电荷非零对照拟合较好，但MC标签不应直接用作实测修正输入。
- 与总波形图相比，模板定义、ADC噪声累加方式及统计样本不同，不能直接比较残差幅度大小或把拟合优劣等同于电荷重建分辨率。

## 文件

- 主图：`analysis_simulation/result/microtpc/charge/track/strip/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/individual_strip_shape.root`。
- 初始源电荷非零对照：`analysis_simulation/result/microtpc/charge/track/strip/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/individual_strip_shape_source.root`。
- 初始源电荷为零对照：`analysis_simulation/result/microtpc/charge/track/strip/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/individual_strip_shape_zero_source.root`。

每个文件的residual_shape_comparison为12组平均残差和归一化四格图；amplitude_vs_integral_charge为Q—幅度及五次拟合，含六个参数、误差、chi2/ndf。shape_summary保存逐组数值，amplitude_fit_summary保存描述性拟合。

原始单条输入：`analysis_simulation/result/microtpc/charge/track/strip/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/individual_strip_residual.root`，包含training_strip_residuals和strip_residuals。基础重建配置：`analysis_simulation/config/microtpc/charge/track/strip/inclined_x20_y20/tau50ns/dt25ns/garfield_strip_charge_analysis_wave_residual_mean.json`。

## 验证与数值处理

400事件试跑通过。全量三个方法每方向5000个验证事件均成功；逐源条分层雪崩量之和与事件真值一致，逐条残差之和恢复同一中心条事件总残差，最大数值差5.26e-13。

低电荷MC对照的高次幂曾使固定Q/1000基底数值病态，已改用u=Q/该方向最大组平均Q，再将参数和协方差换回原Q幂次。物理多项式阶数和GLS目标不变。对原直入射三类选择的六组拟合做了对照，101个Q网格上的最大幅度预测变化为4.1677594708744437e-10。

独立NumPy核对本次三类选择全部72组的边界、计数、训练形状、分组幅度、事件聚类协方差、误差及五次GLS系数/chi2，检查通过。源输入先检查所有非零初始源条都有存储通道，未虚构单条收集真值。研究图只保存在ROOT，临时试跑、日志和预览清理。

## 斜入射改用二次拟合

按用户要求，将斜入射单条幅度关系另作c=a0+a1 Q+a2 Q²拟合；12组数据、Q>=0筛选、形状和事件聚类协方差保持不变。原有五次文件保留，直入射单条默认五次也保持不变。

|选择|方向|二次chi2 / ndf|五次chi2 / ndf|a0|a1|a2|
|---|---|---:|---:|---:|---:|---:|
|全部条|X|121.26340 / 9|19.66582 / 6|4.7345336 ± 0.219|0.08802166 ± 0.00219|3.2271246e-05 ± 2.6e-06|
|全部条|Y|397.40446 / 9|72.67891 / 6|2.682048 ± 0.105|0.023308525 ± 0.00166|1.1372164e-05 ± 2.01e-06|
|初始源电荷非零|X|8.91506 / 9|1.08582 / 6|-20.252038 ± 1.09|0.14298917 ± 0.00434|4.6737146e-06 ± 3.59e-06|
|初始源电荷非零|Y|26.82773 / 9|7.13723 / 6|-9.5005165 ± 0.849|0.047297838 ± 0.00342|1.0673472e-06 ± 2.81e-06|
|初始源电荷为零|X|166.22698 / 9|6.06372 / 6|1.1310155 ± 0.121|0.41715624 ± 0.00512|0.00023727127 ± 3.08e-05|
|初始源电荷为零|Y|179.84247 / 9|7.79101 / 6|-0.22154508 ± 0.0797|0.36268789 ± 0.00651|0.0011673634 ± 7.78e-05|

主文件为individual_strip_shape_quadratic.root，两个MC对照为individual_strip_shape_source_quadratic.root及individual_strip_shape_zero_source_quadratic.root，均位于本条件研究目录。amplitude_vs_integral_charge画布已标三个参数、误差和chi2/ndf；amplitude_fit_summary系数数组长度为3，amplitude_fit_covariance_X/Y保存3×3协方差。

主样本二次拟合的chi2/ndf约X=121.26/9、Y=397.40/9，分组点仍明显偏离二次函数；这与总波形斜入射二次拟合较好的结论不同。没有据此应用任何修正。

```cpp
.L analysis_simulation/macro/microtpc/charge/track/study/garfield_individual_strip_residual_shape_AIinit.C
garfield_individual_strip_residual_shape_AIinit("analysis_simulation/result/microtpc/charge/track/strip/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/individual_strip_residual.root", "analysis_simulation/result/microtpc/charge/track/strip/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/individual_strip_shape_quadratic.root", 0, 2);
```

已独立核对三类选择的六个二次GLS系数、系数误差、chi2/ndf及ROOT曲线维度，并确认12组均值/幅度/误差与原五次结果完全相同；默认直入射五次调用的数值也已对照保留。临时检查文件清理。

## 当前分析下限200电子等效

根据训练样本比较，当前主对照另存individual_strip_shape_quadratic_qmin200ne.root，统一筛选Q>=200并重新确定训练形状和12组边界；参数默认0保留原结果。见[下限选择与验证](individual_strip_qmin.md)。本次只作用于残差分析样本，不改变正式重建。
