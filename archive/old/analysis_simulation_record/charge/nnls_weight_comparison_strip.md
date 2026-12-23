# 非负GLS与无权NNLS试比较

条件：delta电子数据；τ=50 ns、采样间隔25 ns、700 ns窗口；中心条响应，各条独立求解后相加。每组前5000训练、后5000验证。

只改变方法2的目标函数。响应矩阵、Vwave、噪声种子和扣均值条件相同；原GLS及截零GLS电荷逐值一致。Vwave仍为总波形模型残差协方差用于单条的近似，本次没有改成单条经验协方差。

|入射|扣均值|方向|NNLS bias|GLS NNLS bias|NNLS RMSE|GLS NNLS RMSE|
|---|---|---|---:|---:|---:|---:|
|normal|original|X|1949.2|1512.6|2663.0|2029.9|
|normal|original|Y|463.7|506.9|736.9|773.7|
|inclined_x20_y20|original|X|2326.5|2610.1|3167.8|3118.2|
|inclined_x20_y20|original|Y|572.2|668.2|849.6|903.1|
|normal|corrected|X|541.7|1216.7|1704.0|1801.5|
|normal|corrected|Y|210.9|266.6|593.9|637.8|
|inclined_x20_y20|corrected|X|737.3|2308.9|2173.2|2856.3|
|inclined_x20_y20|corrected|Y|223.8|426.0|654.9|733.8|

电荷单位：雪崩电子数。
40项逐层RMSE对比中，非负GLS较小：34/40。

总电荷和分层改善应分别判断，不能从总电荷结论推断全部层。

对比画布位于 `analysis_simulation/result/microtpc/charge/track/study/test/nnls_weight_comparison_strip/comparison.root`；每组完整绘图在同目录 original/、corrected/ 下的 *_draw.root。

本次结果：逐层RMSE有34/40项改善，总电荷RMSE只有2/8项改善，6/8项变差。
扣均值后的四个方向/入射组合，总电荷RMSE均变差；其中20°/20°的X方向，
总电荷偏差由737.3增至2308.9，虽然标准差由2044.5降至1681.7，RMSE仍由2173.2升至2856.3。
因此当前协方差模型下，不宜直接替换原NNLS。应结合偏差和层间残差协方差继续研究；
单层RMSE降低不保证五层求和后的偏差及方差同步降低。
