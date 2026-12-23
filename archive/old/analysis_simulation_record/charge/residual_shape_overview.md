# 总波形与单条：直入射及双20度残差分析索引

日期：2026-10-28。四种主分析均为无delta、10000事件、5000训练/5000验证、τ=50 ns、采样25 ns、700 ns窗口，按训练电荷分12组；总波形及单条直入射下限0，单条斜入射当前分析下限200电子等效。

|分析|条件|Q下限 [电子等效]|拟合阶数|X chi2 / ndf|Y chi2 / ndf|
|---|---|---:|---:|---:|---:|
|总波形|直入射|0|2|11.857 / 9|14.624 / 9|
|总波形|双20°|0|2|9.267 / 9|11.306 / 9|
|单条|直入射|0|5|20.217 / 6|375.561 / 6|
|单条|双20°|200|2|11.202 / 9|9.923 / 9|

- 总波形 直入射：`analysis_simulation/result/microtpc/charge/track/total/study/residual_integral/normal/tau50ns/dt25ns/total_waveform_residual_shape_quadratic.root`。
- 总波形 双20°：`analysis_simulation/result/microtpc/charge/track/total/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/total_waveform_residual_shape_quadratic.root`。
- 单条 直入射：`analysis_simulation/result/microtpc/charge/track/strip/study/residual_integral/normal/tau50ns/dt25ns/individual_strip_shape.root`。
- 单条 双20°：`analysis_simulation/result/microtpc/charge/track/strip/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/individual_strip_shape_quadratic_qmin200ne.root`。

各文件均有residual_shape_comparison和amplitude_vs_integral_charge。总波形使用全条A、事件总波形和总积分，不除条数；单条使用中心条A与按初始源条归组的雪崩量，分组横轴为该条积分。总波形ADC每点加一次，单条ADC逐条加入；这些口径和噪声条件不同，不能用跨类型幅度或chi2差异直接评价电荷分辨率。

幅度曲线为分组均值的描述性拟合，本次只补分析图和拟合，没有新增波形修正。单条另含MC源电荷类别对照，标签不是实际收集电子数。

斜入射总波形与单条均已生成二次拟合结果；直入射单条保留既有五次，原斜入射五次文件保留用于对比。

[其他条件的Q下限分析](qmin_comparison.md)保留训练扫描及直入射单条Q≥200/700两个新增对照。总波形200下限不改变样本；单条直入射Y即使提高下限获得较小幅度拟合χ²，仍不能由共同形状描述，主结果保持原下限。

[成形25 ns、采样5 ns对照](electronics_tau25ns_dt5ns.md)补充四种情况的新相关图、残差波形和独立验证电荷统计，结果另存`tau25ns/dt5ns/`。
