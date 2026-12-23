# 直入射与双20度斜入射：总波形幅度统一二次拟合

日期：2026-10-28。用户明确要求只统一两组总波形的二次拟合，本次未应用为波形或电荷修正。

两组均不含delta电子，10000事件，前5000训练、后5000验证；τ=50 ns、采样25 ns、700 ns窗口，ADC σ=5只在总波形加一次。模板保持simulation/result/apv25_experiment_shaper_x20_y0。残差为y_total−A_total Q_MC，不除条数。

积分电荷训练标定，保留Q>=0；各条件/方向分别使用自己的训练电荷12等分位边界、训练残差单位L2形状。对12个验证组均值幅度作c=a0+a1 Q+a2 Q²描述性GLS拟合；组平均Q视作固定，误差条件于固定训练形状。

|条件|方向|chi2 / ndf|a0|a1|a2|
|---|---|---:|---:|---:|---:|
|直入射|X|11.85692 / 9|-22.008653 ± 12.6|0.075774755 ± 0.0101|-1.3488488e-05 ± 1.92e-06|
|直入射|Y|14.62400 / 9|-22.924627 ± 12.6|0.075402558 ± 0.0101|-1.2839021e-05 ± 1.91e-06|
|X/Y投影均20°|X|9.26660 / 9|14.227693 ± 10.4|0.034157468 ± 0.00739|-3.3273602e-06 ± 1.25e-06|
|X/Y投影均20°|Y|11.30641 / 9|12.264107 ± 10.5|0.035721916 ± 0.00746|-3.1857679e-06 ± 1.27e-06|

结果分别保存在：

- analysis_simulation/result/microtpc/charge/track/total/study/residual_integral/normal/tau50ns/dt25ns/total_waveform_residual_shape_quadratic.root
- analysis_simulation/result/microtpc/charge/track/total/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/total_waveform_residual_shape_quadratic.root

两者画布名均为amplitude_vs_integral_charge；residual_shape_comparison保存12组残差及归一化形状。原五次结果保留。已独立核对两组四个二次拟合的系数和chi2/ndf，12组数据及误差未改动。
