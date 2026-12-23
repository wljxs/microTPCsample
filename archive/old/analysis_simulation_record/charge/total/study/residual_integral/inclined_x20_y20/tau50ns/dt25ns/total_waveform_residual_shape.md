# 双20度斜入射：总波形残差图

旧版 τ=50 ns、25 ns 采样的主分析 ROOT 已清理。下文旧路径仅作历史记录，当前结果见 [shaped_replay](../../../../../../../../result/microtpc/charge/track/shaped_replay)。

日期：2026-10-28。X/Y投影角均为20°，theta=27.2363134752°、phi=45°，不含delta电子；已有输入 `simulation/result/microtpc_position_angle_scan/inclined_x20_y20/events.root`，10000事件。未重启模拟或全量扫描。

前5000训练，后5000独立验证；τ=50 ns，25 ns采样，700 ns窗口，ADC σ=5在总波形每采样点加一次，噪声种子20261019/20261020。模板保持 `simulation/result/apv25_experiment_shaper_x20_y0`，与本轮直入射总波形分析相同。

使用全条响应A，r=y_total−A_total Q_MC，不除条数，也不是逐条拟合残差。原始加噪观测在扣训练均值前保存，诊断由原始观测计算。积分Q仅训练标定，训练Q>=0的十二等分位边界用于验证分组。训练MC残差均值归一化为单位L2形状s，组均值幅度c=<s,m>，归一化m/c；误差条件于固定训练形状。

分析配置：`analysis_simulation/config/microtpc/charge/track/total/inclined_x20_y20/tau50ns/dt25ns/garfield_total_charge_analysis.json`。
分析ROOT：`analysis_simulation/result/microtpc/charge/track/total/inclined_x20_y20/tau50ns/dt25ns/inclined_x20_y20_n1_tau50_25ns_wave_residual_mean.root`。
图及分组统计：`analysis_simulation/result/microtpc/charge/track/total/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/total_waveform_residual_shape.root`。

## 图和拟合

- `residual_shape_comparison`：X/Y各12组平均总残差及归一化形状，上排X、下排Y。
- `amplitude_vs_integral_charge`：总积分电荷与残差投影幅度，五次曲线为当前12个验证组均值的描述性拟合，不是已经通过独立验证的修正模型。

|方向|组相对形状偏离范围|五次chi2 / ndf|范围外验证事件|
|---|---:|---:|---:|
|X|2.21%–10.52%|6.7229 / 6|4|
|Y|2.01%–8.75%|9.1262 / 6|4|

两方向都表现为负脉冲状平均残差，幅度随总积分增加；归一化后主要峰形较接近，部分前沿/尾部仍有差异。当前五次描述性拟合的chi2/ndf约X=6.72/6、Y=9.13/6，不能仅凭此就认定修正有效。

400事件试跑通过（200训练/200验证）；正式5000验证事件各方法无求解失败。独立用NumPy核对投影角、积分标定、全部24组均值/SEM/幅度和五次拟合系数及chi2，检查通过。未保存PNG/PDF，临时日志、试跑输入/输出和预览已清理。

```cpp
.L analysis_simulation/macro/microtpc/charge/track/garfield_total_charge_analysis.C
garfield_total_charge_analysis("analysis_simulation/config/microtpc/charge/track/total/inclined_x20_y20/tau50ns/dt25ns/garfield_total_charge_analysis.json");
.L analysis_simulation/macro/microtpc/charge/track/study/garfield_total_waveform_residual_shape_AIinit.C
garfield_total_waveform_residual_shape_AIinit("analysis_simulation/result/microtpc/charge/track/total/inclined_x20_y20/tau50ns/dt25ns/inclined_x20_y20_n1_tau50_25ns_wave_residual_mean.root", "analysis_simulation/result/microtpc/charge/track/total/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/total_waveform_residual_shape_quadratic.root");
```

## 二次曲线对照（2026-10-28）

沿用双20°、无delta的相同总波形数据、训练标定和12个验证分组，将幅度关系改为c=a0+a1 Q+a2 Q²。分组平均Q、幅度和误差与此前五次结果逐项完全一致，只改变拟合阶数。此曲线仍是验证分组点的描述性拟合，未应用为修正。

结果另存 `analysis_simulation/result/microtpc/charge/track/total/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/total_waveform_residual_shape_quadratic.root`，旧五次结果保留。当前宏默认改为二次并另存_quadratic.root，上面的运行命令已更新为二次输出。

|方向|二次chi2 / ndf|五次chi2 / ndf|a0|a1|a2|
|---|---:|---:|---:|---:|---:|
|X|9.26660 / 9|6.72285 / 6|14.227693 ± 10.4|0.034157468 ± 0.00739|-3.3273602e-06 ± 1.25e-06|
|Y|11.30641 / 9|9.12621 / 6|12.264107 ± 10.5|0.035721916 ± 0.00746|-3.1857679e-06 ± 1.27e-06|

在当前12组数据上，二次曲线已能较好描述幅度随总积分电荷的变化。误差条件于固定训练残差形状，未计入组平均Q的不确定度。已用NumPy独立核对二次白化最小二乘的系数、误差和chi2/ndf，并重新读取ROOT的pol2函数及参数误差；检查通过。临时日志和预览已清理。
