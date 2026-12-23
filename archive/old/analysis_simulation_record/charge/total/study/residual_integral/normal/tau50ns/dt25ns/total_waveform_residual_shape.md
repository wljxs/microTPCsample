# 总波形残差分组图

旧版 τ=50 ns、25 ns 采样的主分析 ROOT 已清理。下文旧路径仅作历史记录，当前结果见 [shaped_replay](../../../../../../../../result/microtpc/charge/track/shaped_replay)。

日期：2026-10-28。宏：`analysis_simulation/macro/microtpc/charge/track/study/garfield_total_waveform_residual_shape_AIinit.C`。

本次明确读取charge/total目录中的总波形分析，残差为r=y_total−A_total Q_MC，使用全条单位响应，不除条数。源文件为 `analysis_simulation/result/microtpc/charge/track/total/normal/tau50ns/dt25ns/normal_n1_tau50_25ns_wave_residual_mean.root`；observed仍是扣均值前的原始加噪观测。

样本是直入射、无delta，10000事件，前5000训练、后5000验证，τ=50 ns、25 ns采样、700 ns窗口。ADC σ=5在总波形每个采样点只加一次；与逐条各加σ=5再求和的噪声条件不同。

X/Y分别标定Qint=c*dt*Σy，c仅由训练总波形积分对事件MC总电荷的过原点最小二乘得到；保留Q>=0，采用训练电荷12等分位边界对验证分组。训练形状使用源分析保存的MC模型残差均值，归一化为单位L2；均值不含人为ADC噪声。

各验证组平均残差m(t)的幅度为a=<s,m>，归一化为m/a。误差条为组均值SEM，归一化误差包含幅度与均值的协方差，未计入训练模板自身误差；仅|a|>3SEM时显示归一化曲线。五次曲线是对12个验证组幅度的描述性GLS拟合，未用于修正。各组含不同事件，因此组幅度协方差为对角阵。

## 结果文件

ROOT：`analysis_simulation/result/microtpc/charge/track/total/study/residual_integral/normal/tau50ns/dt25ns/total_waveform_residual_shape.root`。

- `residual_shape_comparison`：上排X、下排Y；左列各电荷组总波形平均残差，右列归一化形状。
- `amplitude_vs_integral_charge`：总积分电荷与残差形状投影幅度，图中标五次参数及chi2/ndf。
- `shape_summary`：24组均值、误差、归一化曲线及幅度；`amplitude_fit_summary`：两方向五次拟合。

|方向|chi2 / ndf|范围外验证事件|负积分验证事件|
|---|---:|---:|---:|
|X|10.2415 / 6|3|0|
|Y|13.2719 / 6|3|0|

## 与此前求和图的区别

之前用户截图中的正脉冲图保留在 `analysis_simulation/result/microtpc/charge/track/strip/study/residual_integral/normal/tau50ns/dt25ns/residual_shape.root`。它是逐条分析中，事件求和波形减中心条模型预测后，再除以条数得到的平均每条残差。两者A、归一化及噪声条件不同，不能直接比较幅度或符号。此前文件保留，本次另外生成total结果，目录仍分开。

已用NumPy独立核对总残差公式、训练积分标定、24组均值/SEM、归一化误差和五次拟合；小量200训练/200验证事件入口检查通过。重新读取ROOT画布及函数参数误差成功。未保存PNG/PDF，临时子集、预览及脚本已清理。

```cpp
.L analysis_simulation/macro/microtpc/charge/track/study/garfield_total_waveform_residual_shape_AIinit.C
garfield_total_waveform_residual_shape_AIinit();
```

宏版本说明：本页保留此前五次拟合结果。当前宏默认幅度拟合已改为二次，默认另存total_waveform_residual_shape_quadratic.root；本页已有五次ROOT文件未覆盖。

## 直入射二次拟合已生成

当前二次对照文件：analysis_simulation/result/microtpc/charge/track/total/study/residual_integral/normal/tau50ns/dt25ns/total_waveform_residual_shape_quadratic.root。X的chi2/ndf=11.85692/9，Y=14.62400/9，二次系数与独立NumPy最小二乘一致。两组条件已统一，未应用为修正；对比见[统一二次拟合记录](../../../quadratic_fit_comparison.md)。

## 分组残差波形补充分析（2026-10-28）

总波形直入射的主残差为负脉冲状，全条模型在主峰附近高于观测。12组幅度并非单调随Q增大：中间Q约2600～2900电子附近较大，最高Q组的投影幅度反而下降。二次函数可以描述这一弯曲趋势，X chi2/ndf=11.86/9，Y=14.62/9。

|方向|组幅度范围|组相对形状偏离范围|最高Q组形状偏离|
|---|---:|---:|---:|
|X|54.436～91.501|1.63%～21.02%|21.02%|
|Y|60.528～95.471|1.72%～15.19%|15.19%|

主要负峰归一化后较接近，但最高Q组的前沿和尾部仍有明显差异，所以幅度拟合较好不能单独证明固定形状修正有效。本次补齐分析说明和图示，未将二次关系应用为修正。
