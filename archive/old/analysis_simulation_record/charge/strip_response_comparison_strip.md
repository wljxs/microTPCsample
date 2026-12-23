# 中心条响应与邻条重建偏差诊断

研究问题：为什么用中心条模板逐条重建并相加时，NNLS总电荷偏高；为什么非负GLS与无权NNLS不同。

## 输入与方法

使用 `simulation/result/apv25_experiment_shaper_x20_y0/tiers/tier0.root` 至 `tier4.root`。
按当前近似，把各层中心高度样本代表对应层。编号2为落点中心条，1和3为邻条。
每层前半样本构建单位响应 `sum(wave)/sum(ne)`，后半取最先500个 `ne>0` 样本。
同一次雪崩在三条上的信号一起保留，不给每根条各分配整次雪崩的ne真值。

固定 n=1、τ=50 ns、ADC采样间隔25 ns、700 ns窗口、幅度缩放4200，Y波形反号。
使用现有直入射分析的 `Vwave_X/Y`；它是事件总波形模型残差协方差用于单条的近似，
本诊断没有重新估计单条协方差，也没有扣除波形残差均值。

五种配对输入：

1. 精确中心条模型 `y=A[:,layer]*ne`，检查求解器。
2. 真实中心条波形，用中心条A。
3. 同一次雪崩的非零条分别求解后相加，用中心条A。
4. 同一批条波形先相加再求解，用中心条A。
5. 与4相同的总波形，改用训练样本的全条响应 `Afull`。

比较GLS、逐条截零GLS、无权NNLS、非负GLS。分别运行无ADC噪声及每条σ=5的噪声；
配对输入共享相同噪声，原始零波形通道不额外加入ADC噪声。
非负GLS预先缓存白化矩阵，重复调用同一个NNLS算法；对应 `SolveGLSNNLS` 的同一目标函数。

## 主要结果

整形后邻条平均波形与中心条的最佳幅度比例：X约0.18~0.20，Y约0.061~0.067。
调整幅度后的平均波形形状残差范数占比：X约1.9%~4.3%，Y约2.7%~3.8%。
这些比例是均值波形的结果，不能解释成每一次雪崩都具有相同比例或形状。

以下为无ADC噪声时的电荷偏差，每层先计算 `sum(Qreco-ne)/sum(ne)`，再对五层等权平均。
Qreco为所有五层重建电荷之和，ne为源雪崩真值；数值为百分比。

|方向/方法|真实中心条|各条分别解后相加，中心条A|先求和，中心条A|先求和，全条A|
|---|---:|---:|---:|---:|
|X NNLS|+0.83%|+42.13%|+37.98%|+0.25%|
|Y NNLS|+0.46%|+13.18%|+13.08%|+0.20%|
|X 非负GLS|+43.69%|+114.48%|+21.42%|+8.65%|
|Y 非负GLS|+2.89%|+15.15%|+14.89%|+2.60%|

精确模型无噪声的四种方法相对RMSE最大约6e-15，求解器能正确恢复已知输入。
全部400项统计各有500个样本，无求解失败。

这组受控结果支持：

- 中心条A按整次源雪崩电子数归一化，其幅度只包含中心条响应；邻条也有感应信号。
  使用同一中心条A逐条反推并相加，会使总电荷尺度偏大。对同一总波形改用全条A后，
  无噪声NNLS的偏差从X约38%、Y约13%降至接近零，是直接的模板归一化对照证据。
- NNLS/非负GLS是非线性运算，先逐条求解再相加与先求和再求解不同。
  X非负GLS无噪声的偏差从约114%降至约21%；这不只是均值幅度比例造成，
  个体波形涨落、所用权重和非负边界共同影响电荷分配。线性GLS两种顺序则逐值等价。
- 加ADC后，即使精确中心条模型也出现非负正偏；此控制中真实噪声是σ²I，
  沿用的Vwave还含事件模型涨落，并不是该精确模型控制的真实噪声协方差。
  因此不能把非负GLS在此控制中的差表现归结为算法错误，也不能认为协方差加权必然更好。

这些是分层、单次雪崩的小信号诊断，不是完整径迹重建性能扫描。
相对残差对小ne很敏感；图例使用电荷加权偏差和电子数单位RMSE，summary同时保留逐事例相对指标。
直方图显示范围固定[-2,3]，溢出计数标在图中，所有有限样本参与统计。
尚未精确分解完整径迹中各个来源的偏差份额，也未据此替换正式分析模型。

## 图和调用

输出仅为 `analysis_simulation/result/microtpc/charge/track/study/test/strip_response_comparison_strip/diagnostic.root`，
共31张画布，不输出PNG或PDF。

优先查看：

- `bias_overview_noise0`：无噪声时五种输入的偏差对照，X/Y与NNLS/非负GLS分别成pad。
- `bias_overview_noise1`：相同输入加入ADC后的对照。
- `mean_response_X_1`、`mean_response_Y_1`：中心条与邻条整形后的平均波形。
- `mean_response_X_2`、`mean_response_Y_2`：最佳幅度匹配后仍剩下的形状差异。
- `mean_charge_gain_X/Y`：单位源雪崩电子在各条上被重建成多少总电荷。
- `charge_bias_X_input2_noise0` 与 `charge_bias_X_input3_noise0`：逐条求解与先求和的残差分布。
- `charge_bias_X_input4_noise0`：改用全条A后的同一输入结果；Y方向命名相同。

```bash
root -l -b -q 'analysis_simulation/macro/microtpc/charge/track/study/test/garfield_strip_response_diagnostic.C("simulation/result/apv25_experiment_shaper_x20_y0","analysis_simulation/result/microtpc/charge/track/study/waveform_mean_comparison_strip/original/normal/tau50ns/dt25ns/normal_n1_tau50_25ns.root","analysis_simulation/result/microtpc/charge/track/study/test/strip_response_comparison_strip/diagnostic.root")'
```

独立核对了第0层训练均值、幅度/形状指标和SciPy NNLS平均响应结果；检查了线性求和一致性、
精确无噪声恢复、全部画布曲线读回与样本数。验证记录在结果目录 `validation.json`。

## 固定矩阵近似无偏/负输出约束

后续固定矩阵试验见 [固定矩阵试验记录](fixed_matrix_constraints_strip.md)。
在中心条和全条A下分别优化同一方向通用于两种入射的固定矩阵；同时用线性规划检查
保持近似无偏时，训练波形最坏负输出是否可能小于5电子。
