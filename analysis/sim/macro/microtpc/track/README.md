# microTPC径迹分析

| 宏 | 用途 |
|---|---|
| `track_analysis.C` | 一份配置、一组电子学、四种层位置方法、两种径迹拟合 |
| `track_draw.C` | 读取分析结果，统计残差并绘图，不重新重建径迹 |
| `comparison_draw.C` | 比较已有电子学及入射条件 |
| `garfield_position_phase.C` | 位置残差随条内相位的研究，尚未接入主分析修正 |

四种位置方法为GLS保留负值、GLS截零、无权NNLS，以及初始电离位置按雪崩电子数加权的重心。
前三种方法从条波形重建；第四种是MC参考研究，不应解释为电子学测量。
径迹采用完整位置协方差和L/Q两种权重。前半事件统计位置偏差和协方差，后半独立验证。
位置单位mm、时间ns，原始波形五层、140点、5 ns网格；输入的分支与几何要求见源码开头。

```cpp
.L analysis/sim/macro/microtpc/track/track_analysis.C
track_analysis("<config.json>");
.L analysis/sim/macro/microtpc/track/track_draw.C
track_draw("result/sim/microtpc/track_analysis_simple/normal/tau50ns/dt25ns/normal_native_n1_tau50_25ns.root");
.L analysis/sim/macro/microtpc/track/comparison_draw.C
comparison_draw("result/sim/microtpc/track_analysis_simple");
```

从项目根目录运行，需已有 `analysis/sim/beamlib/build/libBeamAnalysisLib.so`，也可通过
`analysis/sim/Script/run_track.sh` 构建依赖并运行单组任务。
电子学与输出路径由配置决定；一份配置只描述一个条件，不自动重启批处理。
输出主要保存cluster、径迹、协方差和总画布；不输出独立图片。

[结果索引](../../../../../archive/old/analysis_simulation_record/track_results.md)及[方法与历史研究](../../../../../archive/old/analysis_simulation_record/track/)。
位置相位修正未来属于径迹流程，本次仅整理目录，没有改变位置标定或拟合算法。
