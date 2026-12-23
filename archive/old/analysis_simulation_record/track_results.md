# 径迹结果索引

所有代码入口归入 `macro/microtpc/track/`，位置相位研究也是track的一部分，尚未自动应用修正。

| 结果目录（result/microtpc下） | 生成代码 | 当前范围 |
|---|---|---|
| `track_analysis_simple/` | `track_analysis.C`、`track_draw.C`、`comparison_draw.C` | 无delta；192个分析+192个绘图+1个comparison，共385个ROOT |
| `track_analysis_delta/` | 同上，使用含delta配置 | 含delta；同样385个ROOT |
| `position_phase/` | `garfield_position_phase.C` | 位置/条内相位及单条统计研究，现有49个ROOT |

扫描配置统一到 `config/microtpc/track/scan/{without_delta,with_delta}/`，每类192个JSON。
电子学为τ5/25/50 ns配5/10/20/25 ns采样，τ10000 ns配10/15/20/25 ns采样；窗口仍700 ns。
具体事件数、入射角、随机种子与原研究条件以各文件configuration和历史记录为准。
文件数量不等于全部拟合成功；Gaussian失败与特殊直入射方向的跳过情况保留原状态，不在目录整理中抹去。

四种位置方法：GLS_signed、GLS_clipped、无权NNLS、电离位置雪崩电子数加权重心；两种径迹权重为完整Vpos和L/Q。
完整条件、方法约定、特殊零RMS处理和历次数值验证见 [径迹历史记录](track/history.md)。

[当前运行入口](../macro/microtpc/track/README.md)。单条件配置及结果现按角度/tau成形时间ns/dt采样间隔ns保存；comparison.root和single_strip_counts.root留在研究目录顶层。仅迁移路径，不重启模拟或扫描。
