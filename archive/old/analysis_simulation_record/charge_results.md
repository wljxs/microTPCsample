# 电荷结果索引

路径相对于 `analysis_simulation/`。以下为当前实际存在的结果，主要由逐条分析产生；
`_strip`指各条分别重建后相加，`_total`指先合并波形再重建，不表示是否绘制总电荷。

| 结果 | 生成代码（macro/microtpc/charge下） | 条件和说明 |
|---|---|---|
| `result/microtpc/charge/track/study/waveform_mean_comparison_strip/{original,corrected}/角度/tau成形时间ns/dt采样间隔ns/*.root` | `garfield_strip_charge_analysis.C` | 64组；delta数据，直入射及双20°，16种电子学；original不扣波形均值，corrected扣均值 |
| 上述 `*_draw.root` | `garfield_charge_draw.C` | 电荷/残差/矩阵，积分与峰值总电荷对照，残差直线拟合 |
| 同研究 `mean_comparison.root` | `study/garfield_charge_mean_comparison.C` | 扣均值前后比较 |
| 同研究 `incidence_comparison.root` | `garfield_comparison_test.C` | 两种入射的叠加比较 |
| `result/microtpc/charge/track/study/test/nnls_weight_comparison_strip/` | `garfield_strip_charge_analysis.C`，useGLSNNLS=true；共用绘图宏 | 四组τ50/dt25非负GLS试跑，未替换原NNLS |
| `result/microtpc/charge/track/study/test/strip_response_comparison_strip/diagnostic.root` | `study/test/garfield_strip_response_diagnostic.C` | 五层样本，中心条/邻条、模板及求解顺序诊断 |
| `result/microtpc/charge/track/study/test/fixed_matrix_constraints_strip/diagnostic.root` | `study/test/garfield_fixed_matrix_diagnostic.py` | 固定矩阵、近似无偏约束与负输出可行性 |
| `result/microtpc/charge/track/study/xy_charge_combination_strip/` | `study/garfield_charge_xy_combination_study.C` | 当前为空；总波形输入自动输出到xy_charge_combination_total |

当前共141个ROOT文件。非负GLS试跑的 `comparison.root` 由当时临时比较脚本生成，脚本已清理，
尚无保留的独立生成入口；四组原分析和绘图仍可通过配置及宏生成。
已有结果含delta电子，不因新代码默认无delta约定而改名或重新分析。

## 研究记录

- [两种入射与扣均值研究](charge/waveform_mean_comparison_strip.md)：包含积分/峰值扩展；单层与总电荷结论分开判断。
- [NNLS权重比较](charge/nnls_weight_comparison_strip.md)：34/40项逐层RMSE改善，但6/8项总电荷RMSE变差。
- [邻条响应诊断](charge/strip_response_comparison_strip.md)：受控无噪声对照支持模板归一化与非负求解顺序是偏差来源。
- [固定矩阵试验](charge/fixed_matrix_constraints_strip.md)：部分负值和RMSE改善，尚未同时达到近似无偏与接近全部非负。
- [历史过程与数值结论](charge/history.md)：包括已经停止的总波形扫描及已删除宏的有条件结论，不代表相关结果现存。

现有141个ROOT文件中，单条件结果按角度/tau成形时间ns/dt采样间隔ns保存；配置和内部路径元数据同步更新，数值结果不重新计算。
