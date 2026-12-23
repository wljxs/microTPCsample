# 待确认的电荷试验

`test` 表示尚待用户确认，不因完成测试就移除该分类。

| 代码 | 研究问题 | 条件及结果 |
|---|---|---|
| `garfield_strip_response_diagnostic.C` | 中心条与邻条响应、逐条与合并求解、非负边界的差异 | [分层诊断记录](../../../../../../record/charge/strip_response_comparison_strip.md) |

保留现有入口名；后续新建代码按项目约定带 `_AIinit`。
结果集中在 `result/sim/microtpc/charge/track/study/test/`，目录后缀 `_strip` / `_total` 表示输入处理方式。
这些既有试验使用原记录中的delta样本或分层模板，不自动切换到新的无delta默认样本，不自动重跑。
