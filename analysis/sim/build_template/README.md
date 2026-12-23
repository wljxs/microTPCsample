# 模板生成（build_template）

从 `data/sim/` 模拟输出构建平均波形模板与逐条交点电流表，写入 `data/template/`，共用 [analysis/common/](../../common/) 中的整形与层界宏。

| 宏 | 用途 |
|---|---|
| `garfield_strip_raw_current_AIinit.C` | 生成逐条原始电流响应表 |
| `garfield_strip_a5_AIinit.C` | 生成 5 层交点 A5 响应模板 |
| `sampleLibraryMeanWaveforms.C` | 从雪崩抽样库生成全条/中心条平均波形模板 |
