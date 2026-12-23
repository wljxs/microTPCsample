# 位置相关逐条重建（posrelation）

沿用 `singleelectron` 与 `AGENTS.md` 三段式结构：**统一准备（`prepare`）→ 各方法独立重建 → 统一配对比较（`comparison`）→ 统一绘图（`plot`）**。全流程使用 `.root` 保存数据与统计，使用 `.json` 记录配置与摘要标注，不依赖 Python、`.bin` 或分散 `.csv`。

## 复用关系
- 模板读取与 shaper 整形：[analysis/common/StripResponse_AIinit.C](../../../../common/StripResponse_AIinit.C)（内部调用 `StripCurrentShape_AIinit.C`）
- NNLS、加权直线拟合与基础残差统计：[analysis/sim/public/MatrixUtils.h](../../../public/MatrixUtils.h)、[TrackLineFit_AIinit.h](../../../public/TrackLineFit_AIinit.h)、[ResidualStats_AIinit.h](../../../public/ResidualStats_AIinit.h)
- 全局初值与逐条层求解：[StripLayerSolver_AIinit.h](../charge/track1/data/strip/xy_pos_seg/StripLayerSolver_AIinit.h)
- 公共配置/数据结构/统计与绘图工具：[data/PosRelationUtils_AIinit.h](data/PosRelationUtils_AIinit.h)

## 目录结构
- `config/default_AIinit.json`：输入目录（`data/sim/`、`data/template/`）、输出目录（`result/sim/microtpc/posrelation/`）、角度、格宽、噪声、迭代参数。
- `data/garfield_posrelation_prepare_AIinit.C`：生成统一的 `prepared.root`（含 `templates` 与 `events` 树）和 `prepare_meta.json`。
- 方法子目录（输出统一格式的 `reco` 树）：
  - `data/blind_weighted/`：方法 B（有权逐条盲迭代）
  - `data/blind_unweighted/`：方法 D（去权逐条盲迭代）
  - `data/joint/`：方法 W / U（联合多条 NNLS，`weighted` 参数控制）
  - `data/cross_a5/`：A5 模板对照（`useTruthLine` 参数切换盲迭代 / 真线诊断）
- `data/garfield_posrelation_comparison_AIinit.C`：跨方法共同有效事例配对、偏差/SD/RMSE/两轮核心高斯拟合 → `comparison.root` + `summary.json`。
- `plot/garfield_posrelation_plot_AIinit.C`：读取 `comparison.root` 输出 `plots.root` 与 `.pdf/.png`。

## 最短复跑命令（仓库根目录）

```bash
# 1. 准备统一模板与事件（缺本地径迹时仍可独立验证模板准备）
root -l -b -q 'analysis/sim/track/strip_reco/posrelation/data/garfield_posrelation_prepare_AIinit.C("analysis/sim/track/strip_reco/posrelation/config/default_AIinit.json")'

# 2. 运行各重建方法
root -l -b -q 'analysis/sim/track/strip_reco/posrelation/data/blind_weighted/garfield_posrelation_blind_weighted_AIinit.C("result/sim/microtpc/posrelation/prepared.root")'
root -l -b -q 'analysis/sim/track/strip_reco/posrelation/data/blind_unweighted/garfield_posrelation_blind_unweighted_AIinit.C("result/sim/microtpc/posrelation/prepared.root")'
root -l -b -q 'analysis/sim/track/strip_reco/posrelation/data/joint/garfield_posrelation_joint_AIinit.C("result/sim/microtpc/posrelation/prepared.root","",true)'
root -l -b -q 'analysis/sim/track/strip_reco/posrelation/data/cross_a5/garfield_posrelation_cross_a5_AIinit.C("result/sim/microtpc/posrelation/prepared.root")'

# 3. 统一配对比较与绘图
root -l -b -q 'analysis/sim/track/strip_reco/posrelation/data/garfield_posrelation_comparison_AIinit.C({"result/sim/microtpc/posrelation/blind_weighted.root","result/sim/microtpc/posrelation/blind_unweighted.root","result/sim/microtpc/posrelation/joint_weighted.root","result/sim/microtpc/posrelation/cross_a5.root"},"result/sim/microtpc/posrelation/comparison.root")'
root -l -b -q 'analysis/sim/track/strip_reco/posrelation/plot/garfield_posrelation_plot_AIinit.C("result/sim/microtpc/posrelation/comparison.root")'
```
