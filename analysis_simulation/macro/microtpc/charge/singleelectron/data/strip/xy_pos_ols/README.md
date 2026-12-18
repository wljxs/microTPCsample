# 单电子 XY 位置分辨与五层电荷（单读出条 OLS）

沿用 [MatrixUtils.h](../../../../../../../pubilc/MatrixUtils.h) `Whiten(A,VwaveOLS)`；共用准备、独立方法、
核对 `prepared_file`/`event`。

## 入口与产物

- 共享头 [SeStripTemplate_AIinit.h](SeStripTemplate_AIinit.h)（141 行）：`SeGlobalModel`（全局 `A/M`）与
  `SeStripGrid`（`du/v` 边界、稀疏标记、物理 `TMatrixD[iu][iv]` 格 `A/M`）；`LoadSeGlobalModel`、
  `LoadSeStripGrid` 校验维度并按值返回，缺失或维度错误抛异常。
- 共享头 [SeStripSolver_AIinit.h](SeStripSolver_AIinit.h)（482 行）：验证事例与输出树字段绑定、单条
  `M·w` 求解与 `j=1..27` 相对残差、signed/clipped 质心累加、`Emit/Crosstalk/Total` 电荷与汇总统计、
  逐事例结果树、位置/电荷/残差汇总树及方法元数据写出。
- [prepare](garfield_se_strip_xy_ols_prepare_AIinit.C)：`tree/tree2/tree3` 对齐、`ne>0`、`event%2` 分训/验；
  原 28 点分支不变，新增 `z0`（tree3）、`te1`（tree2）、140 点 5 ns 波形 `x_wave_5ns[5][140]`、
  `y_wave_5ns[5][140]`（Y 同 `y_wave` 取负，`5ns[5j]` 与 25 ns 采样一致）→ `prepared.root`（未改动）。
- [response](garfield_se_strip_xy_ols_response_AIinit.C)（227 行）：仅生成 `global_ols_X/Y`、
  `linear_2p_X/Y`、`bspline_3p_X/Y` 三组表，移除旧 z 响应表 → `response.root`。
- [area_centroid](area_centroid/garfield_se_strip_xy_ols_area_centroid_AIinit.C)（72 行）：`s=0..4`、
  `j=1..27` 面积质心，无电荷 → `area_centroid.root`。
- [global_ols](global_ols/garfield_se_strip_xy_ols_global_AIinit.C)（91 行）：五根条均用中心条 `s=2`
  的全局 `M` 解五层电荷 → `global_ols.root`。
- [linear_2p_ols](linear_2p_ols/garfield_se_strip_xy_ols_linear_2p_AIinit.C)（117 行）：`s=1..3`、
  `|\Delta u|<0.40`、`nu=8`、`f=1-|\Delta u|/0.40` → `linear_2p_ols.root`。
- [bspline_3p_ols](bspline_3p_ols/garfield_se_strip_xy_ols_bspline_3p_AIinit.C)（117 行）：`s=1..3`、
  `|\Delta u|<0.60`、`nu=12` 三周期二次样条 → `bspline_3p_ols.root`。
- [comparison](garfield_se_strip_xy_ols_comparison_AIinit.C)（273 行）：汇总位置、电荷、相对波形残差；
  混批或事例序列不一致直接拒绝且不建输出 → `comparison.root`。

## 定义

- `VwaveOLS` 为 28×28 对角矩阵，`j=1..27` 为 1、`j=0` 为 0；每格每层 `A(j,l)=Σw_s(j)/Σ(f·ne)`，`Whiten` 得 `M`。
- X：`Δu=x0-x_s`，`v=y0` 分 5 格；Y：`Δu=y0-y_s`，`v=x0` 分 4 格；参考条中心 `0.60/1.00/1.40 mm`。
- 样条 `f=(u<0.5)?(0.75-u^2):0.5(1.5-u)^2`，`u=|\Delta u|/0.40`。
- 任一层训练数 `<10` 或 `Whiten` 失败整格回退 global `A/M` 并置 `cell_sparse=1`；
  `cell_cond` 为最终 `27×5` A 的 `σmax/σmin`。
- 位置：真发射层 `q_s[layer]` 对参与条做 signed 或 clipped(`max(q,0)`) 质心；分母阈值 `1e-12`，
  无效者排除统计；单位 μm，对照 `x0/y0`。
- 电荷：`Emit=q[layer]-ne`、`Crosstalk` 为四非发射层合并、`Total=Σ_l q[l]-ne`，单位 e；
  残差 RMS 按 `||w_s-Aq_s||/||w_s||`（`j=1..27`）。
- 层界与层中心：`tier_lower={0.1,1.04518196,2.09036393,3.13554589,4.18072785}`、
  `tier_upper={1.04518196,2.09036393,3.13554589,4.18072785,5.0}`、
  `tier_center={0.57259098,1.56777295,2.61295491,3.65813687,4.59036393}`（与 `simulation_metadata` 一致）。

## 全量结果（49,792 输入 → 24,896 训练 / 24,896 验证）

正式产物位于仓库根下 `analysis_simulation/result/microtpc/charge/singleelectron/`
`sampled/layered/templates_uniform/dlc560/tau50ns/dt25ns/strip_xy_pos_ols`。
重构后全量重跑 response、4 方法与 comparison：保留 3 组响应表 390 个对象逐项 `maxAbsDiff=0`；
4 方法 `events`（24,896）、`summary`、`charge_summary`、`fit_summary` 与 comparison 全树
逐值 `maxAbsDiff=0`、NaN 掩码一致；仅 response 删除 4 个旧 z 目录并更新 `definition` 文本。
全部状态 `success`，`method_count=4`，`cell_sparse=0/0/0/0`，无回退，`fallback_count=0`。
`cell_count` 范围：linear X `203–295`、linear Y `266–368`、bspline X `203–295`、bspline Y `266–368`。
`cell_cond` 范围（中位）：linear X `71.18–177.19 (91.09)`、linear Y `92.25–185.83 (99.12)`，
bspline X `71.19–418.66 (97.08)`、bspline Y `29.23–247.44 (99.07)`。

- 位置 RMSE（μm，对照 `x0/y0`，signed / clipped 总计）：X area `127.48/118.97`，global `311.47/126.49`，
  linear `148448/113.32`，bspline `4525.82/130.65`；Y area `79.81/79.93`，global `82.82/82.51`，
  linear `89.17/85.29`，bspline `382.25/102.28`。逐层 L0–L4 与 bias/std 见 `comparison.root data/summary`。
- 五层电荷 `Total` RMSE（e，X/Y）：global `178.40/83.21`，linear `57.13/60.79`，bspline `82.72/107.56`；
  完整 Emit/Crosstalk/Total 见 `data/charge_summary`。相对波形残差 RMS（X/Y）：global `0.1727/0.2036`，
  linear `0.1517/0.1334`，bspline `0.1398/0.1932`。
- 物理解释：模拟波形按漂移终点 `xe1/ye1` 定条与相位，本任务书按初始 `x0/y0` 建表与评估；五层电荷分解病态
  使 signed 质心分母可贴近零。两问题需研究者确认；当前结果按任务书 `x0/y0` 严格保存，signed/clipped 均保留。

```bash
source /home/wljxs/Software/root/bin/thisroot.sh
M=analysis_simulation/macro/microtpc/charge/singleelectron/data/strip/xy_pos_ols
S=simulation_dlc560/result/sampled/raw/templates_uniform/tiers
W=$(mktemp -d /tmp/se-strip-xy-ols-XXXXXX); P=$W/prepared.root; Q=$W/response.root
root -l -b -q "$M/garfield_se_strip_xy_ols_prepare_AIinit.C(\"$S\",\"$P\",0)"
root -l -b -q "$M/garfield_se_strip_xy_ols_response_AIinit.C(\"$P\",\"$Q\")"
root -l -b -q "$M/area_centroid/garfield_se_strip_xy_ols_area_centroid_AIinit.C(\"$P\",\"$W/area_centroid.root\")"
root -l -b -q "$M/global_ols/garfield_se_strip_xy_ols_global_AIinit.C(\"$P\",\"$Q\",\"$W/global_ols.root\")"
root -l -b -q "$M/linear_2p_ols/garfield_se_strip_xy_ols_linear_2p_AIinit.C(\"$P\",\"$Q\",\"$W/linear_2p_ols.root\")"
root -l -b -q "$M/bspline_3p_ols/garfield_se_strip_xy_ols_bspline_3p_AIinit.C(\"$P\",\"$Q\",\"$W/bspline_3p_ols.root\")"
root -l -b -q "$M/garfield_se_strip_xy_ols_comparison_AIinit.C({\"$W/area_centroid.root\",\
\"$W/global_ols.root\",\"$W/linear_2p_ols.root\",\"$W/bspline_3p_ols.root\"},\"$W/comparison.root\")"
root -l -b -q "$M/garfield_se_strip_layer_template_5ns_AIinit.C(\"$P\",\"$W/strip_layer_template_5ns.root\")"
root -l -b -q "$M/garfield_se_strip_subz_template_5ns_AIinit.C(\"$P\",\"$W/strip_subz_template_5ns.root\")"
```

## 5 ns 统一分箱模板（本轮未改动）

- [garfield_se_strip_layer_template_5ns_AIinit.C](garfield_se_strip_layer_template_5ns_AIinit.C)：读 `prepared.root`
  `data/training`（24,896）→ `strip_layer_template_5ns.root`；`global_X/Y/wave5ns`(140×5)、`strip_layer_X/Y` 的
  `cell_<iu>_<iv>/wave5ns`(140×5)、`du/v_edges`、全精度 `tier_lower/upper/center`；行 `m=5*j` 与旧
  `global_ols_X/Y/A`、`linear_2p_X/Y/cell/A` 逐项 `maxAbsDiff=0`。
- [garfield_se_strip_subz_template_5ns_AIinit.C](garfield_se_strip_subz_template_5ns_AIinit.C)：同输入 →
  `strip_subz_template_5ns.root`；`strip_subz_X/Y` 的 `cell_<iu>_<iv>/wave5ns`(140×50)、`cell_zbin_count`(50/父矩阵)、
  圆整 8 位 `tier_lower/upper`、`nz_sub=10`；行 `m=5*j` 对旧 `linear_2p_X/Y_zbin/cell/A_zbin` `maxAbsDiff=0`，
  空桶 0、最小桶 X 11/Y 15。
