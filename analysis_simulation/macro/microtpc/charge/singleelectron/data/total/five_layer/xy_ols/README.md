# 单电子五层纯 OLS + A 矩阵重建（X 总波形，templates_uniform 电离层单周期 4×5 分格）
输入 `simulation_dlc560/result/sampled/raw/templates_uniform/tiers` 的 `tier0..4.root`（无噪，共 49792 条）；
`tree` 波形/ne/layer/event，`tree2` 含 `te1`，`tree3` 含 `x0,y0,z0`。
每层 `sigx0_conv..sigx4_conv`（140 点）沿 5 条 X 读出条求和得 `total_signal_5ns[m]=Σ_s sigx{s}_conv[m]`（m=0..139，5 ns）；
旧 28 点 `total_signal[j]=total_signal_5ns[5j]`（j=0..27，25 ns 步长，0–675 ns，保持 X 原极性）；
`x0,y0,z0` 取 `tree3`（mm），`te1` 取 `tree2`（ns）。
分层训练/验证：`(layer, event)` 唯一、`ne>0`，`event%2==0` 训练（24896），奇数验证（24896）。
OLS：`A` 为 28×5 单位电子响应（训练逐层 `Σwave/Σne`），仅用 `j=1..27` 经
`SimAnalysis::Whiten(A,VwaveOLS)` 求 `M(5×28)`；`VwaveOLS` 仅 `j=1..27` 对角为 1，`M` 第 0 列恒 0。
均匀分格：`(x0,y0) ∈ [0.80,1.20]×[0.80,1.20] mm` 均分 `4×5`（`nx=4, ny=5`）；
`ix=clamp(int((x0-0.80)/0.40*nx),0,nx-1)`，`iy=clamp(int((y0-0.80)/0.40*ny),0,ny-1)`，`cell=iy*nx+ix`。
`response.root`：`data/global_ols/{A,M}`；`data/cell_grid/{nx,ny,x_edges,y_edges,cell_layer_count,cell_sparse,cell_gain}`
及 `cell_<ix>_<iy>/{A,M}`（完整分区拟合矩阵）。稀疏判定：格内任一层训练数 `<10` 时整格回退全局 `A/M`、`g_cell=1`。
增益对照：`g_cell = Σ_i (wave_i·(ne_i·A_global[:,l_i])) / Σ_i ||ne_i·A_global[:,l_i]||²`（`j=1..27`），
`A_gain = g_cell * A_global`、`M_gain = M_global / g_cell`；方法宏直接读 `cell_gain`，不另存矩阵。
5 ns z 响应（无人工展宽）：逐层线性回归 `dt_dz[l]=cov(z0,te1)/var(z0)`（全量 L0..L4=
`[23.720994,23.950808,23.960797,23.889233,23.940644] ns/mm`）；训练电子按 `Δt_align=(tier_center[l]-z0)*dt_dz[l]` 对齐
到层中点，对每条例事 140 点 `total_signal_5ns` 在 m=0..139 等距格点建自然三次样条（M0=M139=0，Thomas），
按 `s=m-Δt_align/5.0`（`0≤s≤139` 样条求值、`s=139` 取末点，越界 0）逐层平均写入
`data/global_zmid5ns_cubic/{A5ns(140×5),dt_dz,tier_lower,tier_upper,tier_center,dt_5ns=5.0}` 与
`data/cell_grid_zmid5ns_cubic/cell_<ix>_<iy>/A5ns`（稀疏格回退全局）。
10 子 z 桶零插值：`iz=clamp(floor((z0-z_low)/(z_high-z_low)*nz_sub),0,nz_sub-1)`（`nz_sub=10`，列 `layer*10+iz`），
原样累加 28 点 `total_signal` 与 `ne`，写入 `data/global_zbin/{A_zbin(28×50),nz_sub=10,tier_lower,tier_upper}`、
`data/cell_grid_zbin/{cell_zbin_count(20×50),cell_zbin_sparse(20×50),cell_<ix>_<iy>/A_zbin(28×50)}`；空桶回退
`global_zbin` 对应列（全量计数 11–41，空桶 0）。
指标：`Emit=q[layer]-ne`；`Crosstalk` 为 4 个非发射层 `q` 合并；`Total=Σ_l q[l]-ne`（单位 e）；
Bias=均值，SD=样本标准差，RMSE=√(Σx²/N)；方法结果输出 `data/events`、9 项总指标与 `layer_emit_*` 逐层向量。
## 宏文件（无 .root/中间文件）
- `SeTotalCommon_AIinit.h`（382 行）：共享 `SeTotalGlobalModel`/`SeTotalCellGrid` 结构、按值返回加载函数与
  物理 `[ix][iy]` 存储、`LocateSeTotalCell`/`EvaluateSeTotalOls`、输入输出绑定及 summary/逐层向量写出。
- `garfield_five_layer_xy_ols_prepare_AIinit.C`（172 行）：`tree`+`tree2`+`tree3` → `prepared.root`
  （新增 `z0/te1/total_signal_5ns`）。
- `garfield_five_layer_xy_ols_response_AIinit.C`（357 行）：保留旧 28 点输出，新增 5 ns 自然三次样条 zmid 与 10 子 z 桶响应 → `response.root`。
- `global_ols/garfield_five_layer_xy_ols_global_AIinit.C`（80 行）、
  `cell_ols/garfield_five_layer_xy_ols_cell_AIinit.C`（84 行）、
  `cell_gain_ols/garfield_five_layer_xy_ols_cell_gain_AIinit.C`（84 行）：方法宏，
  签名 `(prepared,response,output[,maxEntries])`。
- `garfield_five_layer_xy_ols_comparison_AIinit.C`（145 行）`(resultFiles,outputFile)`：接收 ≥2 方法结果，按 `prepared_file` 与
  `event` 序列核对一致后汇总 `data/summary`（每方法 1 行）；混批（prepared_file 不一致）直接报错且不写输出。
- prepare/response/comparison 与 `prepared.root`/`response.root` 保持不变；重构后三方法按全量 24896 验证事例重跑并重新生成
  `comparison.root`，逐事例 `events`、summary 向量、`layer_emit_*`、元数据及 comparison 3 行汇总对照旧基线
  `maxAbsDiff=0`，NaN 掩码、分支布局与比较字段一致。
## 运行（仓库根目录）
```bash
source /home/wljxs/Software/root/bin/thisroot.sh
M=analysis_simulation/macro/microtpc/charge/singleelectron/data/total/five_layer/xy_ols
T=simulation_dlc560/result/sampled/raw/templates_uniform/tiers
A=analysis_simulation/result/microtpc/charge/singleelectron/sampled/layered
O=$A/templates_uniform/dlc560/tau50ns/dt25ns/five_layer_x0y0_4x5_ols
P=$M/garfield_five_layer_xy_ols_prepare_AIinit.C
root -l -b -q "$P(\"$T\",\"$O/prepared.root\",0)"
root -l -b -q "$M/garfield_five_layer_xy_ols_response_AIinit.C(\"$O/prepared.root\",\"$O/response.root\")"
G=$M/global_ols/garfield_five_layer_xy_ols_global_AIinit.C
C1=$M/cell_ols/garfield_five_layer_xy_ols_cell_AIinit.C
C2=$M/cell_gain_ols/garfield_five_layer_xy_ols_cell_gain_AIinit.C
root -l -b -q "$G(\"$O/prepared.root\",\"$O/response.root\",\"$O/global_ols.root\")"
root -l -b -q "$C1(\"$O/prepared.root\",\"$O/response.root\",\"$O/cell_ols.root\")"
root -l -b -q "$C2(\"$O/prepared.root\",\"$O/response.root\",\"$O/cell_gain_ols.root\")"
K=$M/garfield_five_layer_xy_ols_comparison_AIinit.C
L="\"$O/global_ols.root\",\"$O/cell_ols.root\",\"$O/cell_gain_ols.root\""
root -l -b -q "$K({$L},\"$O/comparison.root\")"
```
可选末参：prepare 每层最大条目数（默认 0=全量），方法宏最大验证条目数（默认 0=全量）；状态存 `data/*_status`。
## 结果（全量 N=24896，fallback 全 0，sparse=0，`layer_count` 203–295，`g_cell` 0.932167–1.06855）
| method | N | fb | Emit B/SD/RMSE | Xtalk B/SD/RMSE | Total B/SD/RMSE |
|---|---|---|---|---|---|
| global_ols | 24896 | 0 | 0.497 / 153.290 / 153.288 | -0.110 / 162.366 / 162.365 | 0.058 / 34.057 / 34.057 |
| cell_ols | 24896 | 0 | 1.142 / 152.027 / 152.029 | -0.203 / 162.922 / 162.921 | 0.329 / 26.869 / 26.870 |
| cell_gain_ols | 24896 | 0 | 0.556 / 151.362 / 151.360 | -0.101 / 162.120 / 162.119 | 0.152 / 27.186 / 27.186 |
逐层 Emit RMSE（L0..L4）：global `211.074/107.297/61.698/124.662/205.212`；cell `209.608/104.829/59.737/122.887/204.959`；
cell_gain `208.119/104.559/58.138/122.530/204.818`。完整逐层向量在 `data/layer_emit_{bias,sd,rmse}`。
z 响应校验：`dt_5ns=5.0`、`A5ns(140×5)`、`A_zbin(28×50)`、cubic/zbin 20/20 格有效、10 子 z 桶计数 11–41/空桶 0；
旧 28 点键与三方法回归 `maxAbsDiff=0`。
