# 20° 斜入射径迹单读出条路径平均 XY 位置与五层电荷（xy_pos_seg）

## 结构与输入
- 正式目录 `result/sim/microtpc/charge/track1/data/strip/inclined_x20_y20/\
tau50ns/dt25ns/xy_pos_seg_noiseless/`：`prepared.root`、5 个 `<method>.root` 与 `comparison.root`。
- 准备入口复用未改动的 `track1/data/strip/xy_pos/garfield_track_strip_xy_ols_prepare_AIinit.C`，输入
  `simulation_dlc560/result/sampled/raw/tracks/without_delta/inclined_x20_y20/events.root`；`data/events` 含 `event`、
  `x_wave/y_wave[nStrips][28]`（25 ns、条号 s、j=0..27）；`data/` 含 `pitch=0.4 mm`、`n_strips=20`、`tierCenter[5]`（全精度）、真值
  `track_mid_x/y`（z=2.5 mm）、`kx/ky`、`tier_avalanche_ne[5]`；条中心 `u_s=(s+0.5)*pitch`。
- 单电子 5 ns 模板在 `singleelectron/sampled/layered/templates_uniform/dlc560/tau50ns/dt25ns/strip_xy_pos_ols/`：
  `strip_layer_template_5ns.root`（全精度 tier 的 `strip_layer_{X,Y}`）与 `strip_subz_template_5ns.root`（圆整 8 位 tier 的
  `strip_subz_{X,Y}`）；均含 `global_{X,Y}/wave5ns(140×5)`。
- 4 个头文件（顶层、按值返回、中文注释字段与单位、行宽 ≤120）：
  - `TrackLineFit_AIinit.h`（48 行）：`TrackLine{mid,slope,valid}`；`FitTrackLine(z,u,charge,zRef)` 按有限且 `charge>0` 层加权拟合，
    `validCount<2` 或 `det<=1e-12` 返回 NaN/无效；`QuietNaN()`。
  - `StripLayerTemplate_AIinit.h`（136 行）：`StripLayerTemplate{duCenters,vMin,vPeriod,tierLower,Upper,Center[5],
    wave5ns[iu][iv]}`；`LoadStripLayerTemplate` 校验 140×5 与长度 5 抛异常；`LoadGlobalTemplate25ns` 返回
    `A27(row,l)=wave5ns[5*(row+1)][l]`；`EvalLayerTemplate25ns`。
  - `StripSubZTemplate_AIinit.h`（132 行）：`StripSubZTemplate{duCenters,vMin,vPeriod,tierLower,Upper[5],nSubZBins,
    wave5ns[iu][iv]}`；`LoadStripSubZTemplate` 校验 `nz_sub=10`、140×50、tier 长度 5；`EvalSubZTemplate25ns` 以
    `iz=clamp(floor((z-lower)/(upper-lower)*10),0,9)` 取列 `layer*10+iz`。
  - `StripLayerSolver_AIinit.h`（261 行）：`kNLayers=5,kNSamples=28,kSignalSamples=27,kZRef=2.5,kDuHalf=0.40,
    kPathSamples=20,kPositionDenominator=1e-12`；`LayerRecoResult{pos[5],charge[5]}`；`SolveGlobalNNLS`、
    `SolveLayerSegmentNNLS`、`SolveSubZSegmentNNLS`、`SolvePathSegmentNNLS<Table>`；盲迭代共用 `SolveIterativePathNNLS<Table>`。
- 顶层共享文件：README.md、4 个头文件与 comparison/delta_diagnosis 宏；5 个 NNLS 方法宏位于 `nnls/` 下
  （子目录 `global/`、`seg_truth_layer/`、`seg_iter_layer/`、`seg_truth_subz/`、`seg_iter_subz/`），方法简名作为子目录名。
- 5 个方法宏（同签名 `(preparedFile, templateFile, outputFile)`，入口函数与文件同名，输出 `<method>.root`，行宽 ≤120）：
  - `nnls/global/garfield_track_strip_xy_seg_global_nnls_AIinit.C`（122 行）→ `global_nnls.root`
  - `nnls/seg_truth_layer/garfield_track_strip_xy_seg_truth_layer_nnls_AIinit.C`（125 行）→ `seg_truth_layer_nnls.root`
  - `nnls/seg_iter_layer/garfield_track_strip_xy_seg_iter_layer_nnls_AIinit.C`（124 行）→ `seg_iter_layer_nnls.root`
  - `nnls/seg_truth_subz/garfield_track_strip_xy_seg_truth_subz_nnls_AIinit.C`（126 行）→ `seg_truth_subz_nnls.root`
  - `nnls/seg_iter_subz/garfield_track_strip_xy_seg_iter_subz_nnls_AIinit.C`（126 行）→ `seg_iter_subz_nnls.root`
- 比较入口 `garfield_track_strip_xy_seg_comparison_AIinit.C`（528 行）：固定顺序读 5 个结果，校验 `solve_status`、`method_name` 顺序、
  `prepared_file`、`template_file` 与 `count`；输出 `data/position_summary`（90 行=5×2×9）、`data/charge_summary`（60 行=5×2×6），无
  `fit_summary`；校验失败写 stderr 直接返回且不创建输出。
- 元数据：每方法 `solve_status`（failed→success）、`method_name`、`prepared_file`、`template_file`、`definition`、`count`、
  `has_layers=1`、`has_charge=1`，2 个 iter 另含 `iter_unconverged_count`；比较含 `compare_status`、`prepared_file`、
  `layer_template_file`、`subz_template_file`、`definition`、`method_0..4`、`method_count=5`、`count`、`z_ref_mm=2.5`；每方法树恰
  7 Branch：`event`、`x/y_layer_mm[5]`、`x/y_charge_layer[5]`、`x/y_track_mm`；无效层位置/track 写 `QuietNaN()`，电荷始终写出。

## 路径平均 NNLS 与模板
- 每层沿真值或迭代直线取 20 个等距 z 中点 `z_m=lower+(m+0.5)*(upper-lower)/20`；条 s 在层 l 权重 `f_A=1-|Δu_m|/0.40`（仅 `|Δu_m|<0.40`），
  `W=Σ_m f_A`，活跃层 `W>0`；模板 `A_sl=(Σ_m f_A*A_unit(27))/W`；每条对活跃层组装 27×k 矩阵，用 `SimAnalysis::SolveNNLSLawHanson` 解
  `q_sl>=0`（样本 j=1..27）。
- layer 模板：`strip_layer_{X,Y}` cell `wave5ns(140×5)`，采样 `5*(row+1)` 取 j=1..27；v 周期折叠
  `vFold=vMin+(vRaw-vPeriod*floor(vRaw/vPeriod))` 得 iv；Δu 在同 iv 相邻 du 格中心间线性插值（端点钳制），边界与插值顺序复刻旧 `EvalLinear2pCol`。
- subz 模板：`iz` 取 10 子桶，列 `layer*10+iz`，`wave5ns(140×50)` 同采样 `5*(row+1)` 插值；`strip_layer` tier 为全精度
  simulation_metadata 值，`strip_subz` tier 为 zbin 圆整 8 位值；prepared `tierCenter` 全精度用于层拟合；`du_edges/v_edges` 同旧 response。
- 层电荷 `Q_l=Σ_s q_sl`，层位置 `u_l=Σ_s max(q_sl,0)*u_s/Σ_s max(q_sl,0)`（分母 `<=1e-12` 写 NaN，未活跃层 pos NaN/charge 0）；
  track 用有限层按 `Q_l>0` 加权直线在 `z_ref=2.5 mm` 处值（有效层>=2 且 det `>1e-12`，否则 NaN）。
- 真值方法仅用真值直线 `b=track_mid-k*2.5` 路由（X: u=x,v=y；Y: u=y,v=x），track 取层位置/电荷加权 `FitTrackLine` 值。iter 零真值读取：
  `SetBranchStatus("*",0)` 后仅启 `event,x_wave,y_wave`；
  global NNLS 得初值 `(x_mid,kx,y_mid,ky)`（模板 `global_{X,Y}/wave5ns` 与 `FitTrackLine`）；
  共用 `SolveIterativePathNNLS<Table>`：最多 10 轮、阻尼 0.5、两方向 Gauss-Seidel 用当前直线路径 NNLS 更新；收敛 `max(|Δmid|)<0.0005`
  且 `max(|Δk|)*2.5<0.0005`（mm）；初值无效/未收敛计 `iter_unconverged_count`；最终层由最终直线再解路径，track 取最终直线 `z_ref=2.5 mm` 处中点。

## 运行（仓库根目录；maxEntries=0 全量）
```bash
source /home/wljxs/Software/root/bin/thisroot.sh && export PATH=/home/wljxs/Software/root/bin:$PATH
M=analysis/sim/macro/microtpc/charge/singleelectron/data/strip/xy_pos_ols
T=analysis/sim/macro/microtpc/charge/track1/data/strip/xy_pos_seg
P=analysis/sim/macro/microtpc/charge/track1/data/strip/xy_pos/\
garfield_track_strip_xy_ols_prepare_AIinit.C
S=result/sim/microtpc/charge/singleelectron/sampled/layered/templates_uniform/\
dlc560/tau50ns/dt25ns/strip_xy_pos_ols
O=result/sim/microtpc/charge/track1/data/strip/inclined_x20_y20/tau50ns/dt25ns/\
xy_pos_seg_noiseless
G=garfield_track_strip_xy_seg; L=$S/strip_layer_template_5ns.root; Z=$S/strip_subz_template_5ns.root
root -l -b -q "$P(\"simulation_dlc560/result/sampled/raw/tracks/without_delta/\
inclined_x20_y20/events.root\",\"$O/prepared.root\",0)"
root -l -b -q "$M/garfield_se_strip_layer_template_5ns_AIinit.C(\"$S/prepared.root\",\"$L\")"
root -l -b -q "$M/garfield_se_strip_subz_template_5ns_AIinit.C(\"$S/prepared.root\",\"$Z\")"
meth(){ root -l -b -q "$T/nnls/$1/${G}_${2#seg_}_AIinit.C(\"$O/prepared.root\",\"$3\",\"$O/$2.root\")"; }
meth global global_nnls "$L"
meth seg_truth_layer seg_truth_layer_nnls "$L"
meth seg_iter_layer seg_iter_layer_nnls "$L"
meth seg_truth_subz seg_truth_subz_nnls "$Z"
meth seg_iter_subz seg_iter_subz_nnls "$Z"
F="\"$O/global_nnls.root\",\"$O/seg_truth_layer_nnls.root\",\"$O/seg_iter_layer_nnls.root\",\
\"$O/seg_truth_subz_nnls.root\",\"$O/seg_iter_subz_nnls.root\""
root -l -b -q "$T/${G}_comparison_AIinit.C({$F},\"$O/comparison.root\")"
```
## 结果（10,000 事例；残差 reco-truth，Bias/Std/RMSE 单位 μm）
| method | X Bias/Std/RMSE | Y Bias/Std/RMSE | X/Y slope_q RMSE (mrad) | unconverged |
|---|---|---|---|---|
| global_nnls | 17.64 / 28.97 / 33.92 | 4.83 / 22.05 / 22.58 | 39.83 / 19.39 | - |
| seg_truth_layer_nnls | 6.48 / 23.84 / 24.70 | 1.86 / 26.45 / 26.51 | 24.02 / 20.57 | - |
| seg_iter_layer_nnls | 7.98 / 25.65 / 26.86 | 1.89 / 21.14 / 21.23 | 26.59 / 16.45 | 204 |
| seg_truth_subz_nnls | 2.32 / 32.51 / 32.59 | -4.00 / 48.91 / 49.07 | 34.40 / 31.29 | - |
| seg_iter_subz_nnls | 4.90 / 27.32 / 27.75 | -0.11 / 22.74 / 22.74 | 32.85 / 17.26 | 1488 |

| method | X Total charge Bias/Std/RMSE (e) | Y Total charge Bias/Std/RMSE (e) |
|---|---|---|
| global_nnls | 4463.71 / 1093.16 / 4595.61 | 1911.73 / 512.90 / 1979.33 |
| seg_truth_layer_nnls | 353.06 / 239.55 / 426.65 | -49.01 / 293.65 / 297.70 |
| seg_iter_layer_nnls | 348.25 / 240.49 / 423.21 | -99.52 / 314.87 / 330.21 |
| seg_truth_subz_nnls | 312.64 / 312.83 / 442.26 | 695.10 / 675.81 / 969.45 |
| seg_iter_subz_nnls | 306.89 / 294.48 / 425.31 | 538.67 / 540.25 / 762.90 |

- 核对：5 方法 `solve_status=success`、`count=10000`、7 Branch 精确、元数据键齐全、`template_file` 分别为 layer/subz 模板路径；iter
  `iter_unconverged_count` 204（layer）/1488（subz）；`comparison.root` `compare_status=success`、`method_count=5`、
  `count=10000`、`z_ref_mm=2.5`、位置 90 行、电荷 60 行、无 `fit_summary`；旧 zcubic 方法与结果均已移除。
- 验证：新模板与旧 `response.root` 在 25 ns 采样 `m=5*j`（j=0..27）的 global/layer/subz 全 cell 全列全层 `maxAbsDiff=0`；两模板 global 相同、
  edges 相等、subz 计数与旧一致（空桶 0、最小桶 X 11/Y 15）；5 方法 10,000 事例 7 Branch 对映射旧基线 `event` 完全相等、double `maxAbsDiff=0`、NaN 掩码差 0；
  comparison 90/60 行对旧 126/84 映射比较整数/NaN 完全一致、double `maxAbsDiff=0`。
- 观测：全部方法 `x/y_track_mm` 无 NaN、无总电荷为 0 事例；层位置 NaN 层数（X/Y）：global `34/9`、truth layer `91/23`、
  iter layer `110/21`、truth subz `432/94`、iter subz `505/89`；track/slope 行 `valid_count=10000`，按 `count-valid_count` 计，
  `gaus_status/gaus_core_status` 全 0。
- 观测：`global_nnls` 的 X/Y 总电荷偏置与 RMSE 最大（X `+4463.71/4595.61 e`、Y `+1911.73/1979.33 e`），X track RMSE `33.92 μm` 也最大；
  layer 方法明显降低总电荷偏置与 track RMSE（truth X/Y `24.70/26.51 μm`、Y Total RMSE `297.70 e`；iter `26.86/21.23 μm`、`330.21 e`）。
- 观测：subz 模板未改善 Y 重建（truth subz Y track RMSE `49.07 μm`、Y Total RMSE `969.45 e`，高于无细分 layer truth 的 `26.51 μm`/
  `297.70 e`），盲迭代 X/Y track RMSE 为 `27.75/22.74 μm`（未收敛 1488）；此差异属当前模板与样本的数值观测，不能仅凭此判定 z 响应物理模型正确或错误。
