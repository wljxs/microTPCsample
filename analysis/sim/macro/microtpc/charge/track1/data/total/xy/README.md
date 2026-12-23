# 径迹纯 OLS + 单电子 4×5 响应重建（无噪拆分版）
## 结构与输入
- prepare(trackFile,outputFile[,maxEntries=0]) -> prepared.root；顶层共享文件（README.md、TrackTotalSolver/Template_AIinit.h、
  prepare/comparison/delta_diagnosis 宏）位于本目录；六个 OLS 方法宏位于 `ols/` 下（子目录 `global/`、`mid_cell/`、
  `seg_cell/`、`seg_cell_gain/`、`seg_cell_zcubic/`、`seg_cell_zbin/`），方法简名作为子目录名；
  方法签名 (prepared,response,output) -> <method>.root。
- comparison(resultFiles,outputFile) 校验 prepared_file 与 event 序列一致；混批报错不写输出；方法数≥2（当前 6）。
- 输入 .../tracks/without_delta/{normal,inclined_x20_y20}/events.root：tree=event/types/waveforms_conv/
  tier_avalanche_ne/kx/bx/ky/by/track_mid_x/y；simulation_metadata=tierLower/tierUpper/tierCenter。
- 响应：data/cell_grid/{nx,ny,x_edges,y_edges,cell_sparse,cell_gain}；
  data/global_zmid5ns_cubic/{A5ns(140×5),dt_dz,tier_center,tier_lower,tier_upper,dt_5ns} 与
  data/cell_grid_zmid5ns_cubic/cell_<ix>_<iy>/A5ns；data/global_zbin/{A_zbin(28×50),nz_sub=10,tier_lower,tier_upper} 与
  data/cell_grid_zbin/{cell_zbin_count(20×50),cell_zbin_sparse(20×50),cell_<ix>_<iy>/A_zbin(28×50)}；格数动态读取。
- 观测 y[j]=Σ_{types[s]==0} waveforms_conv[s][5j](j=0..27)，真值 q_true=tier_avalanche_ne；
  折叠 xFold=xMin+mod(x-xMin,Px)（y 同理，xMin=yMin=0.80、Px=Py=0.40 mm，clamp 格号）；
  VwaveOLS：j=1..27 权重 1、j=0 权重 0；纯 OLS 为 SimAnalysis::Whiten(A,VwaveOLS).M*y。
- prepared.root：data/prepare_status/count/track_file 与 data/observations；method：solve_status/method_name/
  prepared_file/response_file、data/charges、data/summary(6 行)；comparison：compare_status/prepared_file/
  method_%d/method_count、data/summary；六方法(method 0..5)：global_ols=M_global；mid_cell_ols=tierCenter 落格 A；
  seg_cell_ols=100 中点落格 A 平均；seg_cell_gain_ols=100 点增益平均；seg_cell_zcubic_ols=100 中点落格 A5ns 按
  Δt_k=(z_k-tier_center[l])*dt_dz[l] 在 s=5j-Δt_k/5.0 自然三次样条求值（越界 0，稀疏格回退 global A5ns）后平均；
  seg_cell_zbin_ols=100 中点落格按 iz=clamp(floor((z_k-z_low)/(z_high-z_low)*nz_sub),0,nz_sub-1) 取原样 28 点列
  （空桶 cell_zbin_sparse 回退 global_zbin 对应列并记 fallback）平均。
## 运行（仓库根目录；maxEntries=0 全量）
```bash
source /home/wljxs/Software/root/bin/thisroot.sh; A=result/sim/microtpc/charge
M=analysis/sim/macro/microtpc/charge/track1/data/total/xy
T=simulation_dlc560/result/sampled/raw/tracks/without_delta; B=$A/track1/data/total
S=$A/singleelectron/sampled/layered/templates_uniform/dlc560/tau50ns/dt25ns
R=$S/five_layer_x0y0_4x5_ols/response.root
N="global_ols mid_cell_ols seg_cell_ols seg_cell_gain_ols seg_cell_zcubic_ols seg_cell_zbin_ols"
for tag in normal inclined_x20_y20; do O=$B/$tag/tau50ns/dt25ns/xy_ols_4x5_noiseless
  root -l -b -q "$M/garfield_track_xy_ols_prepare_AIinit.C(\"$T/$tag/events.root\",\"$O/prepared.root\",0)"
  for n in $N; do F=$M/ols/${n%_ols}/garfield_track_xy_ols_${n%_ols}_AIinit.C
    root -l -b -q "$F(\"$O/prepared.root\",\"$R\",\"$O/$n.root\")"
  done
  L=""; for n in $N; do L="$L,\"$O/$n.root\""; done
  root -l -b -q "$M/garfield_track_xy_ols_comparison_AIinit.C({${L#,}},\"$O/comparison.root\")"
done
```
## 宏与头文件
- `TrackTotalTemplate_AIinit.h`（397 行）：`TotalCellGrid`、`TotalZbinGrid`、`TotalZcubicGrid` 三个独立结构体与
  独立加载函数 `LoadTotalGlobalM`/`LoadTotalCellGrid`/`LoadTotalZbinGrid`/`LoadTotalZcubicGrid`、样条二阶导预计算、
  周期折叠落格 `LocateTotalCell`；均按值返回、物理 `[ix][iy]` 存储，无枚举模式开关。
- `TrackTotalSolver_AIinit.h`（306 行）：观测/输出绑定、`BuildSegA`/`BuildSegZbinA`/`BuildSegZcubicA`、
  `SolveTotalOls`（复用 `SimAnalysis::Whiten`）及元数据/`charges`/6 行 `summary`/状态写出。
- 方法宏行数：`global_ols` 80、`mid_cell_ols` 97、`seg_cell_ols` 89、`seg_cell_gain_ols` 112、
  `seg_cell_zbin_ols` 89、`seg_cell_zcubic_ols` 95；`comparison`（131 行）、`prepare`（176 行）。
- 重构后 normal 与 inclined_x20_y20 两批全量重跑（各 10000 事例）：逐事例 `charges`、6 行 `summary`、
  `comparison` 36 行对照旧基线 `maxAbsDiff=0`（容差 ≤1e-11），NaN 掩码、分支布局、元数据与比较字段一致。
## 结果（每格 Bias/Std/RMSE，单位 e；Total=layer=-1；每批 10000 事例，count=10000，fallback_count=0）
| method | layer | Normal Bias/Std/RMSE | Inclined_x20_y20 Bias/Std/RMSE |
|---|---|---|---|
| seg_cell_ols | L0 | 28.505402 / 560.638974 / 561.335181 | 22.034123 / 594.806260 / 595.184518 |
| seg_cell_ols | L1 | -53.757944 / 1059.121298 / 1060.431831 | -35.134554 / 1116.790838 / 1117.287559 |
| seg_cell_ols | L2 | 58.273754 / 1162.406554 / 1163.808278 | 30.295938 / 1202.095668 / 1202.417289 |
| seg_cell_ols | L3 | -36.458035 / 1033.374293 / 1033.965585 | -13.405693 / 1083.769107 / 1083.797829 |
| seg_cell_ols | L4 | 7.030503 / 542.590308 / 542.608726 | -1.540966 / 574.436089 / 574.409434 |
| seg_cell_ols | Total | 3.593679 / 236.023174 / 236.038731 | 2.248849 / 197.431239 / 197.434175 |
| seg_cell_zcubic_ols | L0 | -2.438862 / 548.537998 / 548.515992 | -7.990512 / 587.235186 / 587.260187 |
| seg_cell_zcubic_ols | L1 | 2.085473 / 1039.269573 / 1039.219701 | 22.986701 / 1109.443709 / 1109.626354 |
| seg_cell_zcubic_ols | L2 | 0.400623 / 1151.164130 / 1151.106640 | -37.093655 / 1207.007703 / 1207.517224 |
| seg_cell_zcubic_ols | L3 | 8.613112 / 1025.652581 / 1025.637464 | 38.687106 / 1084.077338 / 1084.713255 |
| seg_cell_zcubic_ols | L4 | -5.929198 / 535.645343 / 535.651376 | -14.748401 / 567.996970 / 568.160022 |
| seg_cell_zcubic_ols | Total | 2.731148 / 236.005863 / 236.009866 | 1.841239 / 197.411671 / 197.410386 |
| seg_cell_zbin_ols | L0 | -3.665630 / 547.763336 / 547.748213 | -8.836445 / 586.722349 / 586.759553 |
| seg_cell_zbin_ols | L1 | 5.190899 / 1037.677693 / 1037.638792 | 25.197744 / 1108.070794 / 1108.301867 |
| seg_cell_zbin_ols | L2 | 1.923281 / 1149.300869 / 1149.245012 | -33.949662 / 1204.797218 / 1205.215235 |
| seg_cell_zbin_ols | L3 | 3.674501 / 1024.318728 / 1024.274102 | 31.569068 / 1082.855197 / 1083.261154 |
| seg_cell_zbin_ols | L4 | -3.412781 / 534.881985 / 534.866129 | -11.179355 / 567.828514 / 567.910165 |
| seg_cell_zbin_ols | Total | 3.710270 / 236.146898 / 236.164237 | 2.801350 / 198.416012 / 198.425866 |
注：旧四方法(global_ols/mid_cell_ols/seg_cell_ols/seg_cell_gain_ols)与上轮回归 maxAbsDiff=0；完整六方法逐层表见
comparison.root（summary 36 行）；全量 10 子 z 桶计数 11–41、空桶 0。
