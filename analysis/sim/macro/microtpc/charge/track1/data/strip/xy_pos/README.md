# 径迹单读出条 XY 位置与五层电荷（xy_pos）
## 结构与输入
- prepare(trackFile,outputFile[,maxEntries=0]) -> prepared.root（宏与正式 prepared.root 未改动，直接复用）。
- 顶层共享文件：README.md、StripNormalSolver_AIinit.h、StripNormalTemplate_AIinit.h 与 prepare/comparison/delta_diagnosis 宏；
  `area_centroid/` 为公共质心基线；8 个解电荷方法按求解器分入 `ols/` 与 `nnls/`，方法简名作为子目录名：
  - `ols/`：`global/`、`linear_2p_truth/`、`linear_2p_iter/`、`linear_2p_iter_interp/`
  - `nnls/`：`global/`、`linear_2p_truth/`、`linear_2p_iter/`、`linear_2p_iter_interp/`
- 9 个独立方法（目录）：area_centroid（`area_centroid/`）、global_ols（`ols/global/`）、global_nnls（`nnls/global/`）、
  linear_2p_truth_ols（`ols/linear_2p_truth/`）、linear_2p_truth_nnls（`nnls/linear_2p_truth/`）、
  linear_2p_iter_ols（`ols/linear_2p_iter/`）、linear_2p_iter_interp_ols（`ols/linear_2p_iter_interp/`）、
  linear_2p_iter_nnls（`nnls/linear_2p_iter/`）、linear_2p_iter_interp_nnls（`nnls/linear_2p_iter_interp/`）。
- 方法签名：area_centroid(prepared,output) -> <method>.root；其余 8 个 (prepared,template,output) -> <method>.root；
  comparison(resultFiles,output) -> comparison.root（入口函数与文件同名，行宽 ≤120）。
- prepared.root：data/events 含 event、x_wave/y_wave[nStrips][28]（25 ns 采样、条号 s、j=0..27）；
  data/pitch=0.4 mm、data/n_strips=20、data/tierCenter[5]、真值 track_x0/track_y0、kx/ky、
  tier_avalanche_ne[5] 等；条中心 u_s=(s+0.5)*pitch；条号 s 对应读出条。
- 单电子 5 ns 模板：`result/sim/microtpc/charge/singleelectron/sampled/layered/`
  `templates_uniform/dlc560/tau50ns/dt25ns/strip_xy_pos_ols/strip_layer_template_5ns.root`，含
  `data/template_status=success`、`global_{X,Y}/wave5ns(140×5)` 与 `strip_layer_{X,Y}`（du_edges/v_edges 与
  `cell_<iu>_<iv>/wave5ns(140×5)`）；A(27×5) 取 5 ns 行 `5*(row+1)`（row=0..26，对应 j=1..27），
  M(5×27) 在加载时由 `SimAnalysis::Whiten(A27, I27).M` 预计算；不再读取旧 response.root。
- 头文件（顶层、按值返回、中文注释字段与单位、物理 `TMatrixD[iu][iv]` 存储、行宽 ≤120）：
  - `StripNormalTemplate_AIinit.h`（176 行）：`StripNormalTemplate{duEdges,vEdges,duCenters,cellA[iu][iv],
    cellM[iu][iv]}`；`LoadGlobalA25ns`、`LoadGlobalM25ns`、`LoadStripLayerA25ns`、`LoadStripLayerM25ns` 校验
    X/Y、模板维度与 edges 长度并抛异常；`NormalDuHalfMm`、`NormalDuCellIndex`、`NormalFoldVIndex`；
    `EvalInterpA25ns` 按同 iv 相邻 du 格中心线性插值 A(27×5)，超出端点钳到端格。
  - `StripNormalSolver_AIinit.h`（474 行）：`NormalTrackReco{layerPos[5](mm),layerCharge[5](e),track(mm),
    trackValid}`、`NormalIterReco{result[2],unconverged}`；global/hard-cell/interp × OLS/NNLS 求解函数；
    OLS 用加载的 M 乘 wave27（interp OLS 保持旧口径用 `TDecompSVD` 解 A_interp，失败条跳过）；NNLS 用
    `SimAnalysis::SolveNNLSLawHanson`；真值/盲迭代选条、clipped 质心、阻尼迭代共用
    `RunNormalDampingIteration`；`BindNormalWaveInputs`/`BindNormalTruthInputs`/`BindNormalEventBranches`
    与 data 元数据、尾部写出辅助。
- 9 个方法宏（行数）：`area_centroid`（89）、`global_ols`（77）、`global_nnls`（79）、`linear_2p_truth_ols`（92）、
  `linear_2p_truth_nnls`（93）、`linear_2p_iter_ols`（89）、`linear_2p_iter_interp_ols`（90）、
  `linear_2p_iter_nnls`（91）、`linear_2p_iter_interp_nnls`（92）；比较宏 `garfield_track_strip_xy_ols_comparison_AIinit.C`
  （526 行）。
- 文件级元数据（data/）：solve_status、method_name、prepared_file、template_file（除 area_centroid）、
  count、has_layers、has_charge、definition；4 个盲迭代方法另含 iter_unconverged_count（最后一步
  max(step_X,step_Y)>=0.0005 mm 的事例数）。无其它诊断参数/分支。
- events 最小核心树（存于 data/）：area_centroid 含 event、x_track_mm、y_track_mm（has_layers=0、
  has_charge=0，共 3 Branch）；其余 8 方法含 event、x/y_layer_mm[5]、x/y_charge_layer[5]、x/y_track_mm
  （has_layers=1、has_charge=1，共 7 Branch）。层位置/track 无效写 quiet_NaN()，电荷始终写出。
- 每方法：area 取 a_s=Σ_{j=1..27}w_s[j]，权重 max(a_s,0) 的条中心 clipped 质心；解电荷方法对参与条
  如非零波形条（global）或真值/盲迭代选条求解五层电荷 q_s(l)，层电荷 Q_l=Σ_s q_s(l)，层位置为
  max(q_s(l),0) 的条中心质心，track=Σ_s max(Σ_l q_s(l),0)u_s/Σ_s max(Σ_l q_s(l),0)（条级五层
  总电荷质心）；分母<=1e-12 写 quiet_NaN()。盲迭代阻尼 alpha=0.5、最多 10 次、步长阈值 0.0005 mm；
  4 个 iter 宏零真值分支读取（`SetBranchStatus("*",0)` 后仅启 event、x_wave、y_wave）。
- comparison：核对各方法 solve_status、method_name、prepared_file、count 一致，且存在的 template_file
  相互一致（混批/不一致拒绝且不创建输出）；从方法记录的 prepared_file 读取真值 track_x0/y0、kx/ky、
  tier_avalanche_ne[5] 与 tierCenter；track_fit/slope 不逐事例写出，由 x/y_layer_mm[5] 的有限层（>=2 层）
  按 tierCenter 做 OLS 即时重算。输出 data/position_summary（130 行：8 解电荷/真值/盲迭代方法×2 方向×8 行
  + area_centroid×2 方向×1 行；observable 0=逐层、1=area track、2=fit、3=slope、4=解电荷 track）与
  data/charge_summary（96 行：8 方法×2 方向×6 行，层 L0–L4 与 Total），无 fit_summary；另含
  compare_status、prepared_file、template_file、method_0..8、method_count、count、z_ref_mm、definition。
  完整 130 行位置（含逐层）与 96 行电荷明细表见 comparison.root。
## 运行（仓库根目录；maxEntries=0 全量）
```bash
source /home/wljxs/Software/root/bin/thisroot.sh
export PATH=/home/wljxs/Software/root/bin:$PATH
M=analysis/sim/macro/microtpc/charge/track1/data/strip/xy_pos
G=garfield_track_strip_xy_ols
R=result/sim/microtpc/charge/singleelectron/sampled/layered/templates_uniform/\
dlc560/tau50ns/dt25ns/strip_xy_pos_ols/strip_layer_template_5ns.root
O=result/sim/microtpc/charge/track1/data/strip/normal/tau50ns/dt25ns/xy_pos_ols_noiseless
# 复用 $O/prepared.root；仅重跑方法/比较（正式 prepared.root 不删除、不重建）
root -l -b -q "$M/area_centroid/${G}_area_centroid_AIinit.C(\"$O/prepared.root\",\"$O/area_centroid.root\")"
root -l -b -q "$M/ols/global/${G}_global_AIinit.C(\"$O/prepared.root\",\"$R\",\"$O/global_ols.root\")"
root -l -b -q "$M/nnls/global/${G}_global_nnls_AIinit.C(\"$O/prepared.root\",\"$R\",\"$O/global_nnls.root\")"
root -l -b -q "$M/ols/linear_2p_truth/${G}_linear_2p_truth_AIinit.C(\"$O/prepared.root\",\
\"$R\",\"$O/linear_2p_truth_ols.root\")"
root -l -b -q "$M/nnls/linear_2p_truth/${G}_linear_2p_truth_nnls_AIinit.C(\"$O/prepared.root\",\
\"$R\",\"$O/linear_2p_truth_nnls.root\")"
root -l -b -q "$M/ols/linear_2p_iter/${G}_linear_2p_iter_AIinit.C(\"$O/prepared.root\",\
\"$R\",\"$O/linear_2p_iter_ols.root\")"
root -l -b -q "$M/ols/linear_2p_iter_interp/${G}_linear_2p_iter_interp_ols_AIinit.C(\
\"$O/prepared.root\",\"$R\",\"$O/linear_2p_iter_interp_ols.root\")"
root -l -b -q "$M/nnls/linear_2p_iter/${G}_linear_2p_iter_nnls_AIinit.C(\"$O/prepared.root\",\
\"$R\",\"$O/linear_2p_iter_nnls.root\")"
root -l -b -q "$M/nnls/linear_2p_iter_interp/${G}_linear_2p_iter_interp_nnls_AIinit.C(\
\"$O/prepared.root\",\"$R\",\"$O/linear_2p_iter_interp_nnls.root\")"
root -l -b -q "$M/${G}_comparison_AIinit.C({\
\"$O/area_centroid.root\",\"$O/global_ols.root\",\"$O/global_nnls.root\",\
\"$O/linear_2p_truth_ols.root\",\"$O/linear_2p_truth_nnls.root\",\
\"$O/linear_2p_iter_ols.root\",\"$O/linear_2p_iter_interp_ols.root\",\
\"$O/linear_2p_iter_nnls.root\",\"$O/linear_2p_iter_interp_nnls.root\"},\"$O/comparison.root\")"
```
## 结果（10,000 事例；track 残差 reco-truth，Bias/Std/RMSE 单位 μm）
| method | X Bias/Std/RMSE | Y Bias/Std/RMSE |
|---|---|---|
| area_centroid | -0.49 / 33.27 / 33.28 | -0.61 / 46.22 / 46.22 |
| global_ols | -0.31 / 31.49 / 31.49 | -0.62 / 46.43 / 46.44 |
| global_nnls | -0.29 / 31.08 / 31.08 | -0.61 / 46.47 / 46.47 |
| linear_2p_truth_ols | 0.70 / 25.17 / 25.18 | 0.29 / 30.17 / 30.17 |
| linear_2p_truth_nnls | 0.67 / 25.12 / 25.13 | 0.26 / 30.20 / 30.20 |
| linear_2p_iter_ols | 0.26 / 29.13 / 29.13 | 0.35 / 26.75 / 26.75 |
| linear_2p_iter_interp_ols | 0.74 / 28.72 / 28.72 | 0.03 / 17.23 / 17.23 |
| linear_2p_iter_nnls | 0.39 / 28.85 / 28.85 | 0.45 / 26.96 / 26.96 |
| linear_2p_iter_interp_nnls | 0.67 / 28.54 / 28.54 | 0.04 / 17.22 / 17.22 |
- 注：所有方法 `position_summary` 中 track 行 valid_count=10000、tail_gt200_frac=0；全部 130 行位置与 96 行电荷
  指标（含逐层位置/电荷、fit/slope、bias/std/rmse/分位/高斯拟合状态）见 `comparison.root`。
- 验证：新模板加载的 5 ns 采样 A(27×5) 与 Whiten M(5×27) 对旧 response.root 的 25 ns 采样 j=1..27 全 X/Y
  列与全部 cell `maxAbsDiff=0`；9 方法 10,000 事例 3/7 Branch 名称、顺序与标题同基线，逐事例值
  `maxAbsDiff=0`、NaN 掩码差 0，iter_unconverged_count 为 iOLS 3265、iiOLS 28、iNNLS 3231、iiNNLS 5；
  comparison 130/96 行对旧基线 `maxAbsDiff=0`、无 fit_summary、`gaus_status/gaus_core_status` 全 0；
  metadata `solve_status=success`、`template_file` 指向上述 SE 5 ns 模板。
- 观测：global 将中心条响应用于偏离中心 3.8–4.2 mm 的读出条，总电荷偏置明显（gOLS X `+3863.46 e`、
  Y `+1658.10 e`；gNNLS X `+3871.40 e`、Y `+1658.24 e`）；NNLS 非负约束未稳定降低全事件 track RMSE
  （X 31.08 对 OLS 31.49 μm，Y 46.47 对 46.44 μm）。真值选条 2D 格显著降低总电荷偏置与 RMSE
  （tOLS `381.61/616.53 e`，tNNLS `314.23/618.54 e`）；truth 方法每事例仅 2 条，不作同口径 track 结论。
- 观测：4 个盲迭代方法零真值选条；最终选条命中率为 X `94.52%`（OLS 族）或 `94.55%`（NNLS 族）、
  Y `96.65%`。插值迭代 Y track RMSE `17.23/17.22` μm 优于硬格 `26.75/26.96` μm；
  Y 总电荷 RMSE iiOLS `306.31` 对 iOLS `596.63 e`，iiNNLS `307.07` 对 iNNLS `609.36 e`。
  `iter_unconverged_count` 为 iOLS 3265、iiOLS 28、iNNLS 3231、iiNNLS 5。
- 观测：逐层无效层（clipped 权重和为 0）按 `count-valid_count` 排除于位置统计；非逐层 track/fit/slope
  全部有效，`gaus_status/gaus_core_status` 全为 0；逐层 tail>200 μm 最高 `25.23%`（gOLS X L3），
  iiNNLS X L2 为 `0.0743`；这些为当前样本与查表方式下的数值观测，不直接等同于物理模型正确性。
