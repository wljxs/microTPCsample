# 模拟 microTPC 径迹分析

事例总波形的五层电荷重建对比见 [charge](../charge/history.md)：三种电荷方法的逐层残差和层间关联性，独立于本目录的径迹分析。

## 流程

`track_analysis.C` 每次读取一份配置、一组电子学和一份模拟输入，按
`analysis/src/simualtion/garfield/garfield_track_analysis.C` 的顺序直接处理：

1. 读取原始条波形、真实径迹、几何和平均模板。
2. 构建整形采样矩阵 H、中心条响应 A 和 GLS 电荷重建矩阵 M。
3. 同一条观测波形分别求 signed GLS、截零 GLS、NNLS 电荷，各自聚类。
4. 前半事件统计层残差均值和协方差，后半事件验证两种径迹拟合。
5. 保存层位置、四种位置方法×两种拟合的径迹及必要矩阵。

输入读取沿用基准的直接写法：在宏内打开 `TFile`、取得事件树和 metadata，集中绑定所需分支。
全条波形求和及雪崩真值残差的构造也直接写在响应矩阵之后。

不提供电子学索引、结果复用、共同样本、原始/扣偏差双套结果、示例波形缓存、CSV 或独立高斯重拟合入口。
`track_draw.C` 只读取新版结果，绘制矩阵、层残差和各方法的径迹残差；bias、SD、RMSE、Gaussian 核心 mean/sigma
在绘图阶段写入 `_draw.root` 的 `summary`，不重新求电荷或拟合径迹。
新增 `gls_nnls_track_residuals` 总画布：四个 pad 分别为 X/Y 的 microTPC 位置残差和角度残差，
比较截零 GLS 与 NNLS，保留完整协方差和 L/Q 两种径迹拟合。图例标注 Gaussian 核心拟合 mean、sigma；
曲线与 `summary` 共用同一次拟合，均值及其误差分别保存为 `gaussian_mean`、`gaussian_mean_error`。
拟合区间仍为 median±2×分位数尺度，直方图保留全部残差；位置单位 μm，角度单位 deg。

## 物理与统计约定

- 位置 mm、时间 ns；原始输入固定五层、140 点、5 ns，总时长 700 ns。
- 配置的 `electronics` 是一个对象，保留采样间隔和 `components` 中的 n/tau/weight，直接使用公式定义的核幅度。
  总时长来自输入固定时间窗，采样点数由采样间隔决定。tau 是核参数，核分量的达峰时间为 n*tau。
- 波形乘 `waveformScale` 并翻转 Y 极性，整形采样后加入独立高斯 ADC 噪声。
  每条 hit 的 `Integral` 记录该观测波形的全采样区间矩形积分，单位为缩放后幅度×ns，未做电荷标定；三种电荷方法使用同一积分值。
  噪声幅度和 X/Y 种子记录在输出的完整配置中。
- GLS 波形权重 V 用前半事件的全条波形和减去雪崩真值加权全条模板得到，先整形残差再统计协方差，
  求 M 时显式加 `adcSigma² I`。这是复用到逐条重建的权重模型，不是实测逐条噪声协方差。
- 按条号聚类，允许隔一根条，至少两条、至少配置要求的有效电荷层；每个方向、每种方法只保留一个有效簇。
  signed 方法保留非零负电荷；截零和 NNLS 要求条总电荷为正。NNLS 求解失败时该事件/方向无效。
- 条中心为 `(stripID+0.5)*pitch`，层位置为簇内电荷重心。零电荷或近乎完全相消的层保留 NaN；不切真值残差长尾。
- 沿用基准：前半事件按有效层统计残差均值，按共同有效层对统计协方差，分母为层对数减一。
  缺层估计不保证正定，保留 Cholesky 求解失败状态，不隐式加 ridge。
- 后半事件做完整协方差拟合与 L/Q 拟合；均值处理沿用基准，只保存一套结果。
  L/Q 对角方差为 `abs(z-0.1mm)/Q`，只用正电荷层，其 chi² 只代表相对权重。
- 验证真值只用于计算位置与角度误差，不参与筛选。统计样本与验证样本分开。

## 第四个位置方法：电离位置的雪崩电子数加权重心

`method=3`，名称为 `avalanche_centroid`。从 `tree3` 读取初始电离位置和对应的 `avalanche_ne`，
按 `ze0` 及几何层边界分层；层内计算 `x=sum(ne*xe0)/sum(ne)`、`y=sum(ne*ye0)/sum(ne)`。
分层采用下界包含、上界不包含，最后一层包含上界；实际未贡献波形的电子权重为零。
这表示初始电离位置的雪崩电子数加权重心，包含电离和增益涨落，不包含漂移扩散、条中心量化、波形反演或电子学噪声。

- 层电荷为雪崩电子数之和；电荷为零时位置和残差保存NaN，该层不参与任何径迹拟合。
- 不做选条和聚类，只要求有电荷的层数达到 `clusterMinTierCharge`。X/Y分别保存结果，层z仍采用固定几何中心。
- 沿用前半训练、后半验证；训练bias和Vpos只用达到有效层数要求的事件，层均值和协方差与其他方法分开统计。
- 两种径迹拟合沿用原公式和训练bias处理：完整Vpos的GLS，以及对角 `abs(z-0.1mm)/ne` 的L/Q。
  L/Q在这里作为统一比较用的权重，其扩散模型并不表示初始电离位置自身包含扩散。
- 复用 `clusters` 输出结构：`result.position` 为mm，`cluster.pos` 仍为 `position/pitch-0.5`，
  `cluster.chargetier` 为雪崩电子数；没有读出条，`size=0`、条号和索引为空，`layer_active_strips=-1`。
  条内相位和单条/多条诊断会跳过此方法，避免将初级电子误当读出条。
- 新输出保存 `n_methods=4`、方法编号和重心定义。`track_draw` 总残差图、层残差图、矩阵和summary均包含第四方法；
  只比较GLS_clipped与NNLS的专用画布仍保留这两种方法。`comparison_draw` 的非负方法组增加重心参考曲线。

第四方法代码先以少量事件验证，随后按用户要求完成48组正式重跑，详见下文“四方法正式重跑”。既有三方法文件仍按其实际方法数读取。
用直入射和X/Y各20度的已有数据各400事件验证：原三方法的簇、电荷、层位置、模型矩阵和径迹结果不变；
第四方法的重心、零电荷层NaN、训练bias/协方差及两种径迹拟合与独立计算一致。
将400条tree3记录倒序后，层位置和径迹仍逐值一致；绘图每组32条径迹统计，两组合并144条比较统计。
条内相位诊断确认排除第四方法，临时输入、输出、脚本和编译产物在验证后清理。

## 第四方法的零层RMS方向处理（2026-10-23）

按用户指定，`method=3` 中同时满足以下条件时，整个方向不做GLS或L/Q径迹拟合：

- 该投影方向直入射，使用 `abs(tan(theta)*cos(phi))<=1e-12`（X）或 `abs(tan(theta)*sin(phi))<=1e-12`（Y）识别数值零斜率。
- 任意一层的训练位置残差RMS不超过 `1e-12 mm`；RMS按ROOT的去均值展宽定义，
  `RMS²=(N-1)/N*Vpos(k,k)`，至少两个有效训练样本。该阈值只识别浮点舍入量级的零，不是方差下限。

判断使用前半训练事件，不按最终径迹残差或验证分布是否狭窄来判断，也不将所有直入射方向统一置零。
原始层位置、残差、bias和协方差全部保留；没有修改矩阵或加入正则化。

- 分析文件保存 `avalanche_centroid_skipped_0/1`、`zero_layer_rms_mm` 和判断定义；被跳过方向没有第四方法的tracks记录。
- 绘图summary仍保留该方向的两种fit、两种quantity行，`events=0`、`gaussian_status=-3`，
  `gaussian_mean/gaussian_sigma` 及其error为0。直接bias/SD/RMSE没有轨迹样本，保留NaN，不伪造成测量结果。
- 不绘制sigma=0的Gaussian函数。总残差图图例标明skipped；比较图保留约定的mean=0、sigma=0点，
  树中保留-3状态，因此这些零值表示“按规则跳过”，不表示测得完美分辨率。
- 非零层RMS、斜入射方向，以及前三种波形方法均沿用原有处理。真正的Gaussian失败状态仍保留，不改成0。

小样本验证了直入射跳过、斜入射不跳过，以及固定0.1 mm偏差但零展宽仍跳过且保留bias。
现有数据中触发规则的是normal的X/Y、X=5/15且Y=0时的Y方向、X=0且Y=25时的X方向；六种电子学的判断一致。
运行核对记录保存在 `result/microtpc/track_analysis_simple/logs/zero_layer_rms/`。
此前章节中有关68/5000等GLS有效样本数属于应用此规则之前的历史结果。

现有72组分析、绘图及comparison.root已按此规则更新，汇总仍为5184行，其中2304条径迹统计与单组绘图逐值一致。
120条径迹统计为-3零占位，其余2184条Gaussian统计中2118次成功、66次保留实际失败状态。
已核对全部72组的去均值RMS判断，以及normal电子学比较中32条零值曲线；
未跳过的径迹/统计及全部模型矩阵与更新前逐值一致。运行状态与核对结果见上述目录的status.json和validation.json。
临时合成输入、小样本输出、测试脚本、阶段文件及编译产物均在验证后清理。

## 输入要求

参数范围和数据格式由调用者保证，宏只保留实际读写失败、数值求解失败及物理筛选。

- 配置字段及类型与 `config/microtpc/track/normal/tau50ns/dt25ns/track_analysis.json` 一致；`nEvents>=0`，0 表示读取全部事件；实际选取至少4个事件。`peakCut`、`adcSigma` 有限且非负，`waveformScale` 有限且为正，`clusterMinTierCharge` 为1～5。
- `electronics` 满足 `SimWaveform::BuildResponse` 的要求：采样间隔为5 ns的正整数倍且不超过700 ns；核分量非空，n>=1、tau有限且为正、weight有限，核采样值有限。
- 输入含事件树 `tree`，分支为 `event`、`types`、`stripIDs`、`waveforms`、`tier_avalanche_ne`、`bx`、`by`、`kx`、`ky`。`types` 和 `stripIDs` 为整型向量，与 `waveforms` 条数一致；方向为0/1，每条波形140点；雪崩真值为五层 `Long64_t` 向量。真值及波形数值有限。
- `tree3` 含唯一的 `event`、等长的 `xe0/ye0/ze0`（mm）及 `avalanche_ne`（非负 `Long64_t`）；按事件号匹配，不要求与 `tree` 条目顺序一致。
- `simulation_metadata` 含一条完整记录：`tierLower/tierUpper/tierCenter` 为五层边界和中心位置，`pitch`、`gap` 有限且为正，`theta`、`phi` 和 `totalTime` 有限；时间窗为700 ns、原始采样间隔为5 ns。条号使用 `physical_strip` 坐标约定。
- 全条及中心条平均模板均为五层、140点，时间网格均为 `t[k]=5*k ns`，分支与归一化满足 [公共函数说明](../../pubilc/README.md)。

## 配置与运行

从项目根目录运行：

```cpp
.L analysis_simulation/macro/microtpc/track/track_analysis.C+
track_analysis("analysis_simulation/config/microtpc/track/normal/tau50ns/dt25ns/track_analysis.json");
.L analysis_simulation/macro/microtpc/track/track_draw.C+
track_draw("analysis_simulation/result/microtpc/track_analysis_simple/normal/tau50ns/dt25ns/normal_native_n1_tau50_25ns.root");
```

也可分别调用：

```sh
analysis_simulation/Script/run_track.sh --analysis-only analysis_simulation/config/microtpc/track/normal/tau50ns/dt25ns/track_analysis.json
analysis_simulation/Script/run_track.sh --draw-only analysis_simulation/config/microtpc/track/normal/tau50ns/dt25ns/track_analysis.json
```

输入、模板、输出文件路径直接写在配置中。每个配置只写一组电子学；使用新输出路径保存其他条件。
当前默认输出目录为 `track_analysis_simple/`，历史正式结果保留原位置。每次运行直接重建配置指定的输出。

## 多组结果比较

`comparison_draw.C` 读取结果目录内的新版单组分析文件，以及同名 `_draw.root` 的 `summary`：

```cpp
.L analysis_simulation/macro/microtpc/track/comparison_draw.C+
comparison_draw("analysis_simulation/result/microtpc/track_analysis_simple");
```

默认保存为该目录下的 `comparison.root`；第二个参数可指定输出 ROOT 文件路径。
目录内应放本次比较的分析及绘图结果，每个分析文件需要先运行新版 `track_draw.C`。
不再读取 `angle_scan/` 的旧电子学数组配置，也不依赖旧版 `AnalysisSettings` 参数树。

- `electronics_comparison`：按配置中的同一 `inputFile` 分组，逐项比较电子学设置。
- `angle_comparison`：按同一 `electronics` 配置分组，按 theta、phi 排列入射条件。
- `electronics_by_sampling/sample5ns`、`sample25ns`：同一输入、同一采样间隔的大画布，不混合5 ns和25 ns条件。横轴为数值成形时间 tau [ns]，当前三点为5、25、50 ns，按实际间距排列并连线；要求单分量核，同组除tau外的核参数一致。
- `angle_X_comparison/sample5ns`、`sample25ns`：横轴为入射投影角 theta_X，按固定 theta_Y 分目录。
- `angle_Y_comparison/sample5ns`、`sample25ns`：横轴为入射投影角 theta_Y，按固定 theta_X 分目录。
  两种投影比较都保持电子学参数相同，分别保存Gaussian mean/sigma大画布；只连接正交投影角固定的同组点。
  `theta_X=atan(tan(theta)*cos(phi))`，`theta_Y=atan(tan(theta)*sin(phi))`，计算时角度转弧度，结果转回deg。
  单点组仍保留在原总比较中，新增扫描画布只显示至少两个入射条件的组。
  当前X投影在固定Y=0/20 deg时各有0、20 deg两点；Y投影在固定X=0时有0、5、10、15、20、25 deg，固定X=20时有0、20 deg。
  `summary` 另存 `theta_X_deg`、`theta_Y_deg`、`sample_dt_ns`。
- signed GLS 单独一组，截零 GLS 与 NNLS 放在另一组；径迹方法标记统一为 GLS、L/Q。
- 每组包含位置/角度的 Gaussian mean、sigma 对比，以及 X/Y 的五层残差 SD；层画布第六格显示 microTPC 位置 Gaussian sigma。
- 原总比较横轴逐项标明完整条件，使用点和误差棒；新增投影扫描使用实际角度坐标，条件相同的点之间连线。
- 所有条件使用自身有效验证样本，不计算共同样本；径迹 Gaussian 统计直接读取已有绘图结果，不重新拟合。
- 输出 `summary` 每个四方法输入文件包含32条径迹统计和40条层统计；已有三方法文件仍为24条径迹统计和30条层统计，记录来源、条件、事件数、bias、SD、RMSE、Gaussian mean/sigma及误差和状态；层统计不含Gaussian拟合。

同组的噪声、筛选和样本条件需由调用者保持可比。只有一份结果时显示单点，不自动重启其他分析、模拟或扫描。

## 输出

- `clusters`：每行一个有效 cluster，保存 `method`、`ClusterResidual result` 和 `ClusterDeconv cluster`。
  event、方向及统计/验证标记来自 result；cluster 保存条号、逐层电荷、层位置以及完整协方差径迹。
  `layer_active_strips` 保存五层各自的有效条数：该条电荷大于层正电荷总和的1%；负电荷只在计数时忽略。
- `tracks`：每行一个有效验证拟合，保存 event、方向、method、fit、位置/角度误差及 `ClusterTrack`。
  method=0/1/2/3 对应 signed GLS/截零 GLS/NNLS/电离位置的雪崩电子数加权重心；fit=0/1 对应完整协方差/L/Q。
- 保存 H、A、M、波形残差 V、层残差均值、位置协方差及有效层/层对计数。
- 配置、分析事件数、协方差样本数、几何和必要的条带计数使用 ROOT 原生对象保存。
- `_draw.root` 仅保存总画布与数值 summary，不重复保存画布子图，不生成 PDF/PNG。
  图的显示范围固定，统计包括显示区间外的全部有效误差。

## 新版多角度、电子学分析条件（2026-10-22）

单组配置保存在 `config/microtpc/track/scan/without_delta/`，结果保存在 `result/microtpc/track_analysis_simple/`。
使用已有八份模拟事件，每份10000个事件，前5000统计波形和位置误差模型，后5000验证。
同一份事件在六组电子学下重复分析，共48个条件；独立模拟事件仍为80000个，不是480000个。

| 样本 | theta [deg] | phi [deg] |
|---|---:|---:|
| normal | 0 | 45 |
| inclined_x0_y5 | 5 | 90 |
| inclined_x0_y10 | 10 | 90 |
| inclined_x0_y15 | 15 | 90 |
| inclined_x0_y20 | 20 | 90 |
| inclined_x0_y25 | 25 | 90 |
| inclined_x20_y0 | 20 | 0 |
| inclined_x20_y20 | 27.2363 | 45 |

电子学为 n=1、weight=1，tau=5/25/50 ns与采样间隔5/25 ns的六种组合，全部直接使用原生核。
旧版等面积归一化关闭后重复的条件合并，原本禁用的混合核不启用。ADC sigma=5、幅度比例4200，
X/Y噪声种子为20261019/20261020；至少三层有效的筛选与单组默认配置一致。

每组保存分析 ROOT、绘图 ROOT 和 `logs/<条件名>/analysis.log`、`draw.log`。
`comparison.root` 汇总八组同输入电子学比较及六组同电子学入射角比较。
运行状态和最终核对结果分别记录在 `logs/track_scan_status.json`、`logs/track_scan_validation.json`。
本轮只分析已有事件，不重新运行模拟，也不恢复旧版扫描脚本。

本轮48组分析和绘图全部完成，单组绘图统计共1152行，1152次Gaussian核心拟合状态均成功。
总比较树共2592行（1152条径迹统计、1440条层统计），八组电子学比较和六组入射角比较均已生成。
已逐组核对10000/5000事件划分、响应矩阵尺寸、直方图计数、Gaussian曲线与保存参数，以及总比较树对单组统计的逐值一致性。

## 四方法正式重跑（2026-10-22）

在加入 `method=3` 后，已按用户要求重跑以上48组，每组10000事件，前5000训练、后5000验证。
原路径中的分析、绘图及 `comparison.root` 已更新；只处理既有模拟输入，不重新启动模拟。
上述2592行等数字属于此前三方法运行的历史记录，当前结果以本节为准。

- 每组绘图summary为32行；汇总比较为3456行（1536条径迹统计、1920条层统计）。
- 逐组对照旧结果：原三方法的全部径迹、32个几何/模型矩阵和向量、24条绘图统计均逐值不变。
- 第四方法的层电荷、重心、残差和训练/验证样本，在同一输入的六组电子学条件下逐值一致。
  零电荷层保留NaN，不参与拟合；仍要求至少三层有效。
- 1536次Gaussian核心拟合中1452次成功，84次未通过原有拟合判据，均属于第四方法。
  失败状态和直接bias、SD、RMSE保留，Gaussian比较图省略失败点，不将无效sigma当作结果。
- 直入射第四方法的第1层位置方差约为 `9.75e-32/9.78e-32 mm²`（X/Y），导致完整协方差加权径迹求解数值病态。
  每方向5000个验证事件中，GLS仅68个拟合有效，L/Q为5000个；GLS统计不能视为完整样本的无偏比较。
  保留现有数值失败处理，没有隐式加ridge或方差下限。Y=25度、X方向的参考GLS拟合为4964/5000有效，其余计数见逐输入记录。

状态、逐组运行日志和核对记录在 `result/microtpc/track_analysis_simple/logs/four_methods/`，
其中 `status.json` 记录48组完成状态，`validation.json` 记录统计一致性、各输入有效径迹计数及上述限制。
总日志为 `logs/four_methods_run.log`；此前 `track_scan_status.json/track_scan_validation.json` 保留并标明三方法历史范围。
临时运行脚本、阶段输出和编译产物在完成核对后清理。

## 固定Y=0度的X投影角扫描补跑（2026-10-22）

已补齐X=5/10/15/25度、Y=0度的四份模拟输入，每份10000事件；与已有X=0/20度组成
X=0/5/10/15/20/25度、Y固定0度的六点扫描。新增模拟使用 `theta=X角度`、`phi=0`，
均匀入射、关闭delta electron、seed=42，runid分别为21～24；气体、场、几何、抽样库和5 ns原始时间格点沿用既有设置。

- 模拟配置：`config/microtpc/simulation/without_delta/inclined_x{5,10,15,25}_y0.json`。
- 新事件：`simulation/result/microtpc_position_angle_scan/inclined_x{5,10,15,25}_y0/events.root`。
- 每份新增数据完成六组电子学、四种位置方法和两种径迹拟合，共新增24组分析/绘图。
  电子学仍为n=1、weight=1、tau=5/25/50 ns、采样5/25 ns，ADC sigma=5；前5000训练、后5000验证。
  使用原有X=20/Y=0的中心条和全条模板，不重新生成模板，不改动已有48组单组结果，也未重跑charge分析。
- 当前共有12份入射输入、72组径迹分析；`comparison.root` 为5184行，包括2304条径迹统计和2880条层统计。
  2304条径迹统计与各组绘图逐值一致。
- 新增模拟均核对10000条事件和初始电子记录，抽查每份101个事件的事件号、位置/电子数对应关系及逐层雪崩电子数之和。
  第四方法在每份新输入的六组电子学下，层电荷、重心与残差逐值一致。
- X扫描图位于 `angle_X_comparison/sample5ns/fixed_Y0deg` 和 `sample25ns/fixed_Y0deg`。
  已检查六组电子学分组的24张画布、384条曲线：条件覆盖六个X角度，横坐标与有效Gaussian统计一致。
- 新增768次Gaussian核心拟合中744次成功、24次未通过既有判据，失败均属于第四方法。
  保留失败状态和直接bias/SD/RMSE，不在Gaussian曲线中使用无效参数。
  X=15/Y=0时第四方法Y方向GLS仅58个验证径迹有效，L/Q为4999个；X=5/Y=0时对应为4796和5000个。
  继续保留现有求解成功状态，未添加方差下限或正则化；不同方法使用自身有效样本。

运行状态、逐组日志和核对记录在 `result/microtpc/track_analysis_simple/logs/x_angle_scan/`：
`status.json`、`validation.json`、`progress.json` 和 `run.log`。临时运行脚本、编译产物及旧汇总备份在完成核对后清理。
此前48组的计数与检查记录保留为历史范围，最新72组汇总以本节及上述validation为准。

## τ=10000 ns、700 ns固定窗口电子学组（2026-10-26）

按用户确认新增单组电子学：n=1、tau=10000 ns、weight=1，采样间隔沿用25 ns，整形后观察窗口仍为700 ns。
没有延长波形、补零或重跑Garfield模拟，也不做面积归一化或幅度补偿；幅度比例4200、ADC sigma=5及X/Y噪声种子沿用原设置。
核的峰在10000 ns，当前窗口只记录其上升段，因此结果表示固定700 ns观测条件下的重建效果，不代表完整10 μs成形波形的效果。

- 复用全部12份入射数据，每份10000事件，前5000训练、后5000验证，完成12组分析和绘图。
- 配置为 `config/microtpc/track/scan/without_delta/*_native_n1_tau10000_25ns.json`；
  结果为 `result/microtpc/track_analysis_simple/*_native_n1_tau10000_25ns.root` 及对应 `_draw.root`。
- H仍为28×140，采样点为0、25、…、675 ns。小样本用三种入射核对了整形采样矩阵的逐项公式和 `M*A=I`，正式结果的事件划分、矩阵尺寸及绘图统计均通过核对。
- 新增384条径迹汇总中，350次Gaussian拟合成功、14次保留失败状态（signed GLS 3次、第四方法11次），
  另有20条第四方法按零层RMS规则跳过并填0；NNLS逐条求解失败数为0。
- 第四方法的参考径迹、训练bias/协方差及有效层计数与同输入的tau=50 ns结果逐值一致，零层RMS跳过规则继续生效。
- 当前共有84组分析、绘图；`comparison.root` 为6048行，包括2688条径迹统计及3360条层统计。
  所有2688条径迹统计与单组绘图逐值一致。
- 25 ns采样的电子学比较包含数值tau=5/25/50/10000 ns；5 ns采样仍为tau=5/25/50 ns，本次没有新增5 ns采样条件。
  已核对768条GLS_clipped/NNLS电子学扫描曲线的数值横坐标，新tau组的固定Y=0的X角度扫描也已生成。

运行状态、逐组日志与核对记录在 `result/microtpc/track_analysis_simple/logs/tau10000_25ns/`，
其中 `status.json` 记录12组完成状态，`validation.json` 记录统计与条件核对；总日志为 `logs/tau10000_25ns_run.log`。
此前72组统计作为新增此电子学组之前的历史记录保留；临时小样本、脚本、编译产物和旧汇总备份在验证后清理。

## τ=10000 ns新增15 ns采样组（2026-10-26）

在上一组tau=10000 ns、25 ns采样的基础上，新增15 ns采样，继续使用n=1、weight=1及700 ns观察窗口。
本次仅给tau=10000 ns增加15 ns条件；tau=5/25/50 ns的采样配置保持不变，不重新运行Garfield模拟。

- 现有12种入射均已完成，每种10000事件，前5000训练、后5000验证。
- 配置为 `config/microtpc/track/scan/without_delta/*_native_n1_tau10000_15ns.json`；
  输出为 `result/microtpc/track_analysis_simple/*_native_n1_tau10000_15ns.root` 及对应 `_draw.root`。
- 时间点为0、15、…、690 ns，共47点；H为47×140。小样本及正式结果均核对H的逐项卷积/采样公式及 `M*A=I`。
- ADC sigma仍按每采样点固定为5，幅度比例和噪声种子沿用原设置，没有按采样间隔重标定噪声。
- 第四方法的参考径迹、训练bias/协方差和有效层计数与同输入的25 ns采样组逐值一致，零层RMS规则继续生效。
- 新增384条径迹统计中，352次Gaussian拟合成功、12次保留失败状态（signed GLS 1次、第四方法11次），
  另有20条第四方法按规则跳过并填0；NNLS逐条求解失败数为0。
- 当前共有96组分析、绘图；`comparison.root` 为6912行，包括3072条径迹统计及3840条层统计。
  所有3072条径迹统计与单组绘图逐值一致。
- `electronics_by_sampling/sample15ns` 保存新采样组，横坐标tau为10000 ns，已核对384条GLS_clipped/NNLS曲线。
  `angle_X_comparison/sample15ns/fixed_Y0deg` 覆盖X=0/5/10/15/20/25度，已核对32条GLS_clipped/NNLS曲线的实际角度坐标。

状态、日志和核对记录位于 `result/microtpc/track_analysis_simple/logs/tau10000_15ns/`，
其中 `status.json` 记录12组完成状态，`validation.json` 记录统计和坐标核对；总日志为 `logs/tau10000_15ns_run.log`。
先前84组记录保留为加入15 ns采样前的历史范围；临时小样本、运行脚本、编译产物和旧汇总备份在验证后清理。

## 开启delta电子输运的独立扫描（2026-10-26）

按用户要求，为现有12种入射条件新增 `deltaElectron=true` 的独立模拟与径迹分析。
此开关调用Heed的 `EnableDeltaElectronTransport()`；未开启的数据和结果继续保留，不将两种物理条件混入同一个电子学/角度比较组。
正式扫描每种10000事件，模拟seed=42、均匀入射宽度1 pitch，气体、场、几何、原始5 ns网格和700 ns窗口沿用原设置。
现有两份开启delta的1000事件数据只用于400事件的小样本检查，不拼接为正式10000事件样本。

- 新模拟配置：`config/microtpc/simulation/with_delta/`，12份，runid=201～212。
- 新模拟事件：`simulation/result/microtpc_position_angle_scan_delta/<入射条件>/events.root`。
- 新分析配置：`config/microtpc/track/scan/with_delta/`，12种入射×8组电子学，共96份。
- 新分析和绘图：`result/microtpc/track_analysis_delta/`，保留四种位置方法、两种径迹拟合、前5000训练及后5000验证。
- 电子学仍为n=1、tau=5/25/50 ns配5/25 ns采样，以及tau=10000 ns配15/25 ns采样；ADC sigma=5、幅度比例4200、噪声种子20261019/20261020。
  tau=10000 ns仍使用用户指定的700 ns观察窗口，只观察上升段。
- 继续使用原有单电子响应模板与雪崩抽样库。这里改变初级电离/次级电子输运，未改变气体、场或单电子响应模型。
- 原始输入的 `simulation_metadata.deltaElectron` 逐文件核对为true；分析和绘图文件保存 `delta_electron_transport=1`，汇总文件也记录该标记。
  `track_analysis.C` 输入metadata需要包含此bool字段；通用分析读取实际值，不根据文件名猜测。
- 正式输入检查包括tree/tree3各10000条、角度、逐电子位置/雪崩权重对应关系，以及抽查101个事件的逐层雪崩电子数之和。
  每组分析检查H尺寸、`M*A=I`、有限径迹、零层RMS跳过状态和32条绘图统计。

执行状态与逐组进度以 `result/microtpc/track_analysis_delta/logs/scan_status.json`、`progress.json` 为准。
模拟日志在logs/simulation，分析日志在logs/analysis；完成后汇总为独立的comparison.root及logs/validation.json。
运行期间不把未完成样本当作完整统计；研究结论需以完成状态和对应有效事例数为准。

原delta模拟12×10000事件及首阶段96组径迹分析现已完成；首阶段汇总6912条统计已逐组核对。
后续10/20 ns追加共享结果目录，首阶段归档核对采用配置文件逐个定位，不再固定要求目录仅193个ROOT文件。

## delta扫描补充10/20 ns采样（2026-10-26）

在上述96组的基础上，新增12种入射×4种tau（5/25/50/10000 ns）×2种采样间隔（10/20 ns），共96组。
配置位于 `config/microtpc/track/scan/with_delta/`；复用同一批delta模拟，不重新生成事件。
H分别为70×140和35×140，采样从0开始，末点分别为690 ns和680 ns；观察窗口仍为700 ns。
逐条加ADC噪声、四种位置方法、两种径迹拟合、训练/验证划分与已有分析相同，未向track逐条重复扣除总波形残差均值。

为避免影响上一轮96组的计数检查，新组等待原扫描及其收尾完成后，才写入同一 `result/microtpc/track_analysis_delta/`。
新增组完成后重建comparison.root，完整范围为192组；原96组ROOT不重建。
新增组日志及数值核对在 `logs/sampling_10_20/`，整体追加任务状态见
`result/microtpc/track_analysis_delta/logs/sampling_10_20/status.json`。原 `logs/scan_status.json` 和 `logs/validation.json` 仍表示第一阶段96组。
本节为已安排的扫描范围，实际完成数以状态文件为准。

## 条内相位与层位置偏差诊断

`garfield_position_phase.C` 读取新版 `clusters`，检查旧版
`analysis/src/simualtion/garfield/garfield_position_correction.C` 所研究的条内相位偏差是否仍存在。
只诊断原始层重心及其 MC 残差，不扣常数 bias、不拟合或施加位置修正，也不在诊断宏内重跑电荷重建：

```cpp
.L analysis_simulation/macro/microtpc/track/garfield_position_phase.C+
garfield_position_phase("analysis_simulation/result/microtpc/track_analysis_simple/normal/tau50ns/dt25ns/normal_native_n1_tau50_25ns.root");
```

默认输出到独立的 `result/microtpc/position_phase/`，保留输入文件名；第二个参数可指定输出文件。
按输入配置要求至少三层有效（其他配置沿用其要求），分别保留训练和验证样本。
条中心为 `(stripID+0.5)*pitch`，相位为相对最近条中心的偏移除以 pitch，范围 `[-0.5,0.5)`。
位置残差始终为重建值减 MC 真值。

- 每种电荷方法、每个方向保存三张五层总画布：残差对真实相位、残差对重建相位、重建相位对真实相位。
  密度图只用验证样本；前两种图叠加训练/验证均值与均值标准误。相位和图中残差均除以 pitch。
- `phase_data` 保存逐层原始位置、真值、残差、相位、电荷、事件及样本标记；位置单位 mm。
  `active_strips` 来自分析文件的 `layer_active_strips`；恰好一条为单条层。
- `summary` 分方向、方法、层及训练/验证保存 bias、SD、RMSE（μm）、相位相关系数、
  条中心附近比例，以及每 bin 至少20个事件时的重建相位条件均值极差。极差依赖分箱与统计量，不能单独视为修正效果。
- `summary` 另存每层 `single_strip_events`、`single_strip_fraction` 和 `zero_strip_events`。
  分母为该方向、方法、层和训练/验证样本中位置残差有效的事例数；零有效正电荷条的层另计，不归为多条。
- `event_summary` 按方向、方法及训练/验证样本保存含0～5个单条有效层的事例分布；
  `single_layers>=1` 的数量之和为至少含一个单条层的事例数，不重复累计多个单条层。
  不把两种径迹拟合或X/Y合并当成不同物理事例。
- 上述1%口径沿用旧版位置修正：先取各条 `max(Q,0)` 求层总电荷，再计 `Q>0.01*sum(max(Q,0))` 的条数。
  signed GLS 的原始电荷、重心和拟合不变，只在此计数中忽略负电荷。
  输入必须先由含此计数分支的新版 `track_analysis.C` 生成；旧文件需重跑分析，诊断不使用条中心相位代替有效条数。
  当前只补存计数，仍没有逐条逐层电荷或最大条电荷比例，不能直接复现旧版最大条占比小于0.9的多条修正筛选。
- 残差图显示 `[-pitch,pitch]`，统计和数据树保留范围外的事件；范围外数量另存于 `summary`。

不同入射条件和电子学的计数汇总保存在 `result/microtpc/position_phase/single_strip_counts.root`：
`layer_summary` 分层统计，`event_summary` 保存至少含一个单条层的事例数、比例及含0～5个单条层的分布。
完整验证样本数量表见 [单条计数](../../result/microtpc/position_phase/single_strip_counts.md)。
计数发生在径迹拟合之前，两种径迹拟合共用，不重复统计。
2026-10-22 已补齐八种入射、六组电子学共48组计数；汇总包含2880条层统计和576条事例统计。
逐组核对全部径迹标量结果与补充计数前逐值一致，并抽查层位置、残差和电荷不变。
计数核对状态见 `position_phase/logs/single_strip_status.json`、`single_strip_validation.json`。

2026-10-22 已检查直入射的六组原生核电子学设置。存在随重建条内相位变化的平均残差，训练与验证可以复现。
例如 n=1、tau=50 ns、采样25 ns、pitch=0.4 mm，NNLS 第2层（层编号0～4）：

| 方向 | 重建相位/pitch 区间 | 训练平均残差 [μm] | 验证平均残差 ± 均值标准误 [μm] |
|---|---|---:|---:|
| X | [-0.1,0) | 68.5 | 69.2 ± 4.0 |
| X | [0,0.1) | -64.3 | -65.7 ± 5.3 |
| Y | [-0.1,0) | 70.5 | 68.0 ± 2.5 |
| Y | [0,0.1) | -65.5 | -64.7 ± 3.5 |

这些区间为合并后的展示统计；画布使用100个相位 bin。它表明常数 bias 之外还存在相位依赖，
尚未证明施加修正后径迹分辨率会改善；下一步需要仅用训练样本建立修正，并在独立验证样本重新评估。

## 历史研究记录

下面的数值与绘图核对记录来自此前的完整比较版本，不代表新版已经运行过全量样本。
历史输出位于 `result/microtpc/track_analysis/` 和 `position_resolution/`；其自身/共同样本、双套校正和高斯统计
与当时的版本对应。旧版angle_scan配置已删除，仅在本记录保留当时条件；当前 `comparison_draw.C` 已改为读取新版单组结果，
不再直接读取这些历史文件。旧版批量重建脚本和高斯重拟合入口已移除，暂停的模拟和扫描未重启。

历史条件：八类独立输入各 10000 事件，前 5000 统计误差，后 5000 验证；ADC sigma=5，
无全局时间晃动。每类输入在八组电子学下重复重建，64 组不能算作 64 万个独立模拟事件。
整形比较使用中心条与全条模板 `simulation/result/apv25_experiment_shaper_x20_y0/`。
混合成形仅作历史记录，后来汇总使用七组启用电子学。

### 标准差数值记录

下列历史数值仍可用于检查数据，不作为当前径迹对比图的绘图口径。
直入射、混合成形τ=64.9576/10.6229 ns、25 ns采样，
扣除训练偏差后、六种方法共同有效样本的位置标准差（μm）：

| 电荷 | 径迹 | X SD | Y SD | X/Y共同有效数（各5000） |
|---|---|---:|---:|---:|
| GLS保留负值 | GLS | 7139.499 | 36722.569 | 4999/4990 |
| GLS保留负值 | L/Q扩散 | 1293.390 | 95.991 | 4999/4990 |
| GLS截零 | GLS | 71.270 | 69.111 | 4999/4990 |
| GLS截零 | L/Q扩散 | 56.430 | 55.941 | 4999/4990 |
| NNLS | GLS | 50.678 | 51.707 | 4999/4990 |
| NNLS | L/Q扩散 | 36.329 | 47.118 | 4999/4990 |


固定NNLS＋L/Q，以X/Y标准差平方均值最小选择电子学时，八类输入都选中
等面积一阶τ=5 ns、5 ns采样；这是标准差指标下的旧对照，不表示Gaussianσ下同样最优。
该设置在同方法跨电子学共同有效事件上的逐径迹标准差（μm）：

| 入射 | X SD | Y SD | X/Y共同有效数（各5000） |
|---|---:|---:|---:|
| 直入射 | 33.633 | 47.138 | 4999/4990 |
| X20° | 35.928 | 47.048 | 5000/4984 |
| Y5° | 33.464 | 22.583 | 4998/4999 |
| Y10° | 33.588 | 25.492 | 4999/5000 |
| Y15° | 32.950 | 28.925 | 4998/5000 |
| Y20° | 32.505 | 32.101 | 4998/4998 |
| Y25° | 32.151 | 36.730 | 5000/4999 |
| X/Y投影各20° | 35.480 | 31.737 | 5000/4999 |






### 历史 χ²/ndf 说明

`AnalysisUtils::FitClusterTrack` 保存 `chi2 = rᵀ C⁻¹ r`、`ndf = N_used−2`，
其中r为各层位置相对拟合直线的残差，C为所用层位置协方差；直线拟合截距和斜率两个参数。
只对ndf>0的径迹画此诊断量，五层全用时ndf=3。
它检查层位置与直线及误差权重是否相容，不是相对真值的位置分辨率，也不以越小越好作为选方法的标准。
在绝对协方差匹配误差时，GLS的平均χ²/ndf应处于1量级；离群点、误差尺度不匹配等会改变分布。
L/Q模型目前只给 `abs(z−0.1mm)/Q` 相对方差，比例系数未标定，其数值随整体权重尺度变化，
不能直接拿1判断好坏或与GLS作绝对横比。不再绘制L/Q的χ²/ndf。单独的 `trackChi2GLS` 大画布为3列2行：三列为三种电荷重建，上排X、下排Y，仅画GLS径迹拟合。
标注完整样本均值、中位数、超过5的比例及显示区间外的计数，虚线为1；统计包含overflow。
均值0.8—1.2仅标记为整体协方差尺度合理，低于或高于该区间提示检查误差尺度或长尾。
这是注明阈值的粗略尺度诊断，不是完整拟合优度检验，不表示分布模型已通过验证。

单组新版布局已核对：56份绘图ROOT中16800个矩阵单元与分析源一致，1680个逐层直方图及microTPC残差计数完整，六格坐标范围一致。
此前独立展示拟合已移除；当前直接显示分析保存的统一高斯参数。

χ²拆分后已重绘56份结果，核对336个GLS诊断pad的完整计数与标注，以及所有径迹残差叠加图的共同分箱；只更新绘图ROOT。


### 历史 Gaussian 核心统计核对

本轮统一已更新56组启用结果：5376行高斯统计与CSV逐项一致，672条单组显示曲线的均值、σ、σ误差、窗口与拟合质量均直接来自summary。
原始数据树、协方差矩阵及非高斯统计保持不变；120张汇总大画布已更新，核心σ带误差条。
合成σ=50μm样本及加入1%极端长尾的样本都恢复约49.65μm，检验中心分箱不再受尾部范围控制。
例如Y倾角5°、τ=5ns、25ns采样、保留负值电荷+GLS径迹，中面核心σ从旧分箱的51.45μm更新为48.54±0.76μm。
其中心高斯χ²/ndf=122.79/69，形状诊断仍较差，图中明确标注，不能将收敛等同于高斯模型合理。

单组第六格图例同时标注高斯 `mean±mean_error`、`σ±σ_error` 和拟合质量，均读取summary的保存值。mean表示中心高斯峰的位置，与含长尾的全样本bias不同。

新版 `tracks` 树的位置、角度残差分支分别为 `microTPC_posRes_mm`、`angleRes_deg`，定义为重建值减真值。`track_draw.C` 按这些名称读取，改名前的分析文件需要重新运行分析生成；历史对照宏继续读取旧结果的原分支名。

10/20 ns补充96组现已完成；track_analysis_delta共192组、385个ROOT文件，comparison.root包含13824条统计。
补充进度和检查见logs/sampling_10_20/status.json及逐组JSON。逐条电荷求解仍沿用原始track算法，本次未向track加入均值扣除。

## 未开启delta：10/20 ns采样补跑完成（2026-10-26）

复用12种原始deltaElectron=false数据，每种10000事件；原96组分析/绘图文件保持不变，新增96组10/20 ns采样。
配置位于config/microtpc/track_scan_sampling，结果继续放入result/microtpc/track_analysis_simple。
现有192组电子学条件与delta版本对应：tau=5/25/50 ns配5/10/20/25 ns，tau=10000 ns配10/15/20/25 ns。窗口保持700 ns。
沿用原始track逐条重建、四种位置方法、两种径迹拟合、零层RMS跳过及前5000训练/后5000验证，不加入波形均值扣除。
H在10/20 ns时分别为70×140、35×140。逐组核对M*A、有限径迹、32条绘图统计及第四方法与原25 ns组的训练bias/协方差/计数一致。
comparison.root已按192组更新，含13824条统计；其中6144条径迹统计逐条与各组绘图文件匹配。
新增组NNLS失败求解0次；Gaussian失败或样本不足92条；零层RMS跳过占位160条。失败与占位保持原定义，不当作成功拟合。
新增采样数值坐标与误差已核对；检查与逐组日志见logs/sampling_10_20/validation.json和status.json。临时编译产物和运行脚本在结束后清理。
