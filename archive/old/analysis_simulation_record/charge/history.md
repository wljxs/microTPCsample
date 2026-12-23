# 事例总波形的分层电荷重建

`study/` 集中保存扣除波形平均残差前后的对比和X/Y电荷组合研究。
`study/test/` 保存邻条响应诊断和固定矩阵试验，对应结果位于 `result/microtpc/charge/track/study/test/`。
`garfield_charge_mean_comparison.C` 与 `garfield_charge_xy_combination_study.C` 已归入该目录；
主分析及基本绘图继续放在本目录；研究结果集中到 `result/microtpc/charge/track/study/`。


`garfield_total_charge_analysis.C` 比较 GLS_signed、GLS_clipped、NNLS 对同一事例总波形的五层电荷重建效果。
X/Y分别求和、分别重建；不做峰值选条、聚类或径迹拟合，也不是逐条重建电荷后再求和。
此文件与现有 `track_analysis.C`、位置相位诊断及PPT互相独立。

## 波形、模板与电荷定义

1. 将事例中同一方向的所有原始条波形求和，乘 `waveformScale`；Y方向反号。
2. 用 `H` 做电子学卷积与采样；核直接使用配置幅度，不做等面积缩放。
3. 在总波形每个采样点独立加一次高斯噪声。`adcSigma` 表示总波形的ADC噪声RMS，
   **不是**每条独立加噪再求和；后者的噪声随条数变化，本宏没有采用该口径。
4. 用全条原始单位雪崩电子模板构建 `A[d]=H*total.Aunit[d]`，尺寸为采样点数×5。
   `A*Q` 给出观测波形模型，Q的单位为雪崩电子数，可直接与 `tier_avalanche_ne` 比较。
   这里不用中心条平均模板，不再乘增益，也不把平均模板幅度系数当作电子数。

前三种电荷方法使用同一条加噪后的总波形：

- GLS_signed：`Q=M*y`，保留负值。M使用训练样本的波形残差协方差Vwave。
- GLS_clipped：`Q=max(M*y,0)`，求解后逐层截零。
- NNLS：沿用已有无权NNLS，最小化 `||A*Q-y||²` 且 `Q>=0`；没有使用Vwave白化。

因此当前比较同时包含非负处理方式与波形权重的差异，不是固定同一目标函数只改变非负约束。
电荷残差为 `Qreco-QMC`；相对残差为 `(Qreco-QMC)/QMC`，仅在 `QMC>0` 时定义。
波形残差采用求解输入减去 `A*Qreco`。默认不施加电荷标定、bias扣除或相位修正；
可用 `subtractWaveResidualMean=true` 启用训练波形残差均值扣除，定义及试验见文末。

## 训练、验证与关联性

前半事件用于统计原始总波形减去 `total.Aunit*QMC` 的残差；先用H整形，再计算样本协方差，
加入 `adcSigma² I` 后构建GLS矩阵。训练样本不参与验证统计。
随机噪声使用配置中的X/Y种子；按输入顺序处理全部事件，包括训练事件。

后半事件逐层统计bias、SD、RMSE、负电荷及零电荷数量，并分别计算：

- `Vtruth/Rtruth`：真实层电荷之间的物理关联。
- `Vcharge/Rcharge`：重建层电荷之间的关联。
- `VchargeRes/RchargeRes`：重建减MC真值的残差关联，关注层间串扰/相关涨落。

协方差减去验证残差或电荷的样本均值，分母为N−1；没有因此修改重建电荷。
统计包含全部有限结果，不按残差大小删长尾。相对残差只排除真值为零的层，另记 `relative_events`。
NNLS失败保留 `success=false` 及NaN电荷，验证统计排除失败事件，并记录失败数量。
每种方法使用自身成功样本；其真值协方差也按对应样本计算。

## 分析、单组绘图和多条件比较

文件组织沿用track流程，每次分析一份配置、一组电子学和一种入射条件：

- `garfield_total_charge_analysis.C`：读取输入、构造响应与GLS矩阵、逐事件重建，保存数据树、直接统计和数值矩阵；不画图。
- `garfield_charge_draw.C`：读取单组分析结果，绘制五层及总电荷重建、残差和矩阵；对绝对/相对残差做Gaussian核心拟合，不重新求电荷或协方差。
- `garfield_comparison.C`：读取各组分析条件和对应绘图统计，比较不同电子学及入射投影角，不重新拟合。

在项目根目录运行：

```cpp
.L analysis_simulation/macro/microtpc/charge/track/garfield_total_charge_analysis.C+
garfield_total_charge_analysis("analysis_simulation/config/microtpc/charge/track/shaped_replay/total/normal/tau50ns/dt25ns/garfield_total_charge_analysis.json");
.L analysis_simulation/macro/microtpc/charge/track/garfield_charge_draw.C+
garfield_charge_draw("analysis_simulation/result/microtpc/charge/track/shaped_replay/total/normal/tau50ns/dt25ns/normal_n1_tau50_25ns_wave_residual_mean.root");
.L analysis_simulation/macro/microtpc/charge/track/garfield_comparison.C+
garfield_comparison("analysis_simulation/result/microtpc/charge/track/shaped_replay/total");
```

默认配置为直入射、n=1、tau=50 ns、25 ns采样、总波形ADC sigma=5，10000事件。
配置与径迹分析分开；当时48组逐条件配置各自指定独立输出路径，这批旧配置现已删除。
宏不自动启动模拟或全量扫描。多个条件放在同一结果目录，逐个分析、绘图后再比较。
比较宏第二个参数可以指定输出ROOT路径，不能与任何输入文件相同。

输入要求：

- 配置包含 `inputFile/templateDirectory/outputFile/nEvents/waveformScale/adcSigma/noiseSeed/electronics`。
  可选 `subtractWaveResidualMean` 默认false，启用后对三种方法统一扣除训练波形残差均值。
  `nEvents=0`读取全部；实际至少4个事件；幅度比例正且有限，adcSigma正且有限，noiseSeed含X/Y两个种子。
- 原始事件树 `tree` 含 `event/types/waveforms/tier_avalanche_ne`；方向0/1，波形每条140点，
  5 ns间隔，X/Y极性与现有模拟一致；雪崩真值为五层非负电子数。事例编号唯一。
- `simulation_metadata` 含一条几何记录，`theta/phi` 为入射极角与方位角，单位deg。
- 绘图中的初级电子图读取原始输入的 `tree3.event/ze0`，以及metadata中的 `tierLower/tierUpper`，位置均为mm。
  用事件号匹配分析中的验证样本，不以树中的行号代替事件号。
- 全条单位模板符合 [公共函数说明](../../pubilc/README.md)；各层文件齐全，原始网格140点、5 ns。
- 电子学采样间隔为5 ns的正整数倍、不超过700 ns，分量非空，n>=1、tau>0且有限、weight有限。
- 输入和输出路径不同；各方向每种方法至少两个验证事例重建成功。
- 比较中的数值tau扫描要求单分量核；同组保持输入、噪声、幅度缩放、核阶数和权重一致。
  入射角比较保持电子学、噪声、样本规模等其他条件一致；每组只有一个条件时显示电子学单点，不生成投影角扫描。

## 分析输出

默认分析文件：`result/microtpc/charge/track/normal_n1_tau50_25ns.root`。

- `waveforms`：每事例/方向一行，保存原始加噪后的总观测波形、五层MC真值、事件号和训练标记；`observed` 始终保存均值扣除前的波形。
- `charges`：每事例/方向/方法一行，保存成功状态、五层重建电荷、绝对/相对残差和波形残差RMS。
  电荷单位为电子数，相对残差为无量纲；`calibration=true` 表示训练样本。
- `summary`：30行直接验证统计，按方向×方法×层保存bias、SD、RMSE、相对统计及负值/零值/失败计数。
- `H/A/M`、含/不含ADC的波形协方差，以及各方法的真值、电荷和电荷残差协方差/相关矩阵。
  协方差单位为电子数平方，相关系数无量纲；Vwave单位为缩放后幅度平方。
- `wave_residual_mean_X/Y`：训练样本整形采样后的模型波形残差均值（`TVectorD`），单位与缩放后的观测幅度一致；是否实际扣除由配置决定。
- 完整配置、电荷/噪声/方法定义、训练与总事件数、示例事例号和入射theta/phi。

分析文件不再保存画布；此前混在其中的画布迁移到独立绘图文件，避免重复保存。

## 单组绘图输出

同名 `_draw.root` 保存24张总画布和72条电荷残差统计（方向×方法×五层及总电荷×绝对/相对残差）：

- `charge_reconstruction_X/Y`：一维电荷分布，横轴为雪崩电子数、纵轴为事例数，叠加MC真值和三种重建方法。
  四条电荷谱使用相同分箱，不做面积归一化；MC使用全部验证事例，各方法使用自身成功验证事例。
  前五层统一横轴范围、bin宽和纵轴范围；纵轴注明实际bin宽。总电荷使用单独范围。
- `charge_residuals_X/Y`：电子数残差直方图，叠加三种方法的Gaussian核心拟合，并标注mean、sigma。
- `relative_charge_residuals_X/Y`：相对残差及Gaussian拟合，图中显示百分比。
- 以上每张画布均为3×2布局，前五格对应层0～4，第六格对应五层总电荷；图例放在各子图中。
- `charge_vs_residual_X/Y_GLS_signed/GLS_clipped/NNLS`：六张二维总画布，横轴为重建雪崩电荷 `Qreco`，纵轴为绝对残差 `Qreco-QMC`（电子数），颜色为每格事例数。
  每张3×2布局，前五格为物理层，第六格为逐事件五层总电荷；仅使用对应方法成功的验证样本，电荷与残差按同一事件配对并要求均有限。
  使用100×100分箱，坐标范围沿用一维电荷谱和绝对残差图；三种方法及前五层统一坐标和线性色标，总电荷单独确定。
  虚线表示零残差，`outside` 为任一坐标超出显示范围的事件数，保留在溢出格；不单独保存子图。
- `truth_charge_vs_residual_X/Y_GLS_signed/GLS_clipped/NNLS`：六张 MC 真值电荷 vs 绝对残差二维总画布，布局与重建电荷二维图一致。
  横轴为 `QMC`（雪崩电子数），从0到一维电荷谱上界；纵轴为 `Qreco-QMC`，范围沿用绝对残差图；颜色为100×100分箱的事例数。
  黑点表示20个等宽真值电荷区间的平均残差，误差棒采用ROOT `TProfile` 默认均值误差；空区间省略。
  均值包含纵轴显示范围外的有限残差，不对残差截尾，也不扣除偏差；总电荷按同一事件五层求和后计算。
- `charge_X_vs_Y_GLS_signed/GLS_clipped/NNLS`：三张X/Y重建电荷二维总画布，横轴为X方向、纵轴为Y方向的重建雪崩电子数。
  按事件号和方法配对，只使用X/Y均成功的验证事件，各层要求两方向电荷均有限。
  每张3×2布局，前五格对应层0～4，第六格为各方向逐事件五层总电荷，虚线表示X=Y。
  两轴使用相同的100分箱和X/Y一维电荷谱范围包络，前五层及三种方法统一坐标和色标，总电荷单独确定；保留signed负电荷。
  标注配对数量及任一轴超出显示范围的数量，范围外样本保留在溢出格，不重复保存子图。
- `charge_residual_matrices_X/Y`：3×2布局，每列对应一种方法，上排为五层电荷残差协方差，下排为相关矩阵。
  矩阵只包含五个物理层，直接读取分析文件中的矩阵。
- `summary`：全部有限残差的bias、SD、RMSE，以及Gaussian mean/sigma及误差、拟合状态、chi²和ndf。
  `layer=0～4`为物理层，`layer=-1`表示总电荷；总电荷是逐事例五层求和，不是额外读出层。
- `primary_ionization_electrons`：五层加总数的初级电离电子数分布，六格均为1电子/bin、整数居中，标注均值及零电子事例数。
  前五层统一横轴和纵轴范围，总数格单独显示。
  初级电子在漂移/读出/雪崩筛选之前按产生位置统计，与雪崩电子数区分；同一验证事件只计一次，不重复画X/Y。
- `primary_ionization`：逐验证事例的五层初级电子数、五层总数及层范围外的电子数，便于追溯。

总残差定义为 `sum(Qreco)-sum(QMC)`，单独形成分布并拟合；总相对残差是该差除以 `sum(QMC)`，不是各层相对残差之和。
GLS_clipped沿用已经逐层截零的重建电荷再求和，不对signed总电荷另外截零。
总残差方差应等于五层残差协方差矩阵所有元素之和；Gaussian sigma由总残差分布单独拟合，不能直接相加各层sigma。
旧版单独的示例波形与统计总图不再写入绘图结果，集中保留上述图。

Gaussian定义沿用track_draw：180个bin覆盖median±5×scale，核心拟合区间median±2×scale，
`scale=(q84-q16)/2`。少于30个样本或scale为零时不拟合；保存求解/协方差状态，失败拟合不作为有效Gaussian参数使用。
Gaussian仅描述核心，不能代替全样本SD；绘图范围不影响直接统计。绘图宏不修改分析文件。

一维电荷谱的共同范围参考MC及各方法0.5%～99.5%的样本分位数，横轴允许signed重建的负电荷。
残差图取三种方法各自median±5×scale的共同包络，并关于0对称；边界按1/2/5乘10的整数次幂取整。
同一画布前五层再取共同范围，并按共同分箱得到的最大bin计数统一纵轴，便于直接比较层间差异；总电荷单独取范围。
图中 `Outside` 标明范围外数量，电荷谱按MC/signed/clipped/NNLS顺序，残差图按signed/clipped/NNLS顺序；范围外事件保留在underflow/overflow。
这些规则只改变显示范围和展示分箱，全部统计及原Gaussian拟合范围保持不变。

`quantity=0` 的统计单位为电子数，`quantity=1` 为无量纲相对残差；后者在图中乘100显示百分比。
Gaussian虚线的幅度按展示直方图bin宽调整，mean/sigma也按对应显示单位缩放。
只保存总画布，保留画布内的子pad和对象，不另存子图、PNG或PDF。

## 多条件比较输出

默认 `comparison.root`：

- `electronics_by_sampling/sample5ns`、`sample25ns`：同输入、同采样间隔比较数值tau，保持核阶数/权重相同。
- `angle_X_comparison`：保持电子学和Y投影角固定，横轴为X投影角。
- `angle_Y_comparison`：保持电子学和X投影角固定，横轴为Y投影角。
- 角度为 `thetaX=atan(tan(theta)*cos(phi))`、`thetaY=atan(tan(theta)*sin(phi))`，输入/输出都以deg记录；公式计算时转换弧度。
- 每组比较五层及总电荷的绝对/相对残差的Gaussian mean、sigma与SD；signed独立一组，clipped和NNLS叠加。
  数值横轴按实际间距排序连线，5 ns和25 ns采样不混合。
- `residual_correlations`：分别比较X/Y电子数残差相关矩阵非对角元的平均绝对值，不含对角线。
  此统计量始终来自绝对电荷残差，不表示相对残差的相关性。
- `summary`：每个输入72条统计，保留原生单位、拟合状态、来源和条件；与单组绘图逐值一致。
  Gaussian失败点从Gaussian图中省略，直接SD和数据树仍保留，不重新拟合。

不同条件使用各自成功验证样本，不求共同样本交集。比较目录只放本轮单组分析、对应_draw.root及comparison.root。

## 默认运行与验证

2026-10-22 已完成现有8份模拟数据的48组charge分析，默认组复用已有结果，其余47组补跑：

- 入射条件：直入射、X=0且Y=5/10/15/20/25度、X=20且Y=0/20度；角度均指投影角。
- 电子学：n=1、weight=1，tau=5/25/50 ns，分别使用5/25 ns采样。
- 每组10000个事件，前5000训练、后5000验证；总波形ADC sigma=5，幅度缩放4200，X/Y噪声种子20261019/20261020。
- 当时48份配置现已删除；历史输出曾集中在 `result/microtpc/charge/`，
  文件名为 `<入射条件>_n1_tau<tau>_<采样间隔>ns.root` 及对应 `_draw.root`。
- 每份分析文件含20000条观测波形、60000条电荷记录、30条直接统计和45个矩阵；
  每份绘图文件含9张总画布、72条残差统计及5000条初级电离记录。
- 所有方法均完成5000个验证事例的重建，3456次Gaussian核心拟合状态均成功；同一画布的前五层坐标范围与分箱核对一致。
- `comparison.root` 汇总3456条统计、40组条件比较及1000张总画布，按采样间隔分开显示电子学、X投影角和Y投影角扫描。
  汇总统计与48份单组绘图结果逐值一致。

同一输入在六组电子学条件中重复使用，因此48组不代表48份独立模拟样本；独立输入为8份，每份10000个事件。
本轮只分析已有模拟输出，没有重新生成模拟数据，也没有修改track或PPT结果。
运行状态、逐组日志及检查记录保存在 `result/microtpc/charge/track/logs/scan/`，
汇总为 `charge_scan_status.json` 和 `charge_scan_validation.json`；总运行日志为 `logs/charge_scan.log`。

拆分前后逐值核对waveforms、charges和直接统计，45个数值矩阵完全一致；保持总波形一次加噪、同样种子及相同求解器。
此前全条单位响应、MC电子数、GLS对直接矩阵求解、NNLS对SciPy参考解和协方差的核对结论仍适用。
此前用六组各200事件验证两个采样间隔、数值tau轴、固定正交角的X/Y扫描、百分比缩放及比较统计的逐值一致性。
本次另用两组各200事件核对五层加总电荷后的144条比较统计，以及总电荷子图的数值tau排序和百分比缩放。
用4个输入事件验证样本不足的Gaussian状态：保留直接统计，状态为-1，并在总图中显示未拟合，不绘制空曲线。
此前临时样本、测试脚本和编译产物在验证后清理；上述完整扫描由本次用户明确要求启动。
核对记录见 `result/microtpc/charge/track/logs/normal_n1_tau50_25ns_validation.json`。

本次总电荷绘图更新仅重读已有分析结果，未重建电荷；核对逐层统计不变、逐事例总电荷/残差、总方差与协方差求和、矩阵内容、图内高斯曲线及比较总电荷子图。

2026-10-26 新增重建电荷对绝对残差二维图，更新了 `inclined_x0_y10_n1_tau25_25ns_draw.root`；其他历史绘图文件仍保留原9张总画布，需按组重新绘图才会包含新增图。

2026-10-26 同组结果进一步加入 MC 真值电荷对残差二维图及分箱平均残差，共21张总画布；原有重建电荷二维图保留。

## 训练波形残差均值扣除试验（2026-10-26）

研究条件为 X=0/Y=10度、n=1、tau=25 ns、25 ns采样、总波形ADC sigma=5。
使用同一10000事件的前5000训练、后5000独立验证；模板、H/A/M、Vwave及随机噪声均保持不变。
修正均值来自训练样本的MC模型残差，属于基于MC真值的加性模型修正，不是根据拟合后波形残差或验证样本调参。

对每个方向估计 `mu_train = mean_train[H*(raw-Aunit*QMC)]`，不含人为ADC噪声。
求解时三种方法统一使用 `y_corrected = observed-mu_train`；`waveforms.observed` 保留原始加噪波形，
`charges.wave_residual_rms` 则计算 `y_corrected-A*Qreco` 的RMS。协方差本来已中心化，因此扣除常量均值不改变Vwave或GLS矩阵。
GLS signed 的逐事件变化为 `Qcorrected-Qoriginal = -M*mu_train`，各层为固定偏移。

配置：[inclined_x0_y10_n1_tau25_25ns_wave_residual_mean.json](../../config/microtpc/charge/track/inclined_x0_y10/tau25ns/dt25ns/inclined_x0_y10_n1_tau25_25ns_wave_residual_mean.json)。
独立结果位于 `result/microtpc/charge/track/wave_residual_mean/`，保留同名分析及 `_draw.root`；原始结果不覆盖。
该子目录只放本次同一条件的修正结果，避免多条件比较时混入未修正样本。

```cpp
.L analysis_simulation/macro/microtpc/charge/track/garfield_total_charge_analysis.C+
garfield_total_charge_analysis("analysis_simulation/config/microtpc/charge/track/inclined_x0_y10/tau25ns/dt25ns/inclined_x0_y10_n1_tau25_25ns_wave_residual_mean.json");
.L analysis_simulation/macro/microtpc/charge/track/garfield_charge_draw.C+
garfield_charge_draw("analysis_simulation/result/microtpc/charge/track/wave_residual_mean/inclined_x0_y10/tau25ns/dt25ns/inclined_x0_y10_n1_tau25_25ns.root");
```

GLS signed 验证样本的平均残差（电子数）：

| 层 | X 原始 | X 扣除后 | Y 原始 | Y 扣除后 |
|---|---:|---:|---:|---:|
| 0 | -70.05 | 5.38 | -74.71 | 4.34 |
| 1 | -44.77 | -5.98 | -39.64 | -2.57 |
| 2 | 9.93 | 3.45 | 6.55 | 0.23 |
| 3 | -99.44 | -1.11 | -100.38 | 0.01 |
| 4 | 70.78 | -0.44 | 74.63 | -0.18 |
| 五层总电荷 | -133.55 | 1.30 | -133.54 | 1.83 |

逐层偏差明显减小；X/Y总电荷残差SD分别保持122.04/112.18电子不变。
各层SD、协方差及残差对真值的线性斜率也不变，因为GLS修正只是固定平移。
因此该修正消除本组样本的平均偏移，不能解决电荷依赖的偏差或层间电荷分配涨落，也未验证跨入射条件迁移。
非负方法的截零或活跃约束可改变样本分布，不能把GLS的SD不变结论直接推广到它们。

已用原始模拟训练事件独立重算无ADC噪声的均值；核对20000条原始观测及真值完全一致，
60000条电荷记录的成功状态一致、GLS逐事件固定平移、clipped截零、三种方法修正后的波形RMS，以及NNLS的KKT条件。
GLS残差协方差与原结果在绝对容差1e-8电子平方内一致，电荷平移在绝对容差1e-9电子内一致。
修正绘图结果含21张总画布，保留重建电荷和MC真值电荷对残差二维图及真值分箱平均残差。
已逐格核对72个二维子图（含溢出格），每图5000验证事例；所有真值分箱的均值及均值误差与修正电荷记录一致。

2026-10-26 在均值扣除试验的同组 `_draw.root` 中加入三种方法的X/Y重建电荷相关图，现含24张总画布；其他历史文件需重新绘图才包含新增画布。
本组新增18个X/Y二维子图均已按原始电荷记录独立配对、逐格核对（含溢出格），每图5000配对验证事件；原有画布直方图计数及summary保持不变。

## X/Y重建电荷组合降噪试验（2026-10-26）

新增 [garfield_charge_xy_combination_study.C](../../macro/microtpc/charge/track/study/garfield_charge_xy_combination_study.C)，读取已有GLS_signed电荷，
比较X单方向、Y单方向、简单平均、逐层BLUE及完整电荷协方差BLUE。
这是电荷级组合，不重新求解波形，也不是把两方向波形直接堆叠后的联合波形GLS。

输入要求：源文件为五层charge分析结果，X/Y共享同一事件号和MC雪崩电荷真值，保留训练标志。
按事件号配对，只使用两方向均成功且五层电荷均有限的样本；所有方法采用相同的配对验证事件。
本组使用前5000训练、后5000验证，源文件已扣除训练波形残差均值。组合宏不再扣电荷bias、不截零。

```cpp
.L analysis_simulation/macro/microtpc/charge/track/study/garfield_charge_xy_combination_study.C+
garfield_charge_xy_combination_study("analysis_simulation/result/microtpc/charge/track/wave_residual_mean/inclined_x0_y10/tau25ns/dt25ns/inclined_x0_y10_n1_tau25_25ns.root");
```

单层权重用训练残差 `rX=QX-QMC`、`rY=QY-QMC` 计算：
`wX=(VYY-VXY)/(VXX+VYY-2*VXY)`，`wY=1-wX`，`Qcombined=wX*QX+wY*QY`。
这里的V是MC电荷残差协方差，先减训练样本均值，以N−1归一化；不使用包含真实电荷涨落的电荷协方差。

完整组合将 `z=(QX0,...,QX4,QY0,...,QY4)` 作为10维观测，`B=[I;I]`，
用训练残差的10×10协方差 `Vcharge` 经ROOT白化与SVD构建 `M=(BᵀVcharge⁻¹B)⁻¹BᵀVcharge⁻¹`。
`M*B=I` 保持共同电荷信号，可利用跨层X-Y差分降低误差；权重允许负值。
这一约束不额外消除源重建的条件偏差；BLUE无偏性仍要求模型残差的条件均值为零。
训练均值单独记录，但不参与组合修正，验证样本不参与权重估计。

结果按输入方式保存在 `result/microtpc/charge/track/study/xy_charge_combination_strip/` 或
`xy_charge_combination_total/`，下接 `<源条件层级>/<源文件名>.root`；源文件含 `strip_charges` 树时使用 `_strip`，否则使用 `_total`。
相对层级从 `result/microtpc/charge/` 起算，去掉已有的首层 `study/`；不覆盖源分析或绘图文件：

- `charges`：每个验证事件五条估计，方法0/1/2/3/4分别为X、Y、average、layer_BLUE、joint_BLUE，含五层及总电荷真值、估计和残差。
- `summary`：30条统计，含bias、SD、RMSE及训练协方差预测的SD，单位均为雪崩电子数；`layer=-1`表示逐事件五层求和。
- `M_*`：5×10组合矩阵；`B`：10×5共同电荷观测模型。
- `VchargeRes_training_XY/RchargeRes_training_XY`：10×10训练残差协方差/相关矩阵，次序为X五层后Y五层；以及训练残差均值。
- `VchargeRes_predicted_*`：5×5理论层电荷协方差 `M*Vcharge*Mᵀ`；`VchargeRes_validation_*`：6×6验证残差协方差，末维为总电荷。
- `charge_residual_comparison`：六格残差分布，包含全部验证事件长尾，五种方法叠加。
- `charge_resolution_comparison`：SD、RMSE及平均残差三格总画布，平均残差误差棒为固定训练权重下的验证均值标准误差。
- `truth_charge_vs_residual_X/Y/average/layer_BLUE/joint_BLUE`：五张真值电荷对组合残差二维总画布，每张五层及总电荷六格。
  横轴为MC雪崩电荷，纵轴为组合重建电荷减MC真值；100×100分箱。黑点为20个等宽真值区间的平均残差，误差棒为ROOT `TProfile` 均值误差；不按纵轴显示范围截尾均值。
  横轴上界取真值99.5%分位数的1.05倍并向上取整到100电子；纵轴取所有方法的median±5×分位数尺度的对称包络。
  五种方法及五个物理层共用坐标和色标，总电荷单独确定；标注范围外事件数并保留溢出格。
- 源配置、源文件路径、训练/验证配对数及方法定义；仅保存总画布，不另存子图。

本次X=0/Y=10度、tau=25 ns、25 ns采样，验证残差SD（电子数）：

| 层 | X | Y | 简单平均 | 逐层BLUE | 完整电荷BLUE |
|---|---:|---:|---:|---:|---:|
| 0 | 228.11 | 230.60 | 224.52 | 224.53 | 224.47 |
| 1 | 367.61 | 377.56 | 358.16 | 357.83 | 357.66 |
| 2 | 397.68 | 410.66 | 384.48 | 384.07 | 383.94 |
| 3 | 371.08 | 379.61 | 358.78 | 358.53 | 358.67 |
| 4 | 184.02 | 184.97 | 177.11 | 177.11 | 177.23 |
| 总电荷 | 122.04 | 112.18 | 113.98 | 114.31 | 111.85 |

完整组合相对较好的单方向，各层SD降低1.60%/2.71%/3.46%/3.34%/3.69%，总电荷降低0.29%。
训练残差X/Y相关系数为0.910/0.843/0.811/0.830/0.842，大部分误差共同存在，独立噪声平均的改善有限。
逐层BLUE的X权重约0.494/0.542/0.540/0.543/0.513；简单平均和逐层BLUE的总电荷SD均略高于Y单方向。
完整组合验证平均残差为各层4.85/−4.36/2.08/−0.56/−0.29电子，总电荷1.72电子；未发生明显整体bias放大。
这只是一个入射/电子学条件的独立验证结果，未验证跨条件或实际测量的迁移效果。

验证采用独立NumPy线性求解核对训练协方差、五种组合矩阵及 `M*B=I`，
核对25000条验证估计与逐事件总电荷、30条bias/SD/RMSE/理论SD统计、所有预测和验证协方差，
并逐格核对六格画布内五种方法的残差直方图（含溢出格）。
矩阵权重和信号保持约束绝对容差1e-12，电荷绝对容差1e-9电子，协方差绝对容差1e-8电子平方。

组合试验结果另补五种方法的真值电荷对残差二维图，现共7张总画布；不改变原有电荷组合或统计定义。

## 历史Gaussian残差模型检验（宏已删除）

原分布诊断宏已删除，相关调用入口不再保留。以下仅保留历史研究结论，不属于当前可运行流程。

条件为X=0/Y=10度、τ=25 ns、25 ns采样、已扣训练波形平均残差的总波形GLS_signed结果，训练和验证各5000事件。
曾比较“残差独立于MC真值、零均值、固定协方差Gaussian”的预测与实际验证分布。
总体宽度和倾斜较接近预测，但X中间三层超过±3倍模型σ的数量为59/54/52，
高于Gaussian预期每层13.50；总电荷条件SD约从82增至152电子，固定理论σ约121电子。
这些结果只说明当时样本存在长尾和电荷依赖，不代表GLS求解错误，不能直接套用于当前逐条分析。

## 总波形、全条模板对照（已停止的阶段试验）

本节记录澄清逐条输入之前的试验，不是当前采用的分析口径。用户随后明确要求“各条输入、中心条模板”，因此本扫描在50对条件完成后停止；未执行的配置已清理。
当前逐条结果见下文strip_delta_mean_scan。以下192对为原计划范围，不代表完成数，所有阶段表格仅适用于总波形/全条模板。
复用12种入射的delta模拟，每种10000事件，前5000训练、后5000验证。
电子学为tau=5/25/50 ns配5/10/20/25 ns采样，以及tau=10000 ns配10/15/20/25 ns采样，共16种。
因此有192对条件、384份分析；tau=10000 ns仍按用户指定保留700 ns窗口。
10/20 ns的H分别为70×140、35×140，末采样点分别为690/680 ns。

- 配置：当时的总波形扣均值扫描配置已删除，仅保留以下条件及结论。
- 结果：`result/microtpc/charge/track/delta_mean_scan/original/`、`corrected/`，各自有单组分析、绘图和comparison.root。
- 成对比较：`result/microtpc/charge/track/delta_mean_scan/mean_comparison.root`。
- 进度：同结果目录 `logs/status.json`；逐对数值检查及效果为 `logs/pairs/*.json`，全部完成后保存 `logs/validation.json` 和 `effects.json`。

原始与修正配置仅subtractWaveResidualMean和输出路径不同。训练均值为
`mu_train=mean_train[H*(summed_raw-Aunit*QMC)]`，不含人为ADC噪声；三种求解统一使用 `observed-mu_train`。
两套结果保留同一原始加噪观测、MC真值与H/A/M/Vwave。均值由各自入射/电子学的训练样本估计，不代表跨条件通用标定。
原始及绘图结果记录实际输入的delta_electron_transport；输入metadata需有bool类型deltaElectron。

新宏 `garfield_charge_mean_comparison.C` 直接读取成对绘图统计，按同入射、同tau比较数值采样间隔。
每张总画布含五层和总电荷六格，三种方法按颜色区分，虚线为原始、实线为均值扣除后。
比较bias、SD、RMSE、Gaussian mean/sigma，全部使用绝对雪崩电子数，不除以MC；各条件自身拟合失败状态原样保留。
summary还保存五层残差相关矩阵非对角元平均绝对值；每种条件的完整协方差和相关矩阵仍在各自分析文件中。

```cpp
.L analysis_simulation/macro/microtpc/charge/track/study/garfield_charge_mean_comparison.C+
garfield_charge_mean_comparison("analysis_simulation/result/microtpc/charge/track/delta_mean_scan/original",
                                "analysis_simulation/result/microtpc/charge/track/delta_mean_scan/corrected",
                                "analysis_simulation/result/microtpc/charge/track/delta_mean_scan/mean_comparison.root");
```

成对验证包括观测/真值完全相同、H/A/M/Vwave一致、signed GLS逐事件变化为-M*mu、signed残差协方差不变、
clipped等于max(signed,0)，以及抽查NNLS的KKT条件。高斯核心与全样本SD/RMSE分开解读；不把mean变小直接称为分辨率提高。
执行状态仍以logs/status.json为准，未完成的条件不计入已验证结果；完成后由logs/validation.json给出实际范围和失败统计。

### 首个完整入射条件的阶段结果

已完成delta样本X=0/Y=10度的全部16种电子学成对分析。`mean_comparison.root` 已先保存此条件的40张六格总画布，
包含1152条绝对统计；文件内result_scope标明当前部分范围，完整扫描结束后由全192对结果替换。
这不是对所有角度的结论。

固定tau=25 ns，X方向总电荷独立验证统计（电子数，箭头为扣除前→后）：

| 采样间隔 | 方法 | bias | SD | RMSE |
|---|---|---:|---:|---:|
| 10 ns | GLS signed | -111.67→6.16 | 286.55→286.55 | 307.51→286.59 |
| 10 ns | GLS clipped | -83.92→30.01 | 303.39→302.44 | 314.75→303.89 |
| 10 ns | NNLS | -295.47→7.58 | 345.20→345.63 | 454.36→345.68 |
| 20 ns | GLS signed | -239.91→3.94 | 326.33→326.33 | 405.00→326.32 |
| 20 ns | GLS clipped | -131.29→105.31 | 420.04→416.15 | 440.04→429.23 |
| 20 ns | NNLS | -293.25→7.68 | 344.35→344.49 | 452.27→344.54 |
| 25 ns | GLS signed | -267.48→-0.08 | 343.45→343.45 | 435.30→343.42 |
| 25 ns | GLS clipped | 184.29→417.12 | 1052.47→1034.78 | 1068.38→1115.59 |
| 25 ns | NNLS | -312.40→6.97 | 353.78→354.45 | 471.94→354.48 |

signed GLS在本组主要消除加性偏差，SD和Gaussian sigma保持不变；NNLS的均值偏差和RMSE下降，但SD并未随之下降。
clipped不是统一改善：25 ns采样下正偏差反而增大、总电荷RMSE变差，10/20 ns则有小幅改善。
阶段统计来自logs/pairs/inclined_x0_y10_n1_tau25_{10,20,25}ns.json；Gaussian mean/sigma及状态同时保存在成对ROOT统计中。
小样本比较图已独立核对10张总画布的720个数值采样点与误差，结果见logs/probe_graph_validation.json。

## 当前口径：各条输入、中心条模板（2026-10-26）

根据用户澄清，新宏 `garfield_strip_charge_analysis.C` 采用以下固定主流程，不修改旧总波形宏：

1. 输入为tree中各条实际保存的原始waveforms；每条分别整形、采样、加独立ADC噪声，sigma=5为每条噪声。
2. A采用mean/mean*.root的中心条原始模板，经单位电子换算后乘H；不把全条总响应放入A。
3. 同一条分别求signed GLS、逐条截零GLS、逐条无权NNLS，随后把各条重建电荷按事件/方向/层相加。
4. 汇总后对照整事件五层tier_avalanche_ne真值，统计五层与总电荷的bias、SD、RMSE、Gaussian mean/sigma、残差协方差和相关矩阵。

中心条平均模板包含ne=0的源事件，单位电子换算使用 `gain=total_ne/source_entries`。
这两个计数读取同批mean_total元数据，只用于增益换算，A中的波形仍完全来自中心条。
不能直接使用仅在ne>0事件上计算的mean_gain。输入模板需满足同批源事件、140点5 ns网格、五层的约定。

现有模拟没有直接保存逐条逐层MC电荷，因此不伪造逐条电荷残差。训练前半事件计算
`mu_strip=sum_train[H*(sum_strips raw - central_unit*QMC)]/N_train_strips`，不含ADC噪声。
三种方法统一在每条求解前扣mu_strip；训练均值不使用验证样本。
均值是所有实际输入条的混合平均，未建立条号/电荷/入射相位依赖的修正。
GLS权重沿用track口径：训练样本总波形模型残差的中心化协方差复用为逐条权重，再加每条ADC方差；不能把它称为逐条实测协方差。

逐条signed电荷偏移固定为-M*mu_strip，但事件总电荷偏移为 `-n_strips(event,direction)*M*mu_strip`。
条数变化时，事件SD和协方差也可能变化；总波形试验中“signed协方差不变”的结论不适用于此处。
clipped与NNLS都先对每条求解再求和，不能用对总波形一次求解代替。
仅处理输入tree实际保存的条，不额外补全无波形硬件通道，也不新增峰值筛选。

- 配置：当时192对逐条扣均值扫描配置已删除，仅保留以下条件及结论。
- 结果：`result/microtpc/charge/track/strip_delta_mean_scan/`的同名子目录，各自绘图及汇总，不混入旧总波形试验。
- 成对图：同结果目录mean_comparison.root，按同入射、同tau比较数值采样间隔，五层与总电荷六格；尚未全量结束时仅表示文件内标明的部分范围。
- 进度与检查：logs/status.json、logs/pairs/*.json；全量结束后保存logs/validation.json及effects.json。

保留12种delta入射、每种10000事件，前5000训练、后5000验证，16组电子学（含新增10/20 ns）。
所有波形单位/极性与4200缩放保持原约定，tau=10000 ns仍只观察700 ns窗口。

ROOT输出保留与garfield_charge_draw兼容的waveforms/charges/summary：前两者现在分别为逐条加噪观测之和、逐条重建电荷之和。
waveforms.n_strips保存该事件/方向实际条数；strip_charges保存全部逐条重建值与成功状态，不附逐条MC真值。
strip_waveforms只保存首个验证事件的各条加噪波形，供示例与求解检查，避免重复保存所有条的波形。
central_template_gain保存五层单位电子换算增益，training_strips_X/Y记录训练条数；TNamed中记录输入、模板、均值、权重及噪声的物理定义。

400事件小样本检查已核对逐条signed固定平移、事件修正随条数缩放、逐条截零、逐条NNLS KKT、
逐条重建量与事件汇总一致、汇总波形RMS，以及验证样本五层/总电荷的直接统计。
另从源模板和原始训练事件独立重算A和mu，并逐点复现示例条的随机ADC噪声；结果见logs/probe_model_validation.json。

首批正式结果：delta的X=0/Y=10度、tau=25 ns，X方向总电荷（电子数，前→后）：

| 采样 | 方法 | bias | SD | RMSE |
|---|---|---:|---:|---:|
| 10 ns | GLS signed | 276.02→-29.56 | 1127.19→1121.29 | 1160.39→1121.57 |
| 10 ns | GLS clipped | 1841.49→1648.07 | 1279.28→1263.69 | 2242.17→2076.71 |
| 10 ns | NNLS | 1988.37→549.47 | 1666.93→1484.88 | 2594.56→1583.15 |
| 20 ns | GLS signed | 619.35→-35.47 | 1526.00→1517.16 | 1646.76→1517.42 |
| 20 ns | GLS clipped | 2974.07→2574.32 | 1994.31→1961.59 | 3580.72→3236.39 |
| 20 ns | NNLS | 1994.21→551.99 | 1668.89→1486.69 | 2600.29→1585.72 |

本条件下均值扣除降低了三种方法的总电荷RMSE，但非负方法仍有较大正偏差，不能称为偏差已消除。
这些数字不可与旧总波形试验直接归因为采样差异：两者的输入、噪声位置及响应模板均不同。

当前逐条版本已先生成X=0/Y=10度完整16种电子学的成对图：strip_delta_mean_scan/mean_comparison.root中有40张六格总画布、1152条统计。
文件result_scope与completed_charge_pairs标明部分范围；其余角度继续运行，完整192对完成后将替换为全范围汇总。

逐条输入、中心条模板扫描现已全部完成：192对/384分析，成对比较含13824条统计。详细数值与失败状态见strip_delta_mean_scan/logs/validation.json和effects.json。
事件signed电荷的修正随条数变化，因此其事件SD/协方差不保证不变；不得沿用总波形固定平移结论。

## 中心条：直入射与双20°重新分析（2026-10-26）

此前strip_delta_mean_scan产物在当前工作区已不保留，本次仅重做normal与inclined_x20_y20两种入射的16组电子学和扣均值前后，共32对、64份分析。
当前输出为result/microtpc/charge/track/study/waveform_mean_comparison_strip；恢复逐条中心条响应宏garfield_strip_charge_analysis.C，旧总波形宏保持不变。
完整方法、五层/总电荷数值、相关性解释、电子学扫描及ROOT图入口见[扣均值与入射比较记录](waveform_mean_comparison_strip.md)。


## 非负GLS小规模比较

逐条分析配置 `useGLSNNLS=true` 时，方法2使用 `SolveGLSNNLS(observed,A,Vwave)`，
矩阵结果名和绘图标签使用 `GLSNNLS`；省略或设为false仍使用原无权NNLS。
本次配置放在 `analysis_simulation/config/microtpc/charge/track/study/test/nnls_weight_comparison_strip/`，
独立结果放在 `analysis_simulation/result/microtpc/charge/track/study/test/nnls_weight_comparison_strip/`，
没有覆盖 `central_incidence` 的原重建结果。
τ=50 ns、采样间隔25 ns的四组试比较方法、条件与结论见 [NNLS权重试验记录](nnls_weight_comparison_strip.md)。

## 中心条与邻条偏差诊断

[test/README.md](strip_response_comparison_strip.md) 记录分层样本的配对对照：中心条/邻条响应、
逐条求解与先求和、中心条A与全条A、无噪声与ADC噪声。
使用 `study/test/garfield_strip_response_diagnostic.C`，独立输出到 `strip_response_diagnostic/`，不替换正式分析结果。


研究结果目录以 `_strip` / `_total` 区分输入重建方式：`_strip` 为各条分别重建后相加，
`_total` 为波形先相加后重建，不表示是否画总电荷。当前已有扣均值、NNLS权重、邻条响应和固定矩阵试验
均归入 `_strip` 研究目录；邻条响应试验内部的总波形对照仍保留原定义。代码中的 `study/test/` 保留待确认含义。
