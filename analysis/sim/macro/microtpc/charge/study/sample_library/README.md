# 抽样库分析：四个入口

所有命令从项目根目录运行。峰值/积分共用一次波形读取；参考构造、修正和验证的阶段在对应入口内部完成。
每个入口集中保存一个ROOT，旧的13个分步入口已删除，历史研究记录及ROOT结果保留。

## 已知条件与物理量

- 原始输入`simulation/analysis/samplelibrary_avalanche.root`，100个region，140点/5ns；位置x0/y0为cm。
- H为28×140整形采样矩阵，τ=50ns、采样25ns、700ns窗口，不加ADC噪声或4200幅度标定。
- 偶数source_entry训练，奇数验证。ne是整次单电子雪崩的电子数，不是分配给各条的收集电子真值。
- 邻条独立要求有符号积分比`I_neighbor/I_center>0.01`，不取绝对值、不叠加C cut；中心、X两条之间和总波形按原定义保留。
- X中心三路和X两条之间的两路是不同组合，不把五路同时相加。Y为中心及左右邻三路。
- 峰值与积分的主极性显示为X原极性、Y翻正。ne基准诊断保留原始Y极性，其后参考/分配/修正统一翻正；共享采样树保存原极性并明确注明。

## 文件与输出

默认输出目录为：
`result/sim/microtpc/charge/study/sample_library_residual/tau50ns/dt25ns/cut_1percent/merged/`。

| 入口 | 内容 | 输出 |
|---|---|---|
| [garfield_sample_library_signal_analysis_AIinit.C](garfield_sample_library_signal_analysis_AIinit.C) | 峰值–ne、积分–ne、积分–峰值、邻条/中心比值、四区图与区域拟合叠线 | `signal_analysis.root` |
| [garfield_sample_library_reference_residual_AIinit.C](garfield_sample_library_reference_residual_AIinit.C) | ne参考、信号份额、总/对应条等积分参考、直接均值、平均残差及SD/协方差 | `reference_residual.root` |
| [garfield_sample_library_correction_validation_AIinit.C](garfield_sample_library_correction_validation_AIinit.C) | 训练6组条件平均残差、独立验证、全样本/范围内B、配对bootstrap | `correction_validation.root` |
| [garfield_sample_library_residual_pca_AIinit.C](garfield_sample_library_residual_pca_AIinit.C) | 训练残差主成分、独立验证方差、系数与ne/积分/峰值的关系 | `pca.root` |

## 研究流程与共同输入

信号相关入口独立运行；其余依赖为：

`reference_residual → correction_validation → residual_pca`

PCA同时读取reference和correction两个ROOT。
参考入口一次读取8路波形并保留共享整形观测；修正及PCA读取这份观测，不再重复读原始库或重新整形。
每个入口始终把X/Y、组合和各条分别统计；合并文件不意味着混合数据或合并训练/验证。

### 信号相关统计

同一波形同时提取主极性峰值与25ns矩形有符号积分。总波形先相加，再取峰值或积分。
偶数正ne记录只定义12组分位边界，奇数记录供二维图、均值及描述性直线检验；ne0保留于密度图，排除于ne直线/Pearson。
四位置区由库x0/y0范围中点确定，各区各自训练边界。GLS组均值直线仍以SEM作权重；积分–峰值及比值的OLS只作描述性诊断，不用于修正。
稀疏区域跳过无依据的拟合，不让一个无解区域中止其他图。

- 根目录`signal_features`是唯一共享验证观测树：来源ID、ne、位置、11路峰值/积分及逐条接受标记。
- 数组0..4为X五路，5..7为Y三路，8/9/10为X中心总、X跨条总、Y总。
- `signal_peak_vs_avalanche_X/Y`、`signal_integral_vs_avalanche_X/Y`和`total_signal_...`保存对应关系的总画布、组统计和拟合。
- `signal_peak_vs_integral_X/Y`、`total_signal_peak_vs_integral_X/Y`保存配对关系和逐记录OLS统计。
- `neighbor_central_ratios_X/Y`保存两侧邻/中心的比值、有效性、统计与图；固定显示范围与溢出计数保留。
- `position_quadrants/region0..3/`保留分区的数值组统计、拟合及独有的偏离直线图。主关系目录中`channel_N_quadrants`保存四区总画布，不另存重复密度画布。

### 参考波形与残差

入口按构造ne模型→信号分配对照→等积分参考→均值/协方差的顺序展开。原分配诊断保留，作为对照而非逐条真值假设。

- 根目录`sampled_library`保存同源的训练/验证整形观测，shaped[8][28]为原始极性；H只负责整形采样。
- `X/model`、`Y/model`：单位ne响应、6组边界、ne基准残差及原二次描述性拟合。
- `X/allocation`、`Y/allocation`：own/ne、积分份额、峰值份额三模型，使用相同有限分母样本。归一化分母仍含对应组合全部原条。
- `X/equal_integral`、`Y/equal_integral`：总形状/对应条形状按每条实际积分缩放后的对照、固定训练平均参考。
- `direct_mean`：同批均值、独立训练均值、等积分训练均值三种参考。每行一根条、三列分别显示；总体及分电荷组的棒是事件标准差sqrt(Vwave_jj)。
- `direct_mean/Vwave_*`为总体/组内28×28时间协方差，保留t0零行；直接扣两个固定参考的协方差相同，共用direct矩阵，不重复保存。

B先对同条所有事件的残差平均，再对25..675ns的27点求平方平均并开根号。
事件SD和协方差描述波动，不是均值估计的不确定度；它们来自模拟波形的散布，并非另加的电子学噪声。
同批直接扣均值的总体平均残差恒为零，但事件标准差非零；分电荷组不强制归零。
中间allocation/equal_integral的逐事件树在内部使用后撤下，共享输入以sampled_library为准，不再重复保存观测。

### 修正与独立验证

同一个入口分两个阶段：TrainAndCorrect只用偶数来源训练模板，奇数来源产生前后残差；EvaluateCorrection统一做验证统计，避免重复汇总或画图。
初始残差仍为对应条等积分参考扣除后的残差。每条训练6组平均残差，按训练组平均ne节点线性插值；节点范围外和ne0保持原值。
MC-ne仍用于选修正模板，因此属于研究候选，不是实际数据上的已验证方案。

- `X/`、`Y/`：training_templates、training_residual_templates、validation_corrections及固定模型参数。
- `evaluation/all_positive`：全部保留正ne验证事件，包括未修正尾部，为主评价。
- `evaluation/in_range`：仅插值范围内的辅助对照。
- 每个评价目录集中保存总体/六电荷组曲线、B及delta_B、逐事件RMS、来源配对bootstrap、数值树和协方差。

这些评价曲线沿用SEM以展示均值估计误差，和reference/direct_mean中的事件SD棒分开解释。
bootstrap对同一source的X/Y各条、前后和时间向量成组抽样；训练模型固定，不确定度只包含验证统计。
默认1000次，种子20261029。稀疏/范围外事件不会为了使结果变好而删除。

### PCA

各条独立，使用25..675ns的27个采样点，训练中心化协方差后作ROOT本征分解，不逐时间点标准化。
偶数训练模式，奇数只验证；保留原模式符号约定、逐成分方差比例、系数对ne/实际波形积分/峰值的二维关系。
系数由残差直接投影所得，是形状描述能力，不是可部署修正效果。
PCA验证平均曲线棒仍为SEM；事件波动由协方差、本征值及score方差描述。

## 调用

完整数据的入口顺序如下；执行会生成/覆盖merged下对应的新文件，不覆盖历史分步ROOT。

```cpp
.L analysis/sim/macro/microtpc/charge/study/sample_library/garfield_sample_library_signal_analysis_AIinit.C
garfield_sample_library_signal_analysis_AIinit();
.L analysis/sim/macro/microtpc/charge/study/sample_library/garfield_sample_library_reference_residual_AIinit.C
garfield_sample_library_reference_residual_AIinit();
.L analysis/sim/macro/microtpc/charge/study/sample_library/garfield_sample_library_correction_validation_AIinit.C
garfield_sample_library_correction_validation_AIinit();
.L analysis/sim/macro/microtpc/charge/study/sample_library/garfield_sample_library_residual_pca_AIinit.C
garfield_sample_library_residual_pca_AIinit();
```

signal和reference参数依次为maxEntriesPerRegion、outputFile、inputFile。maxEntriesPerRegion=0全量，正数仅选每区前N条；要求所选样本能覆盖各条训练/验证及6组模板。
correction参数依次为referenceFile、bootstrapReplicates、seed、outputFile；bootstrapReplicates>=2。
PCA参数依次为referenceFile、correctionFile、outputFile。

小样本检查示例，使用独立临时输出，训练/验证范围始终一致：

```cpp
garfield_sample_library_signal_analysis_AIinit(20,"/tmp/library_signal_small.root");
garfield_sample_library_reference_residual_AIinit(20,"/tmp/library_reference_small.root");
garfield_sample_library_correction_validation_AIinit("/tmp/library_reference_small.root",40,20261029,"/tmp/library_correction_small.root");
garfield_sample_library_residual_pca_AIinit("/tmp/library_reference_small.root","/tmp/library_correction_small.root","/tmp/library_pca_small.root");
```

自定义输入/输出时通过参数传递，不手工把临时结果复制到正式目录。检查后删除临时ROOT。

## 合并校验与历史结论

以原14个宏为基准，逐区20条、40次bootstrap，从原始库独立生成旧分步结果和新结果。
在删除重复中间树之前比较539个数值对象；最终版本对483个保留数值对象继续比较，组均值/拟合/模板、B、SD/协方差、修正前后记录、两个范围的全部bootstrap及PCA均在rtol=1e-9、atol=1e-16内一致。
共享signal_features另逐条核对40种旧信号统计范围的来源ID、ne、峰值、积分和cut，rtol=1e-12、atol=1e-16内一致。
四个宏独立编译、端到端运行并重开画布；确认没有重复key周期，重复的观测树和四区密度画布已移除。
未重跑全库模拟或覆盖正式结果，临时输入/输出、脚本、日志和构建产物清理。

原研究的限制仍成立：MC-ne修正在部分电荷段改善，不代表总体B改善；PCA解释大部分波动不代表能预测它；时间对齐曾降低波动但增大总体B。
旧记录下的数值及ROOT路径保留为历史证据，旧分步命令已撤下。关键记录：

- [峰值/积分/位置原研究](../../../../../record/charge/study/sample_library_residual/tau50ns/dt25ns/signal_integral_vs_avalanche.md)
- [参考与等积分残差](../../../../../record/charge/study/sample_library_residual/tau50ns/dt25ns/cut_1percent/equal_integral_own.md)
- [标准差与协方差](../../../../../record/charge/study/sample_library_residual/tau50ns/dt25ns/cut_1percent/direct_mean.md)
- [原修正主评价](../../../../../record/charge/study/sample_library_residual/tau50ns/dt25ns/cut_1percent/residual_evaluation.md)
- [PCA诊断](../../../../../record/charge/study/sample_library_residual/tau50ns/dt25ns/cut_1percent/residual_pca.md)
- [已退出的时间对齐试验](../../../../../record/charge/study/sample_library_residual/tau50ns/dt25ns/cut_1percent/time_alignment.md)

## 按当前AGENTS.md的代码阅读约定

- 四个主入口标明已知输入、研究目标与阶段顺序；内部阶段注明训练/验证切换、方法分支和统计汇合。
- 信号计算分开保存逐条量与组合总量，仅在导出signal_features时按原11路布局拼接；导出树及筛选不变。
- 参考对照的方法和ne范围分类使用具名枚举，数值编号保持原ROOT定义。组均值描述性拟合不是电荷标定或重建，参数协方差来自输入SEM。
- 简单行列复制、对角读取、PCA投影和平方和采用ROOT原生操作；相关注释明确只读/可写视图、独立副本、矩阵尺寸和SetSub实际写入范围。
- 本轮仅整理代码表达：每区20条、40次配对bootstrap，四个入口独立编译并跑通。比较461个数值对象(319个矩阵/向量、142棵数值树)，来源ID/筛选/计数与树结构一致；拟合、B/RMS/SD/协方差、bootstrap和PCA在矩阵rtol=1e-10及树rtol=1e-9、atol=1e-16内一致。
- 未重跑全量模拟或改写正式结果，临时验证文件和构建产物清理。

## 单电子DLC分析

DLC 560 V 的两个分析宏、研究说明和运行命令见[旧版单电子归档](../../../old/singleelectron/README.md)。
