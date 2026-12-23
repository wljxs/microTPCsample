# 整形、五层电荷重建与白化研究

从项目根目录加载单个宏：

```cpp
.L analysis_simulation/macro/shaper/study_shaper_covariance.C+
```

数学、波形和绘图函数来自 `../../pubilc/` 下的公共头文件。分析不区分入射角，直接指定事件 ROOT、模板目录和输出目录。事件参数也接受包含 `events.root` 的目录。

## 四个研究入口

| 入口 | 目的 | 是否逐事件重建电荷 |
|---|---|---|
| `study_charge` | 一个或多个采样/整形设置的五层 GLS、积分/峰值总电荷及 MC 比较 | 是 |
| `study_shaper_scan` | 阶数、时间常数、混合整形响应扫描及候选选择 | 否，仅模型评价 |
| `study_whitening` | 白化效果、条件数、奇异值谱、信息矩阵和模型误差协方差 | 否 |
| `plot_saved_results` | 从已有电荷树重画总电荷，或比较多个逐层结果 | 否，不读取模拟事件 |

不再提供旧研究接口、独立负值统计、批处理总入口或一次性的模拟批次合并工具。既有模拟输入文件不变。

### 电荷研究

```cpp
// 默认：5/25 ns 采样 × 一阶 tau=5/25/50 ns，并生成原三组集中对比。
study_charge();

// 单个设置：参数依次为事件、输出目录、标签、模板目录、{采样间隔,tau}列表。
study_charge("simulation/result/apv25_experiment_shaper_x20_y0/events.root",
             "analysis_simulation/result/shaper/shaper_covariance/inclined_incidence", "x20_y0",
             nullptr, {{5.,25.}});

// 相同入口更换数据，例如已有直入射样本；单电子模板独立指定。
study_charge("analysis_simulation/result/shaper/shaper_covariance/normal_incidence/input/events.root",
             "analysis_simulation/result/shaper/shaper_covariance/normal_incidence", "xy_normal",
             "simulation/result/apv25_experiment_shaper_x20_y0");
```

设置列表为空时使用六组默认组合，非空时只计算指定组合。此入口研究一阶响应；多阶及混合响应在扫描入口中使用同一响应构造函数。
模板参数省略时使用事件文件所在目录中的 `mean_total/mean_total0.root` 至 `mean_total4.root`。这些文件由 `simulation/analysis/mean_total.C` 对 `tiers/tierN.root` 中 `ne>0` 事件生成。
只有提供原来的三组设置（5ns/tau5、5ns/tau25、25ns/tau25）时，才自动生成原三组集中对比。其他设置之间的比较由 `plot_saved_results` 明确选择。

### 整形扫描

```cpp
// 默认25ns采样，不限制达峰时间。
study_shaper_scan();

// 依次指定事件、输出目录、ADC sigma、达峰时间上限、采样间隔。
study_shaper_scan("simulation/result/apv25_experiment_shaper_x20_y0/events.root",
                  "analysis_simulation/result/shaper/shaper_covariance/inclined_incidence/shaper_covariance_shorter_x20_y0",
                  5.,25.,25.);
study_shaper_scan("simulation/result/apv25_experiment_shaper_x20_y0/events.root",
                  "analysis_simulation/result/shaper/shaper_covariance/inclined_incidence/shaper_covariance_5ns_x20_y0",
                  5.,25.,5.);
```

继续扫描78个候选，顺序、达峰时间筛选和选择标准不变：组合噪声下最坏X/Y层间相关系数最小，且两个方向的模型方差之和均不超过基准的110%。
保留旧中心条带 `matrix.root` 与逐事件原整形残差两项参考检查。第六个参数可指定模板目录，第七个参数可指定对应的残差参考文件；默认参考文件属于原斜入射样本。更换扫描输入时，必须提供与该输入对应的参考数据，不能把参考检查理解为入射角识别。
纯模拟残差 GLS 在部分候选下病态时，保留原异常和NaN诊断；不增加隐式ridge，不放宽阈值。组合噪声求解独立检查。

### 白化和采样信息

```cpp
study_whitening();
study_whitening("analysis_simulation/result/shaper/shaper_covariance/normal_incidence/input/events.root",
                "analysis_simulation/result/shaper/shaper_covariance/normal_incidence", "xy_normal",
                "simulation/result/apv25_experiment_shaper_x20_y0");
```

直接读取事件和模板，建立tau=25/50ns、采样间隔25/5ns对应的A、V，不再要求先生成电荷研究结果。
保留稳定求解检查、直接Cholesky白化和SVD，以及以下检查：

- 25ns采样点和协方差是5ns网格对应的子集。
- 信息矩阵与模型电荷协方差互为逆矩阵。
- 新增采样的信息增益及协方差减少量为半正定。

`B=L^-1 A`，其中 `V_total=L L^T`；`F=B^T B`，模型 `C=F^-1`。
模型协方差与相对MC计算的经验电荷误差协方差是两种不同量，不能混用。

### 已有结果重画和比较

```cpp
// 单文件：从已有逐层、总电荷树重画总电荷；空输出路径表示更新该文件。
plot_saved_results({"analysis_simulation/result/shaper/shaper_covariance/inclined_incidence/inclined_x20_y0/tau25ns/dt5ns/layer_charges_sample5ns_n1_tau25ns.root"},
                   "", "x20_y0");

// 多文件：生成逐层残差和电荷对比。仅比较同一批MC事例。
plot_saved_results({"/path/to/layer_charges_sample5ns_n1_tau5ns.root",
                    "/path/to/layer_charges_sample5ns_n1_tau25ns.root"},
                   "/path/to/comparison.root", "sample");
```

传入原三组设置且顺序为5ns/tau5、5ns/tau25、25ns/tau25时，保持原来的对比布局：三组残差画布，以及固定5ns采样的两种tau电荷叠加。
其他文件组合则叠加所有指定设置。单文件另存到新路径时，只写总电荷画布和总电荷树；更新原文件时保留其他对象。

## 单文件组织与数据流

```text
参数与数据结构
  TemplateData、ResponseModel、EventTruth、ChargeResults、评价指标
共用计算
  ReadMeanTemplates、ReadWaveformResiduals（直接接收 TTree）
  BuildResponse → EstimateWaveformCovariance → StableWhiten
  AnalyzeEvent → ComputeChargeStatistics
结果读取与输出
  ReadChargeCase、WriteLayerCharges、WriteChargeResiduals
  WriteTotalCharges、WriteScanResults、WriteSamplingResults
电荷任务组织
  RunShaperCases
研究入口
  study_charge、study_shaper_scan、study_whitening、plot_saved_results
```

研究入口直接打开 ROOT 文件、读取 metadata 并绑定各自需要的分支；不再通过输入包装结构读取。
`AnalyzeEvent` 直接接收 X/Y 波形数组，初级电离真值在电荷任务的事件循环中统计。模型、随机数状态和最终结果分别保存。

需要GLS的任务均先读取模板、构造H/A，再遍历全部事件估计V，最后按噪声模型求M。只有需要电荷的任务再次遍历全部事件做重建；扫描和白化不强制执行这一步。
协方差仍采用“逐事件计算残差 → 整形/采样每个残差样本 → 原Covariance函数”，不改成先算原始协方差再做 `H*Cov(raw)*H^T`。
全部10000个事例用于统计，也用于后续分析，不划分训练集和验证集。
绘图只接收已计算好的电荷、真值、统计量及绘图范围，不重新读取模拟事件或构造M。

## 计算约定

- 原始波形：5ns、140点、700ns，方向内全部条带求和，比例4200，Y反号。
- 当前代码直接使用 `h(t)=exp(n)*(t/(n*tau))^n*exp(-t/tau)`，t>0，不再按基准核积分缩放。本文既有等面积归一化研究结果保留原计算条件，重新运行使用原生核。
- A是每个初始电子的全部条带平均响应，和事件输入使用相同条带约定。
- 波形残差：事件总波形减去各层真实雪崩电子数乘单位雪崩电子模板。
- MC等效电荷：`tier_avalanche_ne / meanAvalancheGain`（平均增益仅统计模板中 `ne>0` 的事件），保留雪崩涨落，不拟合标度。
- 固定设置的无额外ADC和有ADC两种波形，均使用 `V+25I` 对应的同一个M。
- ADC每采样点独立高斯sigma=5，种子 `20261016+d`；每设置、每方向分别保存生成器和正态分布状态，事例及采样顺序不变。
- GLS通过原来的缩放、Cholesky白化和SVD求解，保持MA=I；无非负约束。
- 协方差去均值、分母N-1；RMSE保留偏差。总残差方差检查包含全部层间非对角协方差。
- 积分法：`sampleDt*sum(y)/referenceIntegral`；峰值法：`max(y)/referencePeak`。
- 单位总电荷参考波形为 `A*w`，w为各层厚度占比；不使用MC分布拟合标定。

负值在GLS的 `q=M*y` 后逐层标记，数值不截断、不置零。没有负值计数、比例或专门统计文件。

## ROOT 输出

文件名、原有画布和数据分支保持。只保存完整TCanvas和TTree；TH1/TH2/TGraph只嵌入画布，不另存图片、数值矩阵或说明对象。

- `layer_charges`、`layer_charges_log`：五层电荷和MC叠加。
- `sample..._charge_residuals`：逐层残差；同前缀的协方差、相关矩阵热图画布。
- `total_charge_distributions`、`total_charge_estimator_comparison`：总电荷方法及MC对比，分箱宽1、中心对齐整数。
- `total_charge_vs_MC`、`total_charge_residuals`：关联图和总残差。
- `reconstructed_charges`：原有逐层电荷、MC真值分支；新增 `negative_no_added_ADC[5]/O` 和 `negative_ADC_sigma5[5]/O` 两组负值标记。
- `total_charges`：原有逐事件GLS、积分、峰值总电荷及电离真值分支。
- `simulation_metadata`：原输入元数据和原有分析来源、噪声设置、统计/分析事例数分支。

已有 `q_ADC_sigma5` 等分支名保留。独立负值统计文件不再生成，图上的负值比例文字也移除。

直入射原始输入仍位于 `analysis_simulation/result/shaper/shaper_covariance/normal_incidence/input/events.root`，保留四批独立种子42/43/44/45的合并元数据。单电子模板继续共用 `simulation/result/apv25_experiment_shaper_x20_y0/tiers/`。输入文件和 `study_linear_decorrelation.C` 不在本次重构范围内。

## 全条带模板预处理

从项目根目录逐层运行 `mean_total.C(层号, tiers目录, mean_total输出目录)`，参数形式与 `mean.C` 一致。详细格式见 `simulation/SIMULATION_WORKFLOW.md`。全条带模板保留模拟原始单位，分析加载时再乘4200并翻转Y。

新口径为：平均波形=选中信号总和/非零雪崩事件数，平均增益=选中ne总和/非零雪崩事件数，单位雪崩电子响应=选中信号总和/选中ne总和。旧中心条带参考仍单独读取 `mean/meanN.root`，不由全条带模板代替。

历史分析结果未重新生成，其模板口径可能与新结果不同。修改源模板后须重新运行mean_total，不对缺失结果隐式回退到旧统计方式。

模板读取实现位于 `analysis_simulation/pubilc/WaveformProcessing.h`：`ReadMeanTemplates()` 通过 `total=true/false` 选择全条或中心条模板，返回 `SimAnalysis::TemplateData`。研究入口直接调用读取器并检查固定时间网格；扫描入口另行加载中心条带参考。
