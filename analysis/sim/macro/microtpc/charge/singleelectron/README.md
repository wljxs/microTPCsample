# 单电子分析

从模拟整形波形准备训练与验证样本，完成总波形/逐条/五层标定、真值残差分析、PCA、同方差及异方差 GLS/LCMV 电荷重建，以及 X 位置重建。计算与汇总入口集中在 `data/`，绘图入口集中在 `plot/`，各自按 `total/`、`regional/`、`strip/`、`position/` 和方法分类。

- X 位置试验见 [单电子 X 位置试验](data/position/study/README.md)。
- 历史试跑、迁移复算核对与逐项验收明细归档在 [HISTORY.md](HISTORY.md)。

## 统一口径与默认样本

- **信号与采样**：DLC 560 V，50 ns 整形，25 ns 采样间隔，保存 0–675 ns 共 28 点（PCA 与真值残差 RMS 使用 25–675 ns 的 27 点）；X 保持原极性，Y 取反。默认关闭邻条筛选。
- **训练与验证划分**：正 `ne` 偶数事例训练，正 `ne` 奇数事例独立验证。验证真值仅用于评分。
- **主要样本**：
  - `x050_070/tier0`（单层抽样，4,979 训练 / 4,989 验证）及 `tier0–4` 五层（24,897 训练 / 24,921 验证）。
  - `x050_070_tier0_grid`（100 发射格抽样 pooled，249,148 训练 / 249,091 验证，[训练](../../../../result/microtpc/charge/singleelectron/sampled/layered/x050_070_tier0_grid/dlc560/tau50ns/dt25ns/pooled/training.root) · [验证](../../../../result/microtpc/charge/singleelectron/sampled/layered/x050_070_tier0_grid/dlc560/tau50ns/dt25ns/pooled/validation.root)）。
  - `10x10` 雪崩库（100 库格 pooled，42,263 训练 / 42,241 验证，另有 15,596 条零增益，[训练](../../../../result/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/pooled/training.root) · [验证](../../../../result/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/pooled/validation.root)）。

## 核心结论速览

### 1. 全局 vs 本格单电荷 GLS 与 PCA（`X_center`，100 格全格配对）

| 样本 | 配对验证数 | 全局 GLS RMSE（电子） | 本格 GLS RMSE（电子） | 本格占优格数 | 协方差 PCA K=3 剩余（全局） | 相关矩阵 PCA K=3 剩余（全局） |
|---|---:|---:|---:|---:|---:|---:|
| 抽样 `x050_070_tier0_grid` | 249,091 | 29.60212 | 14.40627 | 100 / 100 | 0.21718% | 0.93120% |
| 10×10 雪崩库 | 42,241 | 23.93965 | 8.85994 | 100 / 100 | 0.06262% | 0.37237% |

- **MSE 分解**（`RMSE² = bias² + (n−1)/n × SD²`）：抽样从 876.29 降至 207.54 电子²，偏差平方下降占 51.1%、格内方差下降占 48.9%；雪崩库从 573.11 降至 78.50 电子²，偏差平方占 41.3%、格内方差占 58.7%。
- **波形 RMSE（模拟幅度）**：抽样 K=0 全局/本格为 `1.519×10⁻³ / 7.066×10⁻⁴`，协方差 PCA K=3 降至 `7.080×10⁻⁵ / 3.872×10⁻⁵`；雪崩库 K=0 为 `1.068×10⁻³ / 4.100×10⁻⁴`，协方差 PCA K=3 降至 `2.672×10⁻⁵ / 2.552×10⁻⁵`。
- 主要汇总与图：[抽样 GLS 对照](../../../../result/microtpc/charge/singleelectron/sampled/layered/x050_070_tier0_grid/dlc560/tau50ns/dt25ns/comparison/grid_charge_comparison.root) · [雪崩库 GLS 对照](../../../../result/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/comparison/grid_charge_comparison.root) · [抽样全格对照图](../../../../result/microtpc/charge/singleelectron/sampled/layered/x050_070_tier0_grid/dlc560/tau50ns/dt25ns/plots/regional/grid_comparison_plots.root) · [雪崩库全格对照图](../../../../result/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/plots/regional/grid_comparison_plots.root) · [抽样空间图](../../../../result/microtpc/charge/singleelectron/sampled/layered/x050_070_tier0_grid/dlc560/tau50ns/dt25ns/plots/regional/grid_maps.root) · [雪崩库空间图](../../../../result/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/plots/regional/grid_maps.root)。

### 2. 单电荷固定权重 vs 异方差（GLS / LCMV，无额外电子学噪声）

| 样本 / 范围 | 共同验证事例 | 固定权重 GLS | 异方差 GLS | 固定权重 LCMV | 异方差 LCMV（25 电子档） |
|---|---:|---:|---:|---:|---:|
| `x050_070/tier0` | 4,987（全量 4,989） | 29.65125 | 29.87567 | 51.32670 | 32.73554（2 条未收敛） |
| 10×10 雪崩库全库 | 42,241 | 23.93965 | 24.55686 | — | — |
| 雪崩库 `y6/x4`（全库 / 本格） | 394 | 19.97203 / 3.69458 | 20.80538 / 4.46330 | — | — |

- 异方差模型按 25 电子分档（每档 ≥ 30 条、≥ 2 有效档），以档中心平方加权拟合半正定 `V(Q) = V₀ + Q²V₂`。10×10 雪崩库 100 个本格中仅 `y6/x4` 达到 2 个有效档。
- 异方差 LCMV 对分档宽度敏感，消融显示 25 电子档的改善主要来自学到的协方差权重而非逐事例迭代，详见 [HISTORY.md](HISTORY.md#单电荷异方差-lcmv-历史试跑与训练口径)。
- 产物：[tier0 异方差 GLS](../../../../result/microtpc/charge/singleelectron/sampled/layered/x050_070/tier0/dlc560/tau50ns/dt25ns/gls/heteroscedastic) · [雪崩库异方差 GLS](../../../../result/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/gls/heteroscedastic)。

### 3. 五层重建（`x050_070/tier0–4`，使用公共精确条件白化）

[MatrixUtils.h](../../../../pubilc/MatrixUtils.h) 的 `WhitenWithExactConstraints` 将有响应的零方差点作为精确等式（`tier2`：25 ns；`tier3`：25、50 ns；`tier4`：25、50、75 ns），显著压低非发射层串扰：

| 发射层 | 验证数 | 其它四层综合 RMSE（跳过 → 精确） | 逐层 GLS 总电荷 RMSE | 异方差 GLS 总电荷 RMSE | 同方差 LCMV 总电荷 RMSE | 异方差 LCMV 总电荷 RMSE |
|---|---:|---:|---:|---:|---:|---:|
| tier0 | 4,989 | 12.53（精确） | 30.60 | 30.67 | 47.64 | 48.67 |
| tier1 | 4,980 | 14.87（精确） | 31.51 | 31.70 | 44.08 | 40.41 |
| tier2 | 4,986 | 125.63 → 14.64 | 31.17 | 32.28 | 40.58 | 41.22 |
| tier3 | 4,989 | 377.80 → 15.13 | 30.25 | 30.35 | 47.75 | 46.16 |
| tier4 | 4,977 | 537.44 → 7.29 | 29.22 | 29.49 | 43.80 | 45.57 |

单位为电子。产物：[精确条件基线](../../../../result/microtpc/charge/singleelectron/sampled/layered/x050_070/dlc560/tau50ns/dt25ns/five_layer_exact_constraints_rerun) · [五层异方差 GLS](../../../../result/microtpc/charge/singleelectron/sampled/layered/x050_070/dlc560/tau50ns/dt25ns/five_layer_heteroscedastic_gls) · [五层异方差 LCMV](../../../../result/microtpc/charge/singleelectron/sampled/layered/x050_070/dlc560/tau50ns/dt25ns/five_layer_heteroscedastic_lcmv)。

### 4. 增益谱、三种读出模式与 X 位置试验

- **单电子增益谱（Polya 拟合）**：抽样 498,239 条正增益均值 `354.14 ± 0.37`、`θ = 0.8351 ± 0.0035`；雪崩库 100,100 条（含 15,596 零增益）正增益均值 `361.47 ± 0.92`、`θ = 0.8208 ± 0.0083`。
- **三种读出模式（`X_center` / `X_between` / `Y_center`）**：`X_center` 与 `Y_center` 均值和 SD 最接近；`X_between` 峰值比 `X_center` 低约 2.66%（抽样）和 2.87%（雪崩库）。
- **单电子 X 位置试验（`x050_070/tier0`，未见来源 4,430 条）**：负积分截零重心 RMSE 40.42 μm → 线性重心标定 35.58 μm → 物理条匹配模板 **25.29 μm**（条间侧由 139.94 μm 降至 16.33 μm，超过半条距 0 例），详见 [位置试验说明](data/position/study/README.md)。

## 样本准备与分析的接点

- **前处理**：[garfield_prepare_AIinit.C](data/prepare/garfield_prepare_AIinit.C) 从抽样回放或直接模拟生成 `training.root` 与 `validation.root`（按实际漂移时延在 5 ns 网格平移并降采样至 25 ns 间隔的 28 点；正 `ne` 偶数训练、奇数验证；同时写出 `X_center`、`X_between`、`Y_center`）。抽样多格先用 [garfield_pool_sampled_grid_AIinit.C](data/prepare/garfield_pool_sampled_grid_AIinit.C) 按 `z → x → y` 合并（事例号 `5000 × 格顺序号 + 格内事例号`）。
- **分格输入**：[抽样发射格准备](data/regional/prepare/garfield_prepare_sampled_regions_AIinit.C) 和 [雪崩库格准备](data/regional/prepare/garfield_prepare_library_regions_AIinit.C) 共用 [garfield_region_samples_AIinit.h](data/regional/prepare/garfield_region_samples_AIinit.h)，从 `pooled/` 拆出 `z*/y*/x*` 或 `y*/x*` 子目录，保持与全局相同的 `training.root`、`validation.root` 布局。
- **标定与残差**：[总波形标定](data/total/calibration/garfield_total_calibration_AIinit.C) 读取 `training.root`，在 `data/X_center` 保存 `unit_ne_response`（`Σy / Σne`）、`training_mean_residual`、`Vwave_training`（`N−1` 分母）和计数。[总波形真值残差](data/total/ne/garfield_total_residual_AIinit.C) 输出 `ne_total.root`（逐事例 `y − ne·a`、均值与协方差）。
- **PCA**：[协方差 PCA](data/total/pca/garfield_total_covariance_pca_AIinit.C) 与 [相关矩阵 PCA](data/total/pca/garfield_total_correlation_pca_AIinit.C) 各自输出 `basis.root`；[验证投影](data/total/pca/garfield_total_pca_scores_AIinit.C) 输出 `scores.root`；[剩余方差统计](data/total/pca/garfield_total_pca_variance_AIinit.C) 输出 `variance.root`（`K=0–27` 及前 3 阶协方差）；[形状统计](data/total/pca/garfield_total_pca_shape_AIinit.C) 计算各 PC 与平均波形 `M`、时间导数 `D` 的余弦。
- **电荷重建**：
  - 单电荷固定权重 GLS：[garfield_total_charge_gls_AIinit.C](data/total/gls/garfield_total_charge_gls_AIinit.C)（全体与本格共用），回代与卡方由 [garfield_total_gls_waveform_AIinit.C](data/total/gls/garfield_total_gls_waveform_AIinit.C) 计算。
  - 单电荷同方差/异方差 LCMV 与异方差 GLS：位于 `data/total/lcmv/` 与 `data/total/gls/`，均沿用 [MatrixUtils.h](../../../../pubilc/MatrixUtils.h) 白化口径（秩阈值 `σmax × m × 2.3×10⁻¹⁶`，一致性检查 `10⁻⁹、10⁻⁸、2×10⁻⁵`）。
  - 五层重建：位于 `data/total/five_layer/`，共用五层响应 `A`（28×5）与 `WhitenWithExactConstraints`。
- **分格汇总与绘图**：`data/regional/` 按 `event` 一次遍历全局产物并按各格 `validation.root` 归格配对，输出汇总树至 `comparison/`；`plot/` 下所有宏只读已保存的数值结果，不重复做数值求解。

## 常用复算命令

均从仓库根目录执行，示例输出写到临时目录，避免覆盖正式产物。

### 1. 前处理与单电荷全链（全局 + 代表格 + 汇总）

```bash
sample=result/sim/microtpc/charge/singleelectron/sampled/layered/x050_070_tier0_grid/dlc560/tau50ns/dt25ns
cell=z0/y0/x0
macros=analysis/sim/macro/microtpc/charge/singleelectron
preview=$(mktemp -d /tmp/singleelectron-preview-XXXXXX)
regionSamples=$preview/samples
root -l -b -q "$macros/data/regional/prepare/garfield_prepare_sampled_regions_AIinit.C(\"$sample/pooled\",\"$regionSamples\")"
for scope in global "regions/$cell"; do
    input="$regionSamples/$cell"
    [ "$scope" = global ] && input="$sample/pooled"
    output="$preview/$scope"
    root -l -b -q "$macros/data/total/calibration/garfield_total_calibration_AIinit.C(\"$input/training.root\",\"$output/calibration.root\")"
    root -l -b -q "$macros/data/total/ne/garfield_total_residual_AIinit.C(\"$output/calibration.root\",\"$input/validation.root\",\"$output/ne_total.root\")"
    root -l -b -q "$macros/data/total/gls/garfield_total_charge_gls_AIinit.C(\"$output/calibration.root\",\"$input/validation.root\",\"$output/reconstruction.root\")"
done
root -l -b -q "$macros/data/regional/gls/garfield_grid_charge_summary_AIinit.C(\"$preview/global/reconstruction.root\",\"$regionSamples\",\"$preview/comparison/grid_charge_summary.root\")"
root -l -b -q "$macros/data/regional/gls/garfield_grid_charge_comparison_AIinit.C(\"$preview/global/reconstruction.root\",\"$preview/regions\",\"$preview/comparison/grid_charge_comparison.root\")"
```

### 2. PCA（`method=covariance` 或 `correlation`）

```bash
macros=analysis/sim/macro/microtpc/charge/singleelectron
method=covariance
output="$preview/global"
pca="$output/total/pca/$method"
root -l -b -q "$macros/data/total/pca/garfield_total_${method}_pca_AIinit.C(\"$output/calibration.root\",\"$pca/basis.root\")"
root -l -b -q "$macros/data/total/pca/garfield_total_pca_scores_AIinit.C(\"$output/calibration.root\",\"$pca/basis.root\",\"$output/ne_total.root\",\"$pca/scores.root\")"
root -l -b -q "$macros/data/total/pca/garfield_total_pca_variance_AIinit.C(\"$output/calibration.root\",\"$pca/basis.root\",\"$output/ne_total.root\",\"$pca/variance.root\")"
```

### 3. 单电荷 LCMV 与异方差（前 20 条验证试跑，末尾 `0` 为全量）

```bash
macros=analysis/sim/macro/microtpc/charge/singleelectron/data/total
input=result/sim/microtpc/charge/singleelectron/sampled/layered/x050_070/tier0/dlc560/tau50ns/dt25ns
preview=$(mktemp -d /tmp/singleelectron-lcmv-XXXXXX)
root -l -b -q "$macros/calibration/garfield_total_calibration_AIinit.C(\"$input/training.root\",\"$preview/calibration.root\")"
root -l -b -q "$macros/lcmv/garfield_total_lcmv_train_AIinit.C(\"$input/training.root\",\"$preview/calibration.root\",\"$preview/model.root\")"
root -l -b -q "$macros/lcmv/garfield_total_lcmv_validate_AIinit.C(\"$preview/model.root\",\"$input/validation.root\",\"$preview/validation.root\",20)"
root -l -b -q "$macros/gls/garfield_total_gls_heteroscedastic_train_AIinit.C(\"$input/training.root\",\"$preview/calibration.root\",\"$preview/model.root\",\"$preview/gls_hetero_model.root\")"
root -l -b -q "$macros/gls/garfield_total_gls_heteroscedastic_validate_AIinit.C(\"$preview/gls_hetero_model.root\",\"$input/validation.root\",\"$preview/gls_hetero_val.root\",20)"
```

### 4. 五层重建（以 `tier0` 前 20 条为例）

```bash
macros=analysis/sim/macro/microtpc/charge/singleelectron
data=result/sim/microtpc/charge/singleelectron/sampled/layered/x050_070/dlc560/tau50ns/dt25ns
sample=$data/five_layer_recomputed/prepared/tier0
initial=$data/five_layer_exact_constraints_rerun/models/lcmv/tier0.root
preview=$(mktemp -d /tmp/singleelectron-five-layer-XXXXXX)
root -l -b -q "$macros/data/total/five_layer/gls/garfield_five_layer_gls_heteroscedastic_train_AIinit.C(\"$initial\",\"$sample/training.root\",\"$preview/gls_model.root\")"
root -l -b -q "$macros/data/total/five_layer/gls/garfield_five_layer_gls_heteroscedastic_validate_AIinit.C(\"$preview/gls_model.root\",\"$sample/validation.root\",\"$preview/gls_val.root\",20)"
root -l -b -q "$macros/plot/total/five_layer/garfield_five_layer_charge_plot_AIinit.C(\"$preview/gls_val.root\",\"$preview/charge.root\")"
```

### 5. 增益谱、模式对照与常用绘图

```bash
macros=analysis/sim/macro/microtpc/charge/singleelectron
pooled=result/sim/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/pooled
comparison=result/sim/microtpc/charge/singleelectron/sampled/layered/x050_070_tier0_grid/dlc560/tau50ns/dt25ns/comparison
preview=$(mktemp -d /tmp/singleelectron-plot-XXXXXX)
root -l -b -q "$macros/data/total/ne/garfield_total_mode_comparison_AIinit.C(\"$pooled/validation.root\",\"$preview/total_modes.root\")"
root -l -b -q "$macros/data/gain/garfield_gain_AIinit.C(\"$pooled/training.root\",\"$pooled/validation.root\",\"$preview/gain.root\")"
root -l -b -q "$macros/plot/regional/comparison/garfield_grid_comparison_plot_AIinit.C(\"$comparison\",\"$preview/grid_comparison_plots.root\",\"x050_070_tier0_grid\")"
root -l -b -q "$macros/plot/regional/comparison/garfield_grid_map_plot_AIinit.C(\"$comparison\",\"$preview/grid_maps.root\")"
```

## 代码文件索引

| 目录 | 文件 |
|---|---|
| `data/gain/` | [garfield_gain_AIinit.C](data/gain/garfield_gain_AIinit.C) |
| `data/position/study/` | [README.md](data/position/study/README.md) · [garfield_singleelectron_x_position_AIinit.C](data/position/study/garfield_singleelectron_x_position_AIinit.C) · [garfield_singleelectron_x_position_templates_AIinit.C](data/position/study/garfield_singleelectron_x_position_templates_AIinit.C) |
| `data/position_charge/` | [README.md](data/position_charge/README.md) · [准备](data/position_charge/garfield_position_charge_prepare_AIinit.C) · [比较](data/position_charge/garfield_position_charge_comparison_AIinit.C) · `global_gls/` · `concat_84d_gls/` · `reco_y_bin_gls/` · `truth_y_bin_gls/` · `global_lcmv/` · `reco_y_bin_lcmv/` · `global_ols/` · `reco_y_bin_ols/` · `global_nnls/` · `reco_y_bin_nnls/` · `global_glsnnls/` · `reco_y_bin_glsnnls/` |
| `data/prepare/` | [garfield_prepare_AIinit.C](data/prepare/garfield_prepare_AIinit.C) · [garfield_pool_sampled_grid_AIinit.C](data/prepare/garfield_pool_sampled_grid_AIinit.C) |
| `data/regional/` | [garfield_grid_waveform_charge_AIinit.C](data/regional/garfield_grid_waveform_charge_AIinit.C) |
| `data/regional/gls/` | [garfield_grid_charge_comparison_AIinit.C](data/regional/gls/garfield_grid_charge_comparison_AIinit.C) · [garfield_grid_charge_summary_AIinit.C](data/regional/gls/garfield_grid_charge_summary_AIinit.C) · [garfield_library_gls_heteroscedastic_summary_AIinit.C](data/regional/gls/garfield_library_gls_heteroscedastic_summary_AIinit.C) |
| `data/regional/pca/` | [garfield_grid_global_pca_summary_AIinit.C](data/regional/pca/garfield_grid_global_pca_summary_AIinit.C) · [garfield_grid_pca_shape_AIinit.C](data/regional/pca/garfield_grid_pca_shape_AIinit.C) · [garfield_grid_pca_summary_AIinit.C](data/regional/pca/garfield_grid_pca_summary_AIinit.C) · [garfield_pca_reference_calibration_AIinit.C](data/regional/pca/garfield_pca_reference_calibration_AIinit.C) |
| `data/regional/prepare/` | [garfield_prepare_library_regions_AIinit.C](data/regional/prepare/garfield_prepare_library_regions_AIinit.C) · [garfield_prepare_sampled_regions_AIinit.C](data/regional/prepare/garfield_prepare_sampled_regions_AIinit.C) · [garfield_region_samples_AIinit.h](data/regional/prepare/garfield_region_samples_AIinit.h) |
| `data/strip/` | [条位](data/strip/garfield_strip_channels_AIinit.h) · [标定](data/strip/calibration/garfield_strip_calibration_AIinit.C) · [验证残差](data/strip/ne/garfield_strip_residual_AIinit.C) · [协方差 PCA](data/strip/pca/garfield_strip_covariance_pca_AIinit.C) · [PCA 形状](data/strip/pca/garfield_strip_pca_shape_AIinit.C) |
| `data/total/calibration/` | [garfield_total_calibration_AIinit.C](data/total/calibration/garfield_total_calibration_AIinit.C) |
| `data/total/five_layer/` | [garfield_five_layer_reconstruct_AIinit.C](data/total/five_layer/garfield_five_layer_reconstruct_AIinit.C) · [garfield_five_layer_response_AIinit.C](data/total/five_layer/garfield_five_layer_response_AIinit.C) |
| `data/total/five_layer/gls/` | [异方差 GLS 训练](data/total/five_layer/gls/garfield_five_layer_gls_heteroscedastic_train_AIinit.C) · [异方差 GLS 验证](data/total/five_layer/gls/garfield_five_layer_gls_heteroscedastic_validate_AIinit.C) |
| `data/total/five_layer/lcmv/` | [garfield_five_layer_lcmv_train_AIinit.C](data/total/five_layer/lcmv/garfield_five_layer_lcmv_train_AIinit.C) · [garfield_five_layer_lcmv_validate_AIinit.C](data/total/five_layer/lcmv/garfield_five_layer_lcmv_validate_AIinit.C) · [garfield_five_layer_lcmv_heteroscedastic_train_AIinit.C](data/total/five_layer/lcmv/garfield_five_layer_lcmv_heteroscedastic_train_AIinit.C) · [garfield_five_layer_lcmv_heteroscedastic_validate_AIinit.C](data/total/five_layer/lcmv/garfield_five_layer_lcmv_heteroscedastic_validate_AIinit.C) |
| `data/total/gls/` | [garfield_total_charge_gls_AIinit.C](data/total/gls/garfield_total_charge_gls_AIinit.C) · [garfield_total_gls_waveform_AIinit.C](data/total/gls/garfield_total_gls_waveform_AIinit.C) · [单层异方差 GLS 训练](data/total/gls/garfield_total_gls_heteroscedastic_train_AIinit.C) · [单层异方差 GLS 验证](data/total/gls/garfield_total_gls_heteroscedastic_validate_AIinit.C) |
| `data/total/lcmv/` | [garfield_total_lcmv_heteroscedastic_train_AIinit.C](data/total/lcmv/garfield_total_lcmv_heteroscedastic_train_AIinit.C) · [garfield_total_lcmv_heteroscedastic_validate_AIinit.C](data/total/lcmv/garfield_total_lcmv_heteroscedastic_validate_AIinit.C) · [garfield_total_lcmv_train_AIinit.C](data/total/lcmv/garfield_total_lcmv_train_AIinit.C) · [garfield_total_lcmv_validate_AIinit.C](data/total/lcmv/garfield_total_lcmv_validate_AIinit.C) |
| `data/total/ne/` | [garfield_total_mode_comparison_AIinit.C](data/total/ne/garfield_total_mode_comparison_AIinit.C) · [garfield_total_residual_AIinit.C](data/total/ne/garfield_total_residual_AIinit.C) |
| `data/total/pca/` | [garfield_total_correlation_pca_AIinit.C](data/total/pca/garfield_total_correlation_pca_AIinit.C) · [garfield_total_covariance_pca_AIinit.C](data/total/pca/garfield_total_covariance_pca_AIinit.C) · [garfield_total_pca_scores_AIinit.C](data/total/pca/garfield_total_pca_scores_AIinit.C) · [garfield_total_pca_shape_AIinit.C](data/total/pca/garfield_total_pca_shape_AIinit.C) · [garfield_total_pca_variance_AIinit.C](data/total/pca/garfield_total_pca_variance_AIinit.C) |
| `plot/gain/` | [garfield_gain_plot_AIinit.C](plot/gain/garfield_gain_plot_AIinit.C) |
| `plot/regional/` | [garfield_grid_map_number_AIinit.h](plot/regional/garfield_grid_map_number_AIinit.h) |
| `plot/regional/comparison/` | [garfield_grid_comparison_plot_AIinit.C](plot/regional/comparison/garfield_grid_comparison_plot_AIinit.C) · [garfield_grid_map_plot_AIinit.C](plot/regional/comparison/garfield_grid_map_plot_AIinit.C) |
| `plot/regional/gls/` | [garfield_grid_gls_plot_AIinit.C](plot/regional/gls/garfield_grid_gls_plot_AIinit.C) · [garfield_library_gls_heteroscedastic_plot_AIinit.C](plot/regional/gls/garfield_library_gls_heteroscedastic_plot_AIinit.C) |
| `plot/regional/ne/` | [garfield_grid_waveform_plot_AIinit.C](plot/regional/ne/garfield_grid_waveform_plot_AIinit.C) · [garfield_grid_waveform_summary_plot_AIinit.C](plot/regional/ne/garfield_grid_waveform_summary_plot_AIinit.C) |
| `plot/regional/pca/` | [garfield_grid_pca_score_plot_AIinit.C](plot/regional/pca/garfield_grid_pca_score_plot_AIinit.C) · [garfield_grid_pca_shape_plot_AIinit.C](plot/regional/pca/garfield_grid_pca_shape_plot_AIinit.C) |
| `plot/strip/` | [波形和残差](plot/strip/ne/garfield_strip_residual_plot_AIinit.C) · [PCA 方差](plot/strip/pca/garfield_strip_pca_plot_AIinit.C) · [PCA 得分](plot/strip/pca/garfield_strip_pca_scores_plot_AIinit.C) · [PCA 形状和余弦](plot/strip/pca/garfield_strip_pca_shape_plot_AIinit.C) |
| `plot/total/calibration/` | [garfield_total_calibration_plot_AIinit.C](plot/total/calibration/garfield_total_calibration_plot_AIinit.C) |
| `plot/total/five_layer/` | [garfield_five_layer_charge_plot_AIinit.C](plot/total/five_layer/garfield_five_layer_charge_plot_AIinit.C) · [garfield_five_layer_response_plot_AIinit.C](plot/total/five_layer/garfield_five_layer_response_plot_AIinit.C) · [五层异方差协方差](plot/total/five_layer/garfield_five_layer_gls_heteroscedastic_covariance_plot_AIinit.C) |
| `plot/total/gls/` | [garfield_total_gls_chi_square_plot_AIinit.C](plot/total/gls/garfield_total_gls_chi_square_plot_AIinit.C) · [garfield_total_gls_covariance_plot_AIinit.C](plot/total/gls/garfield_total_gls_covariance_plot_AIinit.C) · [garfield_total_gls_plot_AIinit.C](plot/total/gls/garfield_total_gls_plot_AIinit.C) · [单层异方差 GLS 诊断图](plot/total/gls/garfield_total_gls_heteroscedastic_plot_AIinit.C) |
| `plot/total/ne/` | [garfield_total_mode_comparison_plot_AIinit.C](plot/total/ne/garfield_total_mode_comparison_plot_AIinit.C) · [garfield_total_waveform_examples_AIinit.C](plot/total/ne/garfield_total_waveform_examples_AIinit.C) · [garfield_total_waveform_plot_AIinit.C](plot/total/ne/garfield_total_waveform_plot_AIinit.C) |
| `plot/total/pca/` | [garfield_total_pca_plot_AIinit.C](plot/total/pca/garfield_total_pca_plot_AIinit.C) · [garfield_total_pca_residual_plot_AIinit.C](plot/total/pca/garfield_total_pca_residual_plot_AIinit.C) · [garfield_total_pca_shape_plot_AIinit.C](plot/total/pca/garfield_total_pca_shape_plot_AIinit.C) |
