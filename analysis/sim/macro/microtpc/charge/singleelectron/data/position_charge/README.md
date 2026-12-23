# 单电子 Y 位置-电荷联动（同方差 GLS / LCMV 试验）

采用“共用准备（`prepare`）+ 各方法独立子目录与入口 + 统一比较（`comparison`）”结构，沿用 [MatrixUtils.h](../../../../../../pubilc/MatrixUtils.h) 的 `WhitenWithExactConstraints` 公共口径。

## 入口组织

| 阶段 / 方法 | 入口 | 产物 |
|---|---|---|
| 共用工具 | [PositionChargeGlsUtils_AIinit.h](PositionChargeGlsUtils_AIinit.h) | 读取 `prepared.root`、单电荷 OLS / NNLS / GLS / GLSNNLS / LCMV 拟合与统计辅助函数 |
| 共用准备 | [garfield_position_charge_prepare_AIinit.C](garfield_position_charge_prepare_AIinit.C) | `prepared.root`（物理 X/Y 条与总波形、奇偶划分、未见 `source_entry` 标记、逐条 Y GLS 截零重心与 Y 位置统计） |
| 全局总波形 GLS | [global_gls/](global_gls/garfield_position_charge_global_gls_AIinit.C) | `global_gls.root`（X 28 维总波形 GLS 基线） |
| 三条联合 84 维 GLS | [concat_84d_gls/](concat_84d_gls/garfield_position_charge_concat_84d_gls_AIinit.C) | `concat_84d_gls.root`（X 三条 28 点拼接 84 维联合标定） |
| 观测 Y 分箱 GLS | [reco_y_bin_gls/](reco_y_bin_gls/garfield_position_charge_reco_y_bin_gls_AIinit.C) | `reco_y_bin_{5,10}_gls.root`（按观测 Y 重心 `gls_y_pos_mm` 等频分箱标定 X 总波形 GLS） |
| 真值 Y 分箱 Oracle | [truth_y_bin_gls/](truth_y_bin_gls/garfield_position_charge_truth_y_bin_gls_AIinit.C) | `truth_y_bin_{5,10}_gls.root`（按真值 `ye1` 等频分箱标定 X 总波形 GLS） |
| 全局总波形 LCMV | [global_lcmv/](global_lcmv/garfield_position_charge_global_lcmv_AIinit.C) | `global_lcmv.root`（X 28 维总波形同方差 LCMV 基线） |
| 观测 Y 分箱 LCMV | [reco_y_bin_lcmv/](reco_y_bin_lcmv/garfield_position_charge_reco_y_bin_lcmv_AIinit.C) | `reco_y_bin_{5,10}_lcmv.root`（全程 LCMV：Y 全局 LCMV 截零重心分箱 + 各箱 X 总波形 LCMV） |
| 全局总波形 OLS | [global_ols/](global_ols/garfield_position_charge_global_ols_AIinit.C) | `global_ols.root`（X 总波形 OLS 基线，25–675 ns 等权，扣训练残差均值） |
| 观测 Y 分箱 OLS | [reco_y_bin_ols/](reco_y_bin_ols/garfield_position_charge_reco_y_bin_ols_AIinit.C) | `reco_y_bin_{5,10}_ols.root`（全程 OLS：Y 全局 OLS 截零重心分箱 + 各箱 X 总波形 OLS） |
| 全局总波形 NNLS | [global_nnls/](global_nnls/garfield_position_charge_global_nnls_AIinit.C) | `global_nnls.root`（25–675 ns 等权 Lawson–Hanson NNLS） |
| 观测 Y 分箱 NNLS | [reco_y_bin_nnls/](reco_y_bin_nnls/garfield_position_charge_reco_y_bin_nnls_AIinit.C) | `reco_y_bin_{5,10}_nnls.root`（全程 NNLS：Y 全局 NNLS 重心分箱 + 各箱 X 总波形 NNLS） |
| 全局总波形 GLSNNLS | [global_glsnnls/](global_glsnnls/garfield_position_charge_global_glsnnls_AIinit.C) | `global_glsnnls.root`（正方差 Cholesky 白化 + Lawson–Hanson NNLS） |
| 观测 Y 分箱 GLSNNLS | [reco_y_bin_glsnnls/](reco_y_bin_glsnnls/garfield_position_charge_reco_y_bin_glsnnls_AIinit.C) | `reco_y_bin_{5,10}_glsnnls.root`（全程 GLSNNLS：Y 全局 GLSNNLS 重心分箱 + 各箱 X 总波形 GLSNNLS） |
| 统一比较 | [garfield_position_charge_comparison_AIinit.C](garfield_position_charge_comparison_AIinit.C) | `comparison.root`（接收任意多个方法文件按事例号配对汇总） |

## 关键结果（`x050_070/tier0`，未见 `source_entry` 4,430 条）

输入为 `simulation_dlc560/result/sampled/raw/layered/shaped_replay/x050_070/tiers/tier0.root`（物理 X/Y 条 `sigx0–2_conv` 与 `sigy0–2_conv`，X 保持原极性、Y 取反；50 ns 整形，0–675 ns 共 28 点、25 ns 间隔，无额外加噪与邻条筛选；4,979 训练 / 4,989 验证，0 例 Y 位置失败）。

- **逐条 Y 负值截零重心（对照 `ye1`，单位：μm）**：GLS 重心未见 RMSE **58.10**（线性标定 **56.30**），LCMV 重心 **59.29**，OLS 重心 **62.89**。
- **电荷重建对照（单位：电子）**：

| 方法 | 全验证 4,989 RMSE | 未见来源 4,430 RMSE |
|---|---:|---:|
| `global_gls`（X 总波形 GLS 基线） | 29.96 | 29.73 |
| `reco_y_bin_5_gls`（观测 Y 5 箱 GLS） | 12.15 | **11.97** |
| `reco_y_bin_10_gls`（观测 Y 10 箱 GLS） | 7.69 | **7.77** |
| `truth_y_bin_5_gls`（真值 `ye1` 5 箱 GLS） | 13.96 | 13.79 |
| `truth_y_bin_10_gls`（真值 `ye1` 10 箱 GLS） | 10.53 | 10.61 |
| `global_lcmv`（X 总波形 LCMV 基线） | 51.91 | 51.67 |
| `reco_y_bin_5_lcmv`（观测 Y 5 箱 LCMV） | 69.62 | 69.32 |
| `reco_y_bin_10_lcmv`（观测 Y 10 箱 LCMV） | 85.79 | 85.60 |
| `concat_84d_gls`（X 三条 84 维 GLS） | 30.14 | 30.00 |
| `global_ols`（X 总波形 OLS 基线） | 32.72 | 32.80 |
| `reco_y_bin_5_ols`（观测 Y 5 箱 OLS） | 15.73 | 15.67 |
| `reco_y_bin_10_ols`（观测 Y 10 箱 OLS） | 10.35 | 10.45 |
| `global_nnls`（X 总波形 NNLS 基线） | 32.72 | 32.80 |
| `reco_y_bin_5_nnls`（观测 Y 5 箱 NNLS） | 15.73 | 15.67 |
| `reco_y_bin_10_nnls`（观测 Y 10 箱 NNLS） | 10.35 | 10.45 |
| `global_glsnnls`（X 总波形 GLSNNLS 基线） | 29.96 | 29.73 |
| `reco_y_bin_5_glsnnls`（观测 Y 5 箱 GLSNNLS） | 12.15 | 11.97 |
| `reco_y_bin_10_glsnnls`（观测 Y 10 箱 GLSNNLS） | 7.69 | 7.77 |

### 含电子学噪声对照（`waveformScale = 4200.0`，`adcSigma = 5.0` ADC，种子 `20261019 / 20261020`）

每条物理 X/Y 条每个 25 ns 采样点独立叠加零均值高斯白噪声 5.0 ADC（三条求和总波形约 8.66 ADC 噪声）。未见来源 4,430 条验证事例中，逐条 Y GLS 截零重心 RMSE 为 **73.46 μm**（0 例失败），Y LCMV 截零重心 RMSE 为 **82.58 μm**（5 例失败），Y OLS 截零重心 RMSE 为 **72.98 μm**（2 例失败，回退全局 X OLS）。产物保存在 `position_charge/adc_sigma5/`。

| 方法 | 无噪未见 RMSE（电子） | 含噪（5 ADC）未见 RMSE（电子） |
|---|---:|---:|
| `global_gls` | 29.73 | 35.30 |
| `reco_y_bin_5_gls` | 11.97 | **20.64** |
| `reco_y_bin_10_gls` | **7.77** | **17.39** |
| `truth_y_bin_5_gls` | 13.79 | 21.83 |
| `truth_y_bin_10_gls` | 10.61 | 18.81 |
| `global_lcmv` | 51.67 | 40.81 |
| `reco_y_bin_5_lcmv` | 69.32 | 51.19 |
| `reco_y_bin_10_lcmv` | 85.60 | 72.27 |
| `global_ols` | 32.80 | 35.35 |
| `reco_y_bin_5_ols` | 15.67 | 20.69 |
| `reco_y_bin_10_ols` | 10.45 | **16.98** |
| `global_nnls` | 32.80 | 35.34 |
| `reco_y_bin_5_nnls` | 15.67 | 20.68 |
| `reco_y_bin_10_nnls` | 10.45 | **16.97** |
| `global_glsnnls` | 29.73 | 35.29 |
| `reco_y_bin_5_glsnnls` | 11.97 | 20.63 |
| `reco_y_bin_10_glsnnls` | **7.77** | 17.37 |

### 物理发现

1. **按观测 Y 重心分箱对 GLS 带来跨越式精度提升（29.73 → 7.77 电子）**，且观测 Y 重心比 $z=0.10\text{ mm}$ 处的单电子漂移终点 `ye1` 分箱（10.61 电子）更准，因为它直接反映雪崩最终电荷团的 Y 中心。
2. **Y 分箱对同方差 LCMV 反而劣化（51.67 → 69.32 → 85.60 电子）**：虽然 LCMV 算出的 Y 重心与 GLS 几乎同样准确（59.29 vs 58.10 μm），但分箱越细时箱内真实残差协方差 $V_{\text{res}}$ 越小、训练样本越少，观测协方差 $V_{\text{obs}} = \mathrm{Var}(n_e) A A^\top + V_{\text{res}}$ 被巨大秩-1 信号项主导，样本协方差失配与信号自消除效应急剧放大。
3. **OLS 同样随 Y 分箱稳定改善（32.80 → 15.67 → 10.45 电子）**：无噪时比 GLS 差约 1/3（10.45 vs 7.77），说明残差协方差加权在无噪下有实际收益；加 5 ADC 噪声后 OLS 与 GLS 基本持平（10 箱 16.98 vs 17.39 电子），因为白噪声主导时最优权重趋近等权。

## 复算与验证

正式产物保存在 [position_charge 结果目录](../../../../../../../result/microtpc/charge/singleelectron/sampled/layered/x050_070/tier0/dlc560/tau50ns/dt25ns/position_charge)（`prepared.root`、18 个单方法文件及 `comparison.root`，含噪组在 `adc_sigma5/` 下有 17 个单方法文件，全部通过 `solve_status=success` 检查与 4,989 条配对校验）。

```bash
macros=analysis/sim/macro/microtpc/charge/singleelectron/data/position_charge
raw=simulation_dlc560/result/sampled/raw/layered/shaped_replay/x050_070/tiers/tier0.root
work=$(mktemp -d /tmp/singleelectron-pos-charge-XXXXXX)
root -l -b -q "$macros/garfield_position_charge_prepare_AIinit.C(\"$raw\",\"$work/prepared.root\")"
root -l -b -q "$macros/global_gls/garfield_position_charge_global_gls_AIinit.C(\"$work/prepared.root\",\"$work/global_gls.root\",0)"
root -l -b -q "$macros/reco_y_bin_gls/garfield_position_charge_reco_y_bin_gls_AIinit.C(\"$work/prepared.root\",\"$work/reco_y_bin_10_gls.root\",10,0)"
root -l -b -q "$macros/global_lcmv/garfield_position_charge_global_lcmv_AIinit.C(\"$work/prepared.root\",\"$work/global_lcmv.root\",0)"
root -l -b -q "$macros/reco_y_bin_lcmv/garfield_position_charge_reco_y_bin_lcmv_AIinit.C(\"$work/prepared.root\",\"$work/reco_y_bin_10_lcmv.root\",10,0)"
root -l -b -q "$macros/garfield_position_charge_comparison_AIinit.C({\"$work/global_gls.root\",\"$work/reco_y_bin_10_gls.root\",\"$work/global_lcmv.root\",\"$work/reco_y_bin_10_lcmv.root\"},\"$work/comparison.root\")"
```
