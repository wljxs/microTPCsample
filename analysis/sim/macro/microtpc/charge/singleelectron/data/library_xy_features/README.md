# 雪崩库 $(x_0, y_0)$ 100 档信号特征与 GLS 拓展分析

分析 DLC560 10×10 雪崩库（[samplelibrary_avalanche_y10.root](../../../../../../../simulation_dlc560/sample_library/samplelibrary_avalanche_y10.root)）中连续初始位置 $(x_0, y_0)$ 与原始三种读出模式（`X_center`、`X_between`、`Y_center`）的幅值、比值（条共享/不对称/跨模式比）、波形形状及单位电子模板 SVD 结构的关系，筛选最适合与 GLS / GLSNNLS 拓展配合的纯观测特征。

## 入口与产物

| 阶段 | 代码 | 输出（默认位于 `result/.../library/10x10/dlc560/tau50ns/dt25ns/xy_features/`） |
|---|---|---|
| 准备特征 | [garfield_library_xy_features_prepare_AIinit.C](garfield_library_xy_features_prepare_AIinit.C) | `prepared_features.root`（84,504 条正 `ne` 事例的连续坐标、三模式 28 点总波形与特征） |
| 100 档扫描与排序 | [garfield_library_xy_features_scan_AIinit.C](garfield_library_xy_features_scan_AIinit.C) | `xy_100bin_summary.root`（`scan_x`/`scan_y` 各 100 档、模板 SVD、`grid_2d`/`anova_2d`、`gls_feature_ranking`） |
| 绘图 | [garfield_library_xy_features_plot_AIinit.C](../../plot/library_xy_features/garfield_library_xy_features_plot_AIinit.C) | `xy_100bin_plots.root`（幅值、比值、形状、SVD 系数及 10×10 二维总画布） |

## 统一口径

- **输入与筛选**：读取全部 100 个 `region_ix_iy`，保留全部正增益事例（`ne > 0`，共 84,504 条；按 `source_entry` 奇偶划分 42,263 训练 / 42,241 验证），不加邻条筛选、不加额外 ADC 噪声。
- **波形与极性**：采用 50 ns `_shaped` 波形按 25 ns 降采样取 0–675 ns 共 28 点（积分与形状/SVD 使用 25–675 ns 的 27 点）；X 保持原极性，Y 取反。
- **分档**：$x_0 \in [0.56, 0.64]\text{ mm}$ 等宽 100 档（$0.8\ \mu\text{m}$/档）、$y_0 \in [0.40, 0.80]\text{ mm}$ 等宽 100 档（$4\ \mu\text{m}$/档），另附 10×10 二维网格做 X/Y/交互方差分解。
- **真值用途**：`x0`、`y0` 仅用于 100 档结构扫描与 Oracle 上界对照；候选观测量的 10 档分箱边界、SVD 投影基与 GLS 模型均只用训练集标定，验证集仅用于评分。

## 核心数值结果（84,504 全库 / 42,241 独立验证）

### 1. 二维 10×10 幅值方差分解（ANOVA）

| 模式 | `amp_rel` 总 SD | X 边际占比 | Y 边际占比 | X×Y 交互占比 |
|---|---:|---:|---:|---:|
| `X_center` | 6.865% | 0.01% | **99.97%** | 0.02% |
| `X_between` | 7.048% | 0.02% | **99.95%** | 0.03% |
| `Y_center` | 6.819% | 0.01% | **99.98%** | 0.02% |

### 2. 100 档扫描幅度、形状与模板 SVD

| 扫描轴 | 模式 | 相对幅值范围 | 最大纯形状差 | 幅度占比 / 正交形状占比 | 总模板 SVD K1/K2/K3 | 纯形状 SVD K1/K2/K3 |
|---|---|---:|---:|---:|---:|---:|
| $x_0$（0.56–0.64 mm） | `X_center` | $-0.65\%$ ~ $+0.60\%$ | 0.29% | 88.71% / 11.29% | 89.73% / 99.06% / 99.88% | 92.72% / 99.20% / 99.84% |
| $x_0$（0.56–0.64 mm） | `X_between` | $-0.67\%$ ~ $+0.70\%$ | 0.25% | 90.11% / 9.89% | 91.47% / 98.90% / 99.83% | 86.97% / 98.45% / 99.62% |
| $x_0$（0.56–0.64 mm） | `Y_center` | $-0.66\%$ ~ $+0.60\%$ | 0.30% | 87.89% / 12.11% | 88.86% / 99.07% / 99.88% | 93.52% / 99.30% / 99.87% |
| $y_0$（0.40–0.80 mm） | `X_center` | **$-12.35\%$ ~ $+7.22\%$** | 0.88% | **99.80% / 0.20%** | **99.94% / 99.99% / 100.00%** | 95.56% / 99.40% / 99.83% |
| $y_0$（0.40–0.80 mm） | `X_between` | **$-12.77\%$ ~ $+7.51\%$** | 0.84% | **99.86% / 0.14%** | **99.94% / 99.99% / 100.00%** | 91.51% / 98.00% / 99.51% |
| $y_0$（0.40–0.80 mm） | `Y_center` | **$-12.25\%$ ~ $+7.17\%$** | 0.89% | **99.79% / 0.21%** | **99.94% / 99.99% / 100.00%** | 95.97% / 99.56% / 99.87% |

### 3. GLS 拓展候选观测量独立验证（42,241 验证事例，10 等频档，RMSE 单位：电子）

| 观测量 | $\|r(y_0)\|$ | $\|r(\|y_0-0.60\|)\|$ | $\mathrm{SNR}_y$ | `X_center` RMSE | `X_between` RMSE | `Y_center` RMSE |
|---|---:|---:|---:|---:|---:|---:|
| `global_baseline`（全局基线） | 0.000 | 0.000 | 0.000 | 23.94 | 30.01 | 22.68 |
| `oracle_truth_x0`（真值 $x_0$） | 0.002 | 0.001 | 0.049 | 23.95 | 30.03 | 22.69 |
| `oracle_truth_y0`（真值 $y_0$） | 1.000 | 0.004 | 100.5 | 8.46 | 10.01 | 8.04 |
| `oracle_truth_abs_dy`（真值 $\|y_0-0.60\|$） | 0.004 | 1.000 | 50.2 | 7.72 | 9.09 | 7.34 |
| **`Y_center_sharing_p`**（峰值共享 $1-P_{\max}/\sum P^+$） | 0.005 | 0.868 | 3.105 | **4.14** | **4.55** | **3.99** |
| **`Y_center_sharing_i`**（积分共享 $1-I_{\max}/\sum I^+$） | 0.005 | 0.870 | 3.124 | **4.15** | **4.56** | **4.00** |
| **`Y_center_abs_asym_i`**（$\|I_R^+-I_L^+\|/\sum I^+$） | 0.004 | 0.858 | 2.952 | **4.17** | **4.58** | **4.02** |
| **`Y_center_nbr_over_c`**（$(I_L+I_R)/I_C$） | 0.002 | 0.755 | 2.039 | **4.19** | **4.60** | **4.03** |
| `Y_center_asym_i`（带符号左右不对称） | 0.879 | 0.004 | 3.884 | 5.98 | 6.84 | 5.73 |
| `cross_Y_over_X_p`（跨模式 $P_Y/P_X$） | 0.001 | 0.360 | 0.438 | 17.05 | 18.57 | 16.56 |
| `X_center_svd_proj1`（单波形 SVD 投影比） | 0.010 | 0.235 | 0.368 | 21.11 | 20.85 | 19.24 |

### 4. 面向 GLS 拓展的关键发现

1. **幅值调制几乎完全由 $y$ 决定且为标量缩放**：10×10 二维方差分解显示 Y 占比 **99.95%–99.98%**；沿 $y_0$ 100 档扫描中，**99.80%** 的模板变化是纯幅度缩放 $\alpha(y)a_0$，正交纯形状变化仅占 **0.20%**（K=1 SVD 即可解释 **99.94%**，K=2 达 **99.99%**）。因此单靠单总波形自身形状（`p_over_i`、`t_mean`、`svd_proj1`）存在与电荷 $Q$ 的共线性瓶颈（最优仅降至 21.11 电子）。
2. **折叠对称性的 Y 共享观测量直接超越初始真值 $y_0$ 上界**：`Y_center_sharing_p` / `Y_center_sharing_i` / `|asym_i|` 直接反映**雪崩横向扩散后的最终电荷团 Y 中心**，且天然把 $y_0 = 0.60\text{ mm}$ 两侧对称性折叠为一维单调量，10 档 GLS RMSE 降至 **4.14 / 4.55 / 3.99 电子**（不到真值 $y_0$ 上界 8.46 电子的一半，也优于 10×10 分格全局对照 8.86 电子）。
3. **最适合配合 GLS 拓展的实现方向**：
   - **平滑一维参数化模板 GLS**：用共享量 $s_Y$（`sharing_i` 或 `sharing_p`）标定平滑一维曲线 $a(s_Y) = \alpha(s_Y) a_0 + c_1(s_Y) u_1$，替代离散分档，无边界跳变且极易外推到五层径迹（每层或整条径迹由连续 $s_Y$ 查表/插值得到 $A(s_Y)$ 再做 GLS/GLSNNLS）。
   - **无 Y 逐条时的次优方案**：跨模式总峰比 `P_Y / P_X` 可将 RMSE 从 23.94 降至 17.05 电子；仅有单波形时 `svd_proj1` 是最优纯形状量（21.11 电子）。

## 复算命令

```bash
macros=analysis/sim/macro/microtpc/charge/singleelectron
out=result/sim/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/xy_features
root -l -b -q "$macros/data/library_xy_features/garfield_library_xy_features_prepare_AIinit.C(\"simulation_dlc560/sample_library/samplelibrary_avalanche_y10.root\",\"$out/prepared_features.root\",0)"
root -l -b -q "$macros/data/library_xy_features/garfield_library_xy_features_scan_AIinit.C(\"$out/prepared_features.root\",\"$out/xy_100bin_summary.root\",100,10)"
root -l -b -q "$macros/plot/library_xy_features/garfield_library_xy_features_plot_AIinit.C(\"$out/xy_100bin_summary.root\",\"$out/xy_100bin_plots.root\")"
```

---

## 逐条（8 路单条）信号与 $(x_0, y_0)$ 关系

在同目录下新增逐条分析链，保留全部 8 路单条 28 点波形与特征（`X_cen_L/C/R`、`X_bet_L/R`、`Y_cen_L/C/R`）：
- 准备：[garfield_library_strip_xy_prepare_AIinit.C](garfield_library_strip_xy_prepare_AIinit.C) → `prepared_strip_features.root`
- 100 档扫描与多条 GLS 对照：[garfield_library_strip_xy_scan_AIinit.C](garfield_library_strip_xy_scan_AIinit.C) → `strip_xy_100bin_summary.root`
- 绘图：[garfield_library_strip_xy_plot_AIinit.C](../../plot/library_xy_features/garfield_library_strip_xy_plot_AIinit.C) → `strip_xy_100bin_plots.root`

### 1. 8 路单条 10×10 二维方差分解与 100 档特征范围

| 条通道 | 积分 2D 方差（X / Y / XY） | 沿 $x_0$ 份额 `fracI` | 沿 $y_0$ 份额 `fracI` | 与中心条形状余弦（沿 $y_0$） | 正交形状占比（$x_0$ / $y_0$） |
|---|---:|---:|---:|---:|---:|
| `X_cen_L` | 31.6% / 60.8% / 7.7% | 4.45%–5.11% | 4.58%–5.27% | 0.923–0.939 | 14.7% / 12.9% |
| `X_cen_C` | 0.1% / **99.8%** / 0.1% | 89.8%–90.9% | 89.5%–90.9% | 1.000 | 15.2% / 0.1% |
| `X_cen_R` | 35.1% / 57.6% / 7.2% | 4.46%–5.14% | 4.51%–5.27% | 0.922–0.939 | 15.1% / 13.2% |
| `X_bet_L` | **92.6%** / 6.5% / 1.0% | **32.3%–69.1%** | 46.8%–53.6% | 0.9995–1.000 | **18.5%** / 3.0% |
| `X_bet_R` | **92.7%** / 6.4% / 1.0% | **31.0%–67.7%** | 46.4%–53.2% | 0.9993–1.000 | **18.6%** / 2.4% |
| `Y_cen_L` | 0.0% / **100.0%** / 0.0% | 5.26%–7.65% | **$-0.09\%$ ~ 48.4%** | **$-0.944$ ~ $+0.9999$** | 0.11% / 0.06% |
| `Y_cen_C` | 0.0% / **100.0%** / 0.0% | 86.4%–88.5% | **51.3%–99.9%** | 0.9999–1.000 | 1.43% / 0.03% |
| `Y_cen_R` | 0.0% / **100.0%** / 0.0% | 5.38%–7.58% | **$-0.10\%$ ~ 48.2%** | **$-0.937$ ~ $+0.9999$** | 0.11% / 0.05% |

### 2. 单条 vs 总波形 vs 多条联合（56D/84D）GLS 独立验证（42,241 事例，RMSE 单位：电子）

| 架构 | `X_center` | `X_between` | `Y_center` | 说明 |
|---|---:|---:|---:|---|
| `total_28d_global_gls` | 23.94 | 30.01 | 22.68 | 先求和再 28D GLS |
| `center_strip_28d_global_gls` | 31.65 | 34.98 | 95.64 | 仅中心条 28D GLS |
| **`multistrip_concat_global_gls`** | **9.69** | 28.65 | **6.26** | **零分箱多条联合 84D/56D GLS** |
| `total_28d_yshar10_gls` | 4.14 | 4.55 | 3.99 | 总波形 + Y 共享 10 档 |
| **`multistrip_concat_yshar10_gls`** | **3.20** | **4.49** | **2.52** | **多条联合 84D/56D + Y 共享 10 档** |

注：`xy_6strip_168d`（X/Y 六条拼接 168D）在无额外噪声条件下因 6 个 `t=0` 零方差通道及跨方向近共线性未通过 `WhitenWithExactConstraints` 零空间校验（标记 `nan`），未纳入有效方法。
