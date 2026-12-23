# 雪崩库多条联合线性展开 GLS 与 Profile GLS 位置/电荷重建对比

基于 [prepared_strip_features.root](../../../../../../../result/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/xy_features/prepared_strip_features.root)（42,263 训练 / 42,241 独立验证，8 路单条 25–675 ns 共 27 有效采样点），按独立方法子目录 + 统一比较结构，在**无噪**与**含 5 ADC 噪声（`waveformScale=4200.0`, `adcSigma=5.0`, `seed=20261209`）**两种条件下，同批对比五种位置与电荷联合重建方法：

| 方法 | 入口 | 说明 |
|---|---|---|
| 共用工具 | [LibraryPosGlsUtils_AIinit.h](LibraryPosGlsUtils_AIinit.h) | 读取单条波形、可选确定性加噪、特征分解白化 `BuildSymWhitener` 与统一事件输出 |
| `centroid_eta` | [centroid/](centroid/garfield_lib_pos_centroid_AIinit.C) | 截零积分重心 + 训练集无真值 $\eta$ 拉直定位，配合全局 28D 总波形 GLS 电荷 |
| `profile_ols` | [profile_ols/](profile_ols/garfield_lib_pos_profile_ols_AIinit.C) | 40 档多条拼接模板等权 Profile OLS（$Q\ge 0$）+ 3 点抛物线亚档插值 |
| `profile_gls` | [profile_gls/](profile_gls/garfield_lib_pos_profile_gls_AIinit.C) | 40 档多条拼接模板 + 档内残差协方差 `V_within` 白化 Profile GLS + 抛物线亚档插值 |
| `linear_expand_1shot_gls` | [linear_expand_gls/](linear_expand_gls/garfield_lib_pos_linear_expand_gls_AIinit.C)（`nRefineSteps=0`） | 一步线性联合展开 $y \approx Q a_0 + (Q\Delta\theta) a_1$（无搜索、无迭代） |
| `linear_expand_gn2_gls` | [linear_expand_gls/](linear_expand_gls/garfield_lib_pos_linear_expand_gls_AIinit.C)（`nRefineSteps=2`） | 一步展开初值 + 2 步局部 40 档模板/导数 Gauss–Newton 联合 GLS 精化 |
| 统一比较 | [garfield_lib_pos_gls_comparison_AIinit.C](garfield_lib_pos_gls_comparison_AIinit.C) | 按 `(source_entry, mode)` 共同成功事例配对输出位置（μm）与电荷（e）统计 |

## 全量验证结果（42,241 独立验证事例，配对共同成功 ≥ 42,115 例）

### 1. 无噪（`adcSigma = 0`）

| 模式（目标轴） | `centroid_eta` | `profile_ols` | `profile_gls` | `linear_expand_1shot_gls` | `linear_expand_gn2_gls` |
|---|---:|---:|---:|---:|---:|
| `X_center` ($x_0$，位置 / 电荷) | 28.20 μm / 23.97 e | 31.36 μm / 37.17 e | **14.45 μm / 9.62 e** | **16.44 μm / 9.47 e** | 16.55 μm / 9.61 e |
| `X_between` ($x_0$，位置 / 电荷) | 27.60 μm / 30.02 e | 33.78 μm / 65.27 e | **26.28 μm / 28.74 e** | 28.69 μm / **28.59 e** | 28.74 μm / **28.59 e** |
| `Y_center` ($y_0$，位置 / 电荷) | **14.31 μm** / 22.68 e | 17.38 μm / 6.23 e | 17.76 μm / **4.22 e** | 19.60 μm / 6.28 e | 18.53 μm / **4.22 e** |

### 2. 含 5 ADC 噪声（`waveformScale = 4200.0`，`adcSigma = 5.0` ADC）

| 模式（目标轴） | `centroid_eta` | `profile_ols` | `profile_gls` | `linear_expand_1shot_gls` | `linear_expand_gn2_gls` |
|---|---:|---:|---:|---:|---:|
| `X_center` ($x_0$，位置 / 电荷) | **32.18 μm** / 36.14 e | 32.95 μm / 38.48 e | 32.58 μm / **35.76 e** | 44.50 μm / 35.78 e | 41.74 μm / **35.73 e** |
| `X_between` ($x_0$，位置 / 电荷) | **27.70 μm** / 36.86 e | 34.08 μm / 66.35 e | 30.44 μm / 36.92 e | 34.49 μm / **36.84 e** | 34.09 μm / 36.95 e |
| `Y_center` ($y_0$，位置 / 电荷) | 73.04 μm / 35.85 e | **64.97 μm / 14.30 e** | **67.03 μm / 16.07 e** | 68.39 μm / 19.13 e | 75.91 μm / 16.39 e |

## 核心结论

1. **无噪下 Profile GLS 与线性联合展开在 `X_center` 上位置分辨翻倍**：`profile_gls` 将 `X_center` 位置 RMSE 从 `28.20 μm` 压至 **`14.45 μm`**、电荷从 `23.97 e` 压至 **`9.62 e`**；一步线性联合展开 `linear_expand_1shot_gls` 无需搜索即可达到 **`16.44 μm / 9.47 e`**。
2. **含 5 ADC 噪声下，Profile 模板匹配（匹配滤波效应）在全条距 `Y_center` 上全面优于重心法**：`profile_ols`（**`64.97 μm / 14.30 e`**）和 `profile_gls`（**`67.03 μm / 16.07 e`**）在位置上比 `centroid_eta`（`73.04 μm`）改善 6–8 μm，在电荷上比全局 GLS（`35.85 e`）改善超过 2.2 倍。
3. **低信噪比下线性联合展开的局限**：单电子在 `X_center` 邻条信号仅占 ~5%，加 5 ADC 噪声后比值 $\widehat{Q\Delta\theta}/\hat{Q}$ 易受小 $\hat{Q}$ 放大（44.50 μm），而 Profile 方法受模板边界天然约束更稳健（32.58 μm）；不过在多电子/径迹（总电荷高一个量级）条件下，信噪比高得多，线性联合展开和 Profile GLS 都会更接近无噪上限。

产物保存在 `result/sim/microtpc/charge/singleelectron/library/10x10/dlc560/tau50ns/dt25ns/xy_pos_gls/{noiseless,adc_sigma5}/`。

---

## 补充 LCMV 对照（7 方法共同成功事例配对）

新增两个以训练集**观测波形协方差 `V_obs = Cov(y)`**（协方差不依赖真值 `ne`）替代残差协方差的独立方法：
- `profile_lcmv`：[profile_lcmv/garfield_lib_pos_profile_lcmv_AIinit.C](profile_lcmv/garfield_lib_pos_profile_lcmv_AIinit.C)
- `linear_expand_1shot_lcmv`：[linear_expand_lcmv/garfield_lib_pos_linear_expand_lcmv_AIinit.C](linear_expand_lcmv/garfield_lib_pos_linear_expand_lcmv_AIinit.C)

7 方法配对结果保存于 `xy_pos_gls/{noiseless,adc_sigma5}/comparison_with_lcmv.root`。

### 1. 无噪（配对共同成功：X_cen 42,034 / X_bet 42,227 / Y_cen 42,237）

| 方法 | `X_center` (Pos / Q) | `X_between` (Pos / Q) | `Y_center` (Pos / Q) |
|---|---:|---:|---:|
| `profile_gls` | **14.41 μm / 9.16 e** | 26.28 μm / 28.74 e | 17.66 μm / **4.22 e** |
| `profile_lcmv` | 22.58 μm / 215.08 e | **26.24 μm** / 103.15 e | 29.95 μm / 96.54 e |
| `linear_expand_1shot_gls` | 16.42 μm / **9.13 e** | 28.69 μm / **28.59 e** | 19.48 μm / 6.28 e |
| `linear_expand_1shot_lcmv` | 23.26 μm / 225.16 e | 28.51 μm / 43.06 e | 24.04 μm / 37.76 e |

### 2. 含 5 ADC 噪声（配对共同成功：X_cen 42,037 / X_bet 42,104 / Y_cen 42,015）

| 方法 | `X_center` (Pos / Q) | `X_between` (Pos / Q) | `Y_center` (Pos / Q) |
|---|---:|---:|---:|
| `centroid_eta` | **32.17 μm** / 36.18 e | **27.68 μm** / 36.89 e | 72.62 μm / 35.88 e |
| `profile_ols` | 32.94 μm / 38.54 e | 34.07 μm / 66.39 e | **64.57 μm / 14.31 e** |
| `profile_gls` | 32.58 μm / 35.80 e | 30.44 μm / 36.94 e | 66.63 μm / 16.07 e |
| `profile_lcmv` | 32.67 μm / 105.65 e | 30.05 μm / 102.11 e | 89.67 μm / 85.61 e |
| `linear_expand_1shot_gls` | 44.50 μm / 35.82 e | 34.48 μm / **36.86 e** | 67.74 μm / 19.13 e |
| `linear_expand_1shot_lcmv` | 44.50 μm / 40.54 e | 34.45 μm / 38.63 e | 67.76 μm / 24.35 e |

### LCMV 关键结论
- **信号自消除效应明显**：无噪下 `V_obs` 被秩-1 信号方差项 $\mathrm{Var}(n_e) a a^\top$ 主导，`profile_lcmv` 和 `linear_expand_1shot_lcmv` 的电荷 RMSE 均急剧恶化（最高 215–225 e）；且 `profile_lcmv` 即使在 5 ADC 噪声下仍存在 `+61` ~ `+93 e` 的系统正偏（RMSE 85–106 e）。
- **含 5 ADC 噪声下 `linear_expand_1shot_lcmv` 位置分辨与 GLS 完全持平**：5 ADC 白噪声对 `V_obs` 起到天然正则化作用，两约束线性展开 LCMV 在三模式上的位置 RMSE（`44.50 / 34.45 / 67.76 μm`）与对应 GLS（`44.50 / 34.48 / 67.74 μm`）几乎逐值一致，电荷 RMSE 也仅高 2–5 e（`40.54 / 38.63 / 24.35 e` vs `35.82 / 36.86 / 19.13 e`）。

---

## 补充异方差 Profile GLS 对照（分位置档 $V(b)$ 与位置+电荷联合 $V(b,Q) = \sigma_{\text{ADC}}^2 I + Q^2 V_2(b)$）

独立入口：[profile_het_gls/garfield_lib_pos_profile_het_gls_AIinit.C](profile_het_gls/garfield_lib_pos_profile_het_gls_AIinit.C)（20 个位置档，每档约 2,113 个训练事例，采用精确高斯负对数似然 $\ln|V| + (y - Q a)^\top V^{-1}(y - Q a)$ 与特征基免求逆加权），配对结果保存于 `xy_pos_gls/{noiseless,adc_sigma5}/comparison_with_het.root`。

### 1. 无噪（`adcSigma = 0`）

| 方法 | `X_center` (Pos / Q) | `X_between` (Pos / Q) | `Y_center` (Pos / Q) |
|---|---:|---:|---:|
| `profile_gls`（全局档内协方差） | **14.45 μm** / 9.62 e | **26.28 μm** / 28.74 e | 17.76 μm / 4.22 e |
| **`profile_het_pos_gls`**（分位置档 $V(b)$） | 17.64 μm / **8.45 e** | 29.95 μm / **28.34 e** | **16.84 μm / 2.18 e** |

### 2. 含 5 ADC 噪声（`waveformScale = 4200.0`, `adcSigma = 5.0` ADC）

| 方法 | `X_center` (Pos / Q) | `X_between` (Pos / Q) | `Y_center` (Pos / Q) |
|---|---:|---:|---:|
| `centroid_eta` | **32.17 μm** / 36.18 e | **27.68 μm** / 36.89 e | 72.62 μm / 35.88 e |
| `profile_ols` | 32.94 μm / 38.54 e | 34.07 μm / 66.39 e | 64.57 μm / 14.31 e |
| `profile_gls`（同方差） | 32.58 μm / **35.80 e** | 30.44 μm / 36.94 e | 66.63 μm / 16.07 e |
| `profile_het_pos_gls`（仅位置异方差 $V(b)$） | 32.27 μm / 36.24 e | 29.49 μm / **36.86 e** | 66.21 μm / 14.51 e |
| **`profile_het_posq_gls`**（**位置+电荷异方差 $V(b,Q)$**） | 32.36 μm / 36.06 e | 30.95 μm / 37.16 e | **61.84 μm / 13.73 e** |

### 核心结论
1. **无噪下分位置异方差将 `Y_center` 电荷误差直接减半**：`4.22 → 2.18 e`（相对全局 GLS `22.68 e` 压低超过 10 倍），`X_center` 电荷也由 `9.62 → 8.45 e`；三模式电荷 RMSE 均为所有方法最低。
2. **含 5 ADC 噪声下，位置+电荷联合异方差 `profile_het_posq_gls` 在全条距 `Y_center` 上全面夺冠**：位置 RMSE 降至 **`61.84 μm`**（优于 `centroid_eta` 72.62 μm 超过 **10 μm**，优于同方差 `profile_gls` 66.63 μm **4.8 μm**，也优于 `profile_ols` 64.57 μm **2.7 μm**），同时电荷 RMSE 降至 **`13.73 e`**（所有方法最低，且偏差几乎为零 `+0.08 e`）。
3. **物理原因**：$V(b, Q) = \sigma_{\text{ADC}}^2 I + Q^2 V_2(b)$ 对小电荷事例自动退化为等权匹配滤波（抑制白噪声），对大电荷事例自动切入物理跨条协方差白化（抑制形状/位置残差），同时用精确 $+\ln\det V(b, Q)$ 消除了不同位置档方差悬殊带来的选档偏置。
