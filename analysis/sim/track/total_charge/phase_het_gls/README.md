# track1 直入射分相位与电荷异方差 GLS / GLSNNLS 研究

在 [observed_y_phase](../observed_y_phase/README.md) 的无真值观测 Y 相位选档（`eta_bin`）基础上，新建独立研究目录检验：
1. 用 5,000 个训练事例按观测 `eta_bin` 分 10 档标定**分相位残差协方差 $V_{\text{phase}}(g)$** 与残差均值 $b_{\text{phase}}(g)$，替代被全局 Y 相位方差污染的 `Vwave_global`；
2. 进一步引入**逐事例电荷异方差 $V(g, Q_{\text{tot}}) = \sigma_{\text{ADC}}^2 I + Q_{\text{tot}}^2 V_2(g)$**（$\sigma_{\text{ADC}} = 5$ ADC，利用 $V_2(g)$ 预特征分解免求逆白化）；
3. 检验在 `eta_bin ± 1` 邻域内用 X+Y 总波形联合 Profile 似然精化选档（`profile_het_refine1_glsnnls`）。

## 入口与产物

| 阶段 / 方法 | 入口 | 说明 |
|---|---|---|
| 共用工具 | [PhaseHetGlsUtils_AIinit.h](PhaseHetGlsUtils_AIinit.h) | 读取 `prepared.root`、Cholesky 与特征基异方差 5 层 GLSNNLS 求解与输出 |
| 共用准备 | [garfield_track1_phase_het_prepare_AIinit.C](garfield_track1_phase_het_prepare_AIinit.C) | 复用 `data/total`、`data/strip/gls_signed` 与 10 档模板；按观测 `eta_bin` 标定 $V_{\text{phase}}(g)$、$b_{\text{phase}}(g)$、$V_2(g)$（单条零邻条打平导致空档时自动合并相邻档以保证 28×28 满秩） |
| 基线复现 | [eta_global_glsnnls/](eta_global_glsnnls/garfield_track1_eta_global_glsnnls_AIinit.C) | 复现 `observed_y_phase/eta_y_glsnnls`（`212.45 / 179.54 e`） |
| 分相位协方差 GLS | [eta_phase_cov_gls/](eta_phase_cov_gls/garfield_track1_eta_phase_cov_gls_AIinit.C) | `eta_bin` + $V_{\text{phase}}(g)$ 带符号 GLS（可选扣 $b_{\text{phase}}(g)$） |
| 分相位协方差 GLSNNLS | [eta_phase_cov_glsnnls/](eta_phase_cov_glsnnls/garfield_track1_eta_phase_cov_glsnnls_AIinit.C) | `eta_bin` + $V_{\text{phase}}(g)$ 非负 GLSNNLS（可选扣 $b_{\text{phase}}(g)$） |
| 分相位 + 电荷异方差 GLSNNLS | [eta_het_posq_glsnnls/](eta_het_posq_glsnnls/garfield_track1_eta_het_posq_glsnnls_AIinit.C) | `eta_bin` + 逐事例 $V(g, Q_{\text{tot}}) = 25 I + Q_{\text{tot}}^2 V_2(g)$ 非负 GLSNNLS |
| 总波形 Profile 精化对照 | [profile_het_glsnnls/](profile_het_glsnnls/garfield_track1_profile_het_glsnnls_AIinit.C) | 在 `eta_bin ± 1` 内最小化 X+Y 联合高斯负对数似然选档 |
| 统一比较 | [garfield_track1_phase_het_comparison_AIinit.C](garfield_track1_phase_het_comparison_AIinit.C) | 5,000 验证事例逐事例配对输出总电荷与 L0–L4 分层 RMSE |

正式产物目录：`result/sim/microtpc/charge/track1/study/phase_het_gls/normal/tau50ns/dt25ns/`（含 `prepared.root`、8 份单方法文件与 `comparison.root`）。

## 5,000 验证事例配对结果（直入射，ADC σ = 5，RMSE 单位：雪崩电子）

### X 方向

| 方法 | 总电荷 RMSE | L0 | L1 | L2 | L3 | L4 |
|---|---:|---:|---:|---:|---:|---:|
| `eta_global_glsnnls`（原基线复现） | 212.45 | **481.83** | **867.41** | **938.90** | **838.25** | **466.59** |
| `eta_phase_cov_gls` | 178.01 | 521.23 | 974.74 | 1058.89 | 931.50 | 501.45 |
| `eta_phase_cov_bias_gls` | 169.51 | 519.87 | 963.62 | 1047.96 | 921.03 | 496.35 |
| `eta_phase_cov_glsnnls` | 177.92 | 492.24 | 886.34 | 954.24 | 852.00 | 477.01 |
| `eta_phase_cov_bias_glsnnls` | 169.49 | 494.18 | 883.37 | 947.22 | 846.54 | 474.45 |
| `eta_het_posq_glsnnls` | 176.10 | 490.68 | 884.33 | 950.26 | 849.41 | 475.72 |
| **`eta_het_posq_bias_glsnnls`** | **168.04** | 492.68 | 881.21 | 943.55 | 844.00 | 473.36 |
| `profile_het_refine1_glsnnls` | 314.30 | 492.30 | 878.13 | 949.37 | 854.01 | 475.72 |

### Y 方向

| 方法 | 总电荷 RMSE | L0 | L1 | L2 | L3 | L4 |
|---|---:|---:|---:|---:|---:|---:|
| `eta_global_glsnnls`（原基线复现） | 179.54 | **480.47** | **864.31** | **940.27** | **836.35** | **462.84** |
| `eta_phase_cov_gls` | 147.70 | 514.08 | 961.84 | 1055.17 | 929.09 | 499.76 |
| `eta_phase_cov_bias_gls` | 140.03 | 511.67 | 948.86 | 1042.61 | 917.27 | 493.23 |
| `eta_phase_cov_glsnnls` | 147.69 | 485.65 | 875.29 | 952.49 | 848.21 | 473.24 |
| `eta_phase_cov_bias_glsnnls` | 140.03 | 487.13 | 871.87 | 945.73 | 842.57 | 469.58 |
| `eta_het_posq_glsnnls` | 147.41 | 485.68 | 876.16 | 953.16 | 848.87 | 472.69 |
| **`eta_het_posq_bias_glsnnls`** | **139.89** | 487.24 | 872.72 | 946.74 | 843.55 | 469.26 |
| `profile_het_refine1_glsnnls` | 300.86 | 493.08 | 875.79 | 949.07 | 848.15 | 469.89 |

## 核心结论

1. **基线逐值复现**：`eta_global_glsnnls` 得到 `212.45 / 179.54 e`（X L0 `481.83`、X L2 `938.90`），与 `observed_y_phase/eta_y_glsnnls` 完全一致。
2. **分相位协方差 + 电荷异方差把总电荷 RMSE 再压低超过 20%**：
   - 仅将 `Vwave_global` 换成分相位 $V_{\text{phase}}(g)$，总电荷 RMSE 就从 `212.45 / 179.54 e` 骤降至 **`177.92 / 147.69 e`**（首次大幅突破原固定协方差下的真值 Y 上界 `212.34 / 178.27 e`）；
   - 叠加分相位均值扣除 $b_{\text{phase}}(g)$ 与逐事例电荷异方差 $V(g, Q_{\text{tot}}) = 25 I + Q_{\text{tot}}^2 V_2(g)$ 后，`eta_het_posq_bias_glsnnls` 达到 **`168.04 / 139.89 e`**（相对原 `eta_y_glsnnls` 净降 **44.4 / 39.7 e**，相对固定模板基线 `507.06 / 503.00 e` 降低超过 **3 倍**），同时保留了 GLSNNLS 相对带符号 GLS 在单层上的 ~104 e 优势（X L2 `943.55` vs `1047.96 e`）。
3. **总波形 Profile 选档反而不如 Y 逐条 $\eta$ 重心**：`profile_het_refine1_glsnnls` 将 `exactBin` 从 51.7% 拉低到 22.1%、总电荷升至 `314.30 / 300.86 e`，与雪崩库 100 档 SVD 结论一致——总波形随 Y 的变化 99.8% 是与总电荷共线的纯幅度缩放，因此 Y 相位必须由 Y 逐条空间共享信息（`eta_bin`）确定，不能用总波形似然反推。

---

## 3 条对齐 81×5 五层 Profile GLS 径迹位置与总电荷重建

独立入口：[strip_pos_profile/garfield_track1_strip_pos_profile_AIinit.C](strip_pos_profile/garfield_track1_strip_pos_profile_AIinit.C)，直接读取 `track1/data/strip/normal/tau50ns/dt25ns/prepared.root`（含 5 ADC 噪声），以最大积分条为中心对齐 `[左邻, 中心, 右邻]` 三条 25–675 ns 波形（81 维），用 5,000 训练事例在 $\Delta u \in [-0.20, +0.20]\text{ mm}$ 上分 20 档回归 81×5 五层模板与异方差协方差，在 5,000 验证事例上评估 X（`track_mid_x`）和 Y（`track_mid_y`）定位与总电荷。产物保存于 `normal/tau50ns/dt25ns/strip_pos_profile.root`。

### 5,000 验证事例结果（位置单位：μm，总电荷单位：雪崩电子）

| 方向 | 方法 | 位置偏差 | 位置 SD | 位置 RMSE | 总电荷 RMSE |
|---|---|---:|---:|---:|---:|
| **X** (`track_mid_x`) | `centroid_raw`（截零积分重心） | −0.32 | 32.99 | 32.99 | — |
| **X** (`track_mid_x`) | `centroid_eta`（重心 + $\eta$ 拉直） | −4.29 | 29.31 | 29.61 | — |
| **X** (`track_mid_x`) | `profile_3strip_5layer_ols` | −1.51 | 28.90 | 28.93 | 602.57 |
| **X** (`track_mid_x`) | `profile_3strip_5layer_gls`（同方差） | −0.41 | 31.45 | 31.45 | 538.19 |
| **X** (`track_mid_x`) | **`profile_3strip_5layer_het_gls`**（异方差） | **−0.37** | **28.30** | **28.30** | **534.46** |
| **Y** (`track_mid_y`) | `centroid_raw`（截零积分重心） | −0.25 | 46.28 | 46.28 | — |
| **Y** (`track_mid_y`) | **`centroid_eta`**（积分重心 + $\eta$ 拉直） | −2.51 | **16.09** | **16.28** | — |
| **Y** (`track_mid_y`) | **`profile_3strip_5layer_ols`** | **−0.17** | 17.02 | 17.02 | 144.92 |
| **Y** (`track_mid_y`) | `profile_3strip_5layer_gls`（同方差） | −0.55 | 28.48 | 28.49 | 104.48 |
| **Y** (`track_mid_y`) | **`profile_3strip_5layer_het_gls`**（异方差） | **+0.16** | 22.75 | 22.75 | **94.92** |

### 核心发现
1. **X 方向定位**：`profile_3strip_5layer_het_gls` 达到 **`28.30 μm`**（偏差 `−0.37 μm`），优于 `centroid_raw`（`32.99 μm`）、`centroid_eta`（`29.61 μm`）、等权 `profile_ols`（`28.93 μm`）和同方差 `profile_gls`（`31.45 μm`）。
2. **Y 方向定位**：直接对 `strip/prepared.root` 波形做截零积分重心 + $\eta$ 拉直（`centroid_eta`）就将 Y 位置 RMSE 压到 **`16.28 μm`**（远优于此前用逐条 `gls_signed` 电荷算重心的 `35.42 μm`），`profile_3strip_5layer_ols` 紧随其后（**`17.02 μm`**，几乎零偏 `−0.17 μm`）；异方差 `profile_3strip_5layer_het_gls` 为 `22.75 μm`（比同方差 `profile_gls` 的 `28.49 μm` 改善 5.7 μm）。
3. **Y 方向总电荷首次突破 100 电子**：3 条 81×5 异方差 Profile GLS 将 Y 总电荷 RMSE 压到 **`94.92 e`**（从固定模板 `503.00 e` → `observed_y_phase` `179.54 e` → 总波形 `phase_het_gls` `139.89 e` → 3 条异方差 `94.92 e`，累计改善超过 5.3 倍）。

---

## 双 20° 斜入射：7 条对齐 189×5 五层 Profile GLS 径迹位置与总电荷重建

独立入口：[inclined_pos_profile/garfield_track1_inclined_pos_profile_AIinit.C](inclined_pos_profile/garfield_track1_inclined_pos_profile_AIinit.C)，读取 `track1/data/strip/inclined_x20_y20/tau50ns/dt25ns/prepared.root`（含 5 ADC 噪声）。在固定 20° 入射角下利用周期平移对称性，以 7 条窗口（`[-3..+3]`，189 维）构建 20 档 189×5 模板与协方差；验证时以积分重心所在条为中心在 `[-1, 0, +1]` 三个相邻条 × 20 亚条距档（共 60 点，覆盖 `±0.6 mm`）上做周期搜索。产物保存于 `inclined_x20_y20/tau50ns/dt25ns/strip_pos_profile.root`。

### 5,000 验证事例结果（双 20° 斜入射，位置：μm，总电荷：雪崩电子）

| 方向 | 方法 | 位置偏差 | 位置 SD | 位置 RMSE | 总电荷 RMSE |
|---|---|---:|---:|---:|---:|
| **X** (`track_mid_x`) | `centroid_raw`（整簇截零重心） | −20.26 | 126.64 | 128.24 | — |
| **X** (`track_mid_x`) | `profile_7strip_5layer_ols` | +4.76 | 45.63 | 45.88 | 266.30 |
| **X** (`track_mid_x`) | `profile_7strip_5layer_gls`（同方差） | +3.45 | 30.98 | 31.16 | **213.92** |
| **X** (`track_mid_x`) | **`profile_7strip_5layer_het_gls`**（异方差） | +3.72 | **30.27** | **30.50** | 215.28 |
| **Y** (`track_mid_y`) | `centroid_raw`（整簇截零重心） | −19.37 | 125.54 | 127.02 | — |
| **Y** (`track_mid_y`) | `profile_7strip_5layer_ols` | +0.12 | 34.31 | 34.31 | 244.50 |
| **Y** (`track_mid_y`) | **`profile_7strip_5layer_gls`**（同方差） | +2.62 | **29.98** | **30.10** | 194.25 |
| **Y** (`track_mid_y`) | **`profile_7strip_5layer_het_gls`**（异方差） | +2.91 | 30.11 | 30.24 | **173.76** |

### 核心发现
1. **斜入射下白化跨条协方差对位置分辨的提升非常显著**：X 方向从 `profile_ols` 的 `45.88 μm` 压至 `31.16 μm`（同方差 GLS）和 **`30.50 μm`**（异方差 GLS，净降 **15.4 μm**）；Y 方向从 `34.31 μm` 压至 **`30.10–30.24 μm`**。
2. **自然兼容 `X_center` + `X_between` 双模式混合**：189×5 模板和 189×189 跨条协方差自动吸收了五层跨条的混合响应，同时将 Y 总电荷压低至 **`173.76 e`**（低于此前 `track1` 双 20° 总波形 GLS 的 `187.35 e`）。
3. **适用条件说明**：本测试假设入射角固定为 20°（一维周期搜索 $u_{\text{mid}}$）；若实验上入射角未知，则需将同一框架拓展为 $(u_{\text{mid}}, \tan\theta)$ 二维搜索或结合粗径迹角度迭代。

---

## 未知入射角二维 Profile OLS / GLS（仅用 0° 训练，跨角度泛化验证）

独立入口：[unknown_angle_2d_profile/garfield_track1_unknown_angle_2d_profile_AIinit.C](unknown_angle_2d_profile/garfield_track1_unknown_angle_2d_profile_AIinit.C)。
- **仅使用 0° 直入射 5,000 训练事例**标定单层 3 条 81×5 模板 $a_l(\delta u)$ 与单条 27×27 时间协方差（全程不接触任何斜入射训练数据）。
- 对任意候选 $(u_{\text{mid}}, \alpha \in [-30^\circ, +30^\circ])$，按五层精确 $z$ 边界做 3 点 Gauss–Legendre 积分合成 7 条 189×5 模板（自动混合 `X_center`/`X_between`），在验证事例上做二维搜索 + 二维抛物线亚格插值，同时输出参考平面位置 $u_{\text{mid}}$、投影入射角 $\alpha$ 与五层总电荷。
- 产物保存于 `unknown_angle_2d/{inclined_x20_y20,normal}.root`。

### 全量 5,000 验证事例结果（位置：μm，角度：°，总电荷：电子）

| 测试样本（真值角） | 方向 | 方法 | 位置 RMSE（偏差） | 角度 RMSE（偏差） | 总电荷 RMSE |
|---|---|---|---:|---:|---:|
| 双 20° (`20°`) | X | **`profile_2d_ols`** | **49.39** (+4.16) | **1.77°** (−0.29°) | **274.64** |
| 双 20° (`20°`) | X | `profile_2d_gls`（0° `V27`） | 62.66 (+6.86) | 2.22° (−0.03°) | 747.95 |
| 双 20° (`20°`) | Y | **`profile_2d_ols`** | **41.33** (+1.54) | **1.46°** (−0.23°) | **240.87** |
| 双 20° (`20°`) | Y | `profile_2d_gls`（0° `V27`） | 55.53 (+5.43) | 2.04° (−0.07°) | 567.46 |
| 直入射 (`0°`) | X | **`profile_2d_ols`** | **29.90** (+0.50) | 1.57° (+0.02°) | **562.83** |
| 直入射 (`0°`) | X | `profile_2d_gls`（0° `V27`） | 32.28 (+0.56) | **1.20°** (−0.02°) | 618.20 |
| 直入射 (`0°`) | Y | **`profile_2d_ols`** | **22.71** (−0.50) | 1.38° (+0.10°) | **173.15** |
| 直入射 (`0°`) | Y | `profile_2d_gls`（0° `V27`） | 33.08 (−0.80) | **1.06°** (+0.01°) | 347.52 |

### 核心结论
1. **零斜入射训练的 `profile_2d_ols` 跨角度泛化非常稳健**：不给任何角度先验，直接在 $[-30^\circ, +30^\circ]$ 上搜，对 20° 径迹就能达到 X `49.39 μm` / `1.77°`、Y `41.33 μm` / `1.46°`（与已知 20° 时的 OLS `45.88 / 34.31 μm` 非常接近）；同一套模型测 0° 径迹也能达到 X `29.90 μm` / `1.57°`、Y `22.71 μm` / `1.38°`。
2. **0° 残差协方差不能直接外推到 20°**：`profile_2d_gls` 借用 0° 单条 `V27`（含 0° 强 Y 相位方差）在 20° 上出现明显失配（位置与电荷均退化）；实际未知角度流程应先用 `profile_2d_ols` 定出粗角度 $\hat{\alpha}$（~1.5°）和粗位置，再按对应角度的协方差做 GLS 精化。

---

## 非负约束（Profile NNLS / GLSNNLS）全量对照

独立入口：[profile_nnls/garfield_track1_profile_nnls_AIinit.C](profile_nnls/garfield_track1_profile_nnls_AIinit.C)，利用精确 QR 约化将 81×5 / 189×5 的 NNLS 等价化为 5×5 问题（无约束解全非负时零开销直通，否则调用 `SolveNNLSLawHanson`）。

### 1. 直入射（3 条 81×5，5,000 验证事例，位置：μm，电荷：电子）

| 方向 | 方法 | 位置 RMSE | 总电荷 | L0 | L1 | L2 | L3 | L4 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| X | `profile_ols` | **28.93** | 587.68 | 1408.94 | 3757.51 | 4699.38 | 3831.97 | 1554.94 |
| X | `profile_nnls` | 29.01 | 560.70 | 834.75 | 1752.49 | 1842.67 | 1690.72 | 867.75 |
| X | `profile_gls` | 32.38 | 539.05 | 557.59 | 1027.56 | 1156.33 | 1052.53 | 559.38 |
| X | **`profile_glsnnls`** | 32.04 | **538.96** | **536.13** | **945.38** | **1033.43** | **943.97** | **519.47** |
| Y | `profile_ols` | 17.30 | 142.22 | 1049.61 | 2688.18 | 3442.50 | 2770.48 | 1096.09 |
| Y | `profile_nnls` | **16.89** | 165.09 | 659.62 | 1375.72 | 1604.72 | 1447.74 | 699.63 |
| Y | `profile_gls` | 29.48 | 107.00 | 552.68 | 1015.01 | 1152.04 | 1049.36 | 559.09 |
| Y | **`profile_glsnnls`** | 29.25 | **106.57** | **526.01** | **928.27** | **1033.67** | **947.33** | **522.81** |

### 2. 双 20° 斜入射（7 条 189×5，5,000 验证事例，位置：μm，电荷：电子）

| 方向 | 方法 | 位置 RMSE | 总电荷 | L0 | L1 | L2 | L3 | L4 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| X | `profile_ols` | 45.88 | 266.30 | 750.17 | 1217.15 | 1234.40 | 1180.04 | 775.62 |
| X | `profile_nnls` | 48.27 | 275.51 | 736.35 | 1108.59 | 1113.65 | 1092.88 | 747.34 |
| X | `profile_gls` | 31.16 | **213.92** | 420.80 | 612.01 | 635.77 | 636.15 | 433.60 |
| X | **`profile_glsnnls`** | **31.10** | 214.16 | **418.76** | **606.75** | **630.77** | **628.04** | **429.24** |
| Y | `profile_ols` | 34.31 | 244.50 | 647.55 | 1048.75 | 1125.45 | 1085.44 | 662.16 |
| Y | `profile_nnls` | 37.74 | 257.29 | 627.88 | 964.62 | 1021.07 | 1002.88 | 646.68 |
| Y | `profile_gls` | 30.10 | **194.25** | 390.21 | 566.45 | 595.76 | 598.11 | 412.36 |
| Y | **`profile_glsnnls`** | **30.09** | 195.86 | **387.11** | **553.43** | **585.18** | **594.22** | **409.14** |

### 核心结论
1. **对单层电荷的改善极显著**：在直入射下，等权 `profile_nnls` 将中层 L2 RMSE 从 `4699 / 3443 e` 砍半到 `1843 / 1605 e`；白化 `profile_glsnnls` 进一步把所有五层全面压低（直入射 L2 `1033 e`，双 20° 斜入射全五层仅 **`387–631 e`**，比等权 `profile_nnls` 低近一半）。
2. **`profile_glsnnls` 在位置和全部五层上全面优于 `profile_gls`**：直入射与双 20° 的 X/Y 四个条件下，加入非负约束后位置和全部 20 项单层 RMSE 无一例外全部改善。
3. **未知角度二维 100 事例试跑（仅 0° 训练测 20°）**：`profile_2d_nnls` 位置与角度和 `profile_2d_ols` 基本持平（X `47.30` vs `47.71 μm`，Y `39.87` vs `39.99 μm`），单层 L1–L3 略有改善。
