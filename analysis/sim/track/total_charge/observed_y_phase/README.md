# track1 直入射观测 Y 相位选档与五层电荷重建

将 [position_covariance](../position_covariance/README.md) 中已验证的 10 档逐层模拟模板 `A(g)` 从“模拟真值 `track_mid_y` 选档”推进为“纯观测逐条 Y 电荷重心选档”，并按 `prepare` + 独立方法子目录 + `comparison` 结构同批对比 **GLS / OLS / NNLS / GLSNNLS**。

## 入口组织

| 阶段 / 方法 | 入口 | 说明 |
|---|---|---|
| 共用工具 | [ObservedYPhaseUtils_AIinit.h](ObservedYPhaseUtils_AIinit.h) | 读取 `prepared.root`、10 档模板相位映射、5 层 GLS/OLS/NNLS/GLSNNLS 求解与统计 |
| 共用准备 | [garfield_track1_obs_y_phase_prepare_AIinit.C](garfield_track1_obs_y_phase_prepare_AIinit.C) | 复用 `data/total/.../prepared.root`、`data/strip/.../gls_signed.root` 与 10 档模板，计算逐条 Y 负值截零重心与相位档号 |
| 固定全局模板 GLS | [fixed_gls/](fixed_gls/garfield_track1_obs_y_fixed_gls_AIinit.C) | 不扣均值基线（固定 `A_X/Y` + `Vwave_X/Y`） |
| 真值 Y 选档 GLS | [truth_y_gls/](truth_y_gls/garfield_track1_obs_y_truth_y_gls_AIinit.C) | 真值 `track_mid_y` 选 10 档 `A(g)`（Oracle 上界，逐值复现已有 212.34 / 178.27 电子） |
| 观测 Y 选档 GLS | [reco_y_gls/](reco_y_gls/garfield_track1_obs_y_reco_y_gls_AIinit.C) | 观测 Y 截零重心选 10 档 `A(g)` + 原 GLS 残差协方差 |
| 观测 Y 选档 OLS | [reco_y_ols/](reco_y_ols/garfield_track1_obs_y_reco_y_ols_AIinit.C) | 观测 Y 截零重心选 10 档 `A(g)` + 25–675 ns 等权 OLS |
| 观测 Y 选档 NNLS | [reco_y_nnls/](reco_y_nnls/garfield_track1_obs_y_reco_y_nnls_AIinit.C) | 观测 Y 截零重心选 10 档 `A(g)` + 25–675 ns 等权 Lawson–Hanson NNLS |
| 观测 Y 选档 GLSNNLS | [reco_y_glsnnls/](reco_y_glsnnls/garfield_track1_obs_y_reco_y_glsnnls_AIinit.C) | 原始观测 Y 截零重心选 10 档 `A(g)` + 残差协方差白化 Lawson–Hanson GLSNNLS |
| $\eta$ 拉直 Y 选档 GLS | [eta_y_gls/](eta_y_gls/garfield_track1_obs_y_eta_y_gls_AIinit.C) | 训练集观测重心十分位数（无真值 $\eta$ 拉直）选 10 档 `A(g)` + 原 GLS 残差协方差 |
| $\eta$ 拉直 Y 选档 GLSNNLS | [eta_y_glsnnls/](eta_y_glsnnls/garfield_track1_obs_y_eta_y_glsnnls_AIinit.C) | 训练集观测重心十分位数（无真值 $\eta$ 拉直）选 10 档 `A(g)` + 残差协方差白化 GLSNNLS |
| 统一比较 | [garfield_track1_obs_y_phase_comparison_AIinit.C](garfield_track1_obs_y_phase_comparison_AIinit.C) | 按事例号和 X/Y 方向配对汇总五层与总电荷 RMSE |

## 验证结果（直入射 5,000 验证事例，ADC σ=5，单位：雪崩电子）

- **逐条 Y 负值截零重心与无真值 $\eta$ 拉直定位（5,000 验证事例，0 例失败）**：
  - 原始截零重心：Y 定位 RMSE **53.72 μm**，`exactBin = 11.7%`，`within ±1 bin = 63.18%`（受 S 曲线收缩影响，57.5% 事例集中在中间两档）。
  - 训练集 5,000 条观测重心十分位数 $\eta$ 拉直（全程不碰真值）：Y 定位 RMSE 降至 **35.42 μm**，`exactBin` 跃升至 **51.72%**，`within ±1 bin` 升至 **81.74%**。
- **八种方法总电荷与代表单层（X 方向 L0 / L2）RMSE**：

| 方法 | 总电荷 RMSE（X / Y） | X 第 0 层 RMSE | X 第 2 层 RMSE |
|---|---:|---:|---:|
| `fixed_gls`（固定模板基线） | 507.06 / 503.00 | 530.18 | 1043.70 |
| `truth_y_gls`（真值 Y 上界） | 212.34 / 178.27 | 505.85 | 1033.87 |
| `reco_y_gls`（原始观测 Y + GLS） | 419.97 / 399.41 | 492.41 | 1000.99 |
| `reco_y_glsnnls`（原始观测 Y + GLSNNLS） | 416.56 / 396.19 | 470.60 | 910.54 |
| `eta_y_gls`（**无真值 $\eta$ 拉直 + GLS**） | **212.20 / 178.14** | 507.11 | 1035.87 |
| `eta_y_glsnnls`（**无真值 $\eta$ 拉直 + GLSNNLS**） | **212.45 / 179.54** | **481.83** | **938.90** |
| `reco_y_ols`（原始观测 Y + OLS） | 437.77 / 409.61 | 503.70 | 1046.18 |
| `reco_y_nnls`（原始观测 Y + NNLS） | 438.31 / 410.26 | 477.19 | 917.19 |

### 关键结论

1. **真值上界精确复现**：`truth_y_gls` 的 212.34 / 178.27 电子与 `position_covariance` 既有结果完全一致，验证了模板读取、相位原点和白化求解链路无误。
2. **5 层下非负约束（GLSNNLS / NNLS）优势显著**：`reco_y_glsnnls` 不仅总电荷略优于带符号 `reco_y_gls`（416.56 / 396.19 vs 419.97 / 399.41），还将 X 第 2 层单层 RMSE 从 1000.99 压低到 **910.54 电子**（净降 90 电子）。
3. **无真值 $\eta$ 拉直直接追平真值上界**：用训练集 5,000 条观测 Y 重心的十分位数拉直 S 曲线后，`eta_y_gls` 的总电荷 RMSE 达到 **212.20 / 178.14 电子**（完全追平并微超模拟真值 `track_mid_y` 上界 212.34 / 178.27 电子）；`eta_y_glsnnls` 在保持同等总电荷精度（**212.45 / 179.54 电子**）的同时，将 X 第 2 层单层 RMSE 相对真值上界再压低 95 电子（1033.87 → **938.90 电子**）。

## 产物与复算

正式产物保存在 `result/sim/microtpc/charge/track1/study/observed_y_phase/normal/tau50ns/dt25ns/`（`prepared.root`、8 个单方法文件与 `comparison.root`，均 `solve_status=success`，5,000 条完整配对）。
