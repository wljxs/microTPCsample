# 总波形重建五层电荷方法库（total_charge_solvers）

本目录按方法拆分为独立无状态 `inline` 头文件（命名空间 `SimAnalysis::total_charge`），供单电子 `singleelectron/total_charge/` 与径迹 `track/total_charge/` 共用。底层直接复用 `../MatrixUtils.h`（`Whiten`、`StableWhiten`、`WhitenWithExactConstraints`、`SolveNNLSLawHanson`、`Covariance`、`TriangularSolve`），不包办文件 I/O，不自动添加正则化或修改零方差物理定义。

## 物理量与单位约定

- `vec_q` / `q_total`：各层及总重建电荷，单位与响应矩阵 `A` 的归一化一致（通常为雪崩电子数 `e`）。
- `wave_res_rms`：全采样点原始波形残差 `y_corr - A * vec_q` 的均方根，与输入波形同单位（ADC 或模拟幅度 fC）。
- `objective_norm`：各方法实际最小化的目标函数残差范数：
  - `OLS` / `NNLS`：有效采样点 `[first_sample, n_samples)` 上的 `||y_corr - A * q||_2`（同波形单位）；
  - `GLS` / `GLSNNLS` / `LCMV` / `FGLS`：正方差采样点子空间上的白化残差范数 `sqrt(rᵀ V⁻¹ r)`（无量纲）。
- `n_iter`：闭式线性方法为 `1`；`NNLS` / `GLSNNLS` / `FGLS` 返回真实内部迭代次数。
- `is_valid` / `status_message`：数值有限且收敛时 `is_valid=true`；异常或未收敛时返回 `is_valid=false` 并在 `status_message` 中记录具体原因。

## 文件索引

| 文件 | 主要接口 | 说明 |
|---|---|---|
| [total_charge_result_AIinit.h](total_charge_result_AIinit.h) | `TotalChargeResult`、`ValidateCovarianceMatrix`、`BuildActiveWhitener`、`ComputeWhitenedResidualNorm` | 统一返回结构、协方差有限/对称/非负方差校验与白化残差范数 |
| [ols_solver_AIinit.h](ols_solver_AIinit.h) | `BuildOlsChargeModel`、`SolveTotalOls` | 等权最小二乘（支持 `first_sample` 与可选逐层截零） |
| [gls_solver_AIinit.h](gls_solver_AIinit.h) | `BuildGlsChargeModel`、`SolveTotalGls` | 同方差 GLS（`StableWhiten` / `WhitenWithExactConstraints`，可选 signed/clipped） |
| [nnls_solver_AIinit.h](nnls_solver_AIinit.h) | `SolveTotalNnls` | 无权 Lawson–Hanson 非负最小二乘（支持 `first_sample` 切片，返回真实迭代数） |
| [glsnnls_solver_AIinit.h](glsnnls_solver_AIinit.h) | `BuildGlsNnlsChargeModel`、`SolveTotalGlsNnls` | 协方差白化预分解 + Lawson–Hanson 非负求解（缓存 Cholesky，返回真实迭代数） |
| [lcmv_solver_AIinit.h](lcmv_solver_AIinit.h) | `BuildLcmvChargeModel`、`BuildLcmvChargeModelFromWaveforms`、`SolveTotalLcmv` | 观测波形边际协方差 `V_obs` 约束最小方差（协方差不依赖真值） |
| [fgls_solver_AIinit.h](fgls_solver_AIinit.h) | `FglsChargeModel`、`SolveTotalFgls` | 异方差迭代 GLS：`V(Q) = V0 + Q^2 * V2`，含初值/分解/溢出/未收敛诊断 |
| [total_charge_solvers_AIinit.h](total_charge_solvers_AIinit.h) | 总入口头文件 | 一次包含以上全部求解头；调用方也可只包含单一方法头 |

## 单元测试

从项目根目录运行（同时支持 Cling 解释执行与 ACLiC `+` 编译）：

```bash
source /home/wljxs/Software/root/bin/thisroot.sh
root -l -b -q 'analysis/sim/public/tests/test_total_charge_solvers_AIinit.C()'
```
