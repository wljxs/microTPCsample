# 总波形重建五层电荷方法库（total_charge_solvers）

本目录按方法拆分为独立无状态 `inline` 头文件（命名空间 `SimAnalysis::total_charge`），供单电子 `singleelectron/total_charge/` 与径迹 `track/total_charge/` 共用。底层直接复用 `../MatrixUtils.h`（`Whiten`、`StableWhiten`、`WhitenWithExactConstraints`、`SolveNNLSLawHanson`、`Covariance`、`TriangularSolve`），不包办文件 I/O。

## 文件索引

| 文件 | 主要接口 | 说明 |
|---|---|---|
| [total_charge_result_AIinit.h](total_charge_result_AIinit.h) | `TotalChargeResult`、`ApplyWaveformBias`、`ClipNegativeCharge` | 统一返回结构（`vec_q`、`q_total`、`wave_res_rms`、`objective_norm`、`n_iter`、`is_valid`） |
| [ols_solver_AIinit.h](ols_solver_AIinit.h) | `BuildOlsChargeModel`、`SolveTotalOls` | 等权最小二乘（支持 `first_sample` 与可选逐层截零） |
| [gls_solver_AIinit.h](gls_solver_AIinit.h) | `BuildGlsChargeModel`、`SolveTotalGls` | 同方差 GLS（`StableWhiten` / `WhitenWithExactConstraints`，可选 signed/clipped） |
| [nnls_solver_AIinit.h](nnls_solver_AIinit.h) | `SolveTotalNnls` | 无权 Lawson–Hanson 非负最小二乘（支持 `first_sample` 切片） |
| [glsnnls_solver_AIinit.h](glsnnls_solver_AIinit.h) | `BuildGlsNnlsChargeModel`、`SolveTotalGlsNnls` | 协方差白化预分解 + Lawson–Hanson 非负求解（缓存 Cholesky，避免循环重复分解） |
| [lcmv_solver_AIinit.h](lcmv_solver_AIinit.h) | `BuildLcmvChargeModel`、`BuildLcmvChargeModelFromWaveforms`、`SolveTotalLcmv` | 观测波形边际协方差 `V_obs` 约束最小方差（协方差不依赖真值） |
| [fgls_solver_AIinit.h](fgls_solver_AIinit.h) | `FglsChargeModel`、`SolveTotalFgls` | 异方差迭代 GLS：`V(Q) = V0 + Q^2 * V2`，不收敛时显式返回 `is_valid=false` |
| [total_charge_solvers_AIinit.h](total_charge_solvers_AIinit.h) | 总入口头文件 | 一次包含以上全部求解头；调用方也可只包含单一方法头 |

## 单元测试

从项目根目录运行（同时支持 Cling 解释执行与 ACLiC `+` 编译）：

```bash
source /home/wljxs/Software/root/bin/thisroot.sh
root -l -b -q 'analysis/sim/public/tests/test_total_charge_solvers_AIinit.C()'
```
