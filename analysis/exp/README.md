# analysis/exp

合并 `analysis_t_AIinit4` 与 `analysis_t_AIinit2` 后的统一实验反卷积分析工程。单一可执行程序 `build/BeamAnalysis` 注册全部实验分析 `Script`，输出通过 `result -> ../../result/exp` 写入 `result/exp/`；原始实验数据统一存放于 `data/exp_raw/`，公共响应矩阵与逐条模板统一存放于 `data/template/`。

## 响应矩阵适配宏

[build_exp_matrix_AIinit.C](macro/build_exp_matrix_AIinit.C) 调用 [analysis/common/StripCurrentShape_AIinit.C](../common/StripCurrentShape_AIinit.C) 中的 `ShapeStripCurrent`，支持从分区域逐条电流表（`data/template/raw_current_40um_AIinit.root`）或 `data/sim/` 下的 0.5 ns 原始单电子模拟分片生成实验所需的 5 层 `matrix_tree` 并写入 `data/template/`：

```bash
# 直接从分区域逐条电流表导出 500 V 矩阵（默认 tau=50 ns）
root -l -b -q 'analysis/exp/macro/build_exp_matrix_AIinit.C()'

# 或从原始单电子模拟分片目录导出
root -l -b -q 'analysis/exp/macro/build_exp_matrix_AIinit.C("data/sim/raw_adc_full_AIinit","data/template/matrix_drift500_uniform_total_AIinit.root",50.0,5,5)'
```

## 已注册的 Script 入口

| 阶段 / 用途 | Script 名称 | 说明 |
| --- | --- | --- |
| Tracker 径迹 | `TrackAnalysis` | 原始波形 → `TrackInfo.root` |
| 定时标定 | `DeconvDelayScript_AIinit` | 塑闪 `t1` + 前沿定时标定 → `DeconvDelay_t0.root` |
| 逐条 NNLS | `DeconvNNLSScript_AIinit` | 默认纯 Lawson–Hanson NNLS；配置中指定 `waveformCovFileX` / `waveformCovFileY` 时启用协方差白化 → `DeConvInfo.root` |
| 选簇与 DUT 对齐 | `DeconvAlignScript_AIinit` | 支持 `alignmentMaxMaxAmp`（按事例）与 `alignmentMaxClusterAmp`（按簇）以及 `alignmentMinimizerTolerance` → `DeconvAligned_t0.root` |
| 径迹拟合与残差 | `DeconvTrackScript_AIinit` | **默认使用纯电荷加权 WLS（`trackFitMethod = "wls"`）**；配置设为 `"cov"` 时使用逐层协方差+偏差拟合 → `DeconvAnalysis_t0.root` |
| 诊断绘图 | `DeconvPlotScript_AIinit` | 读取 `DeconvAnalysis_t0.root` + `DeConvInfo.root` → `DeconvPlots_t0.root` |
| 路径子深度局部模板盲迭代 | `PathSegmentNNLS_AIinit` | 读取延迟表、全局初值矩阵与局部模板表，进行路径平均子深度局部模板盲迭代 NNLS（输出与 `DeconvNNLSScript_AIinit` 同格式的 `DeConvInfo.root`） |

> 历史实验脚本 `TrackGuidedMAPNNLS_AIinit` 已归档至 `archive/exp/MAPNNLS/TrackGuidedMAPNNLS_AIinit.cpp`。

## 配置目录

- `config/M0/{250,500}/`、`config/M1/{250,500}/`、`config/fitpoint/`：来自 `analysis_t_AIinit4`（默认 `trackFitMethod = "wls"`）。
- `config/aiinit2/`：来自 `analysis_t_AIinit2` 的 `config334_t.json`、`config338_t.json`（已显式设置 `"trackFitMethod": "cov"` 以复现原口径）。
- 配置文件中的相对路径（`rawFile`、`geometryMapFile`、`matrixFile`、`crossingTemplateFile`、`trackFile`、`waveformCovFileX/Y`、`detectors[*].badStripsFile`）统一由 `ScriptManager` 优先按**配置文件所在目录**解析（空值保持默认产物回退语义，并兼容回退到当前工作目录）。
- `analyze_run_t_AIinit.sh` 按配置所属方法目录自动分目录存放结果（`result/exp/M0/338t/`、`M1/338t/`、`aiinit2/338t/`、`fitpoint/<cfg>/`，也可传第 4 参数覆盖），且 `tracker → delay → nnls/pathseg → align → track → plot` 单步共用同一输出目录。注意同一输出目录内不要混跑普通 `nnls` 与 `pathseg`（两者均写 `DeConvInfo.root`）。

## 最短复跑命令

需先加载 ROOT 环境（`source /home/wljxs/Software/root/bin/thisroot.sh`），从项目根目录执行：

```bash
# 按默认配置运行（默认 run=338，优先匹配 config/M0/500/config338_t.json）
bash analysis/exp/analyze_run_t_AIinit.sh 338 track
bash analysis/exp/analyze_run_t_AIinit.sh 338 pathseg

# 显式指定配置文件运行指定步骤
bash analysis/exp/analyze_run_t_AIinit.sh 338 track ../config/aiinit2/config338_t.json
```
