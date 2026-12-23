# analysis/sim

自包含的 microTPC 模拟分析工程，整合了原 `analysis_simulation/macro/microtpc/{charge,track}`、`pubilc`、`Script`、`config/microtpc/{charge,track}` 以及 `analysis_simulation_posrelation`，不依赖任何同级 `analysis*` 目录。结果统一通过 `result -> ../../result/sim` 写入 `result/sim/`。

## 目录结构

- `beamlib/`：独立的 `libBeamAnalysisLib.so` 最小构建工程（供 `macro/microtpc/track/` 宏加载），构建产物位于 `beamlib/build/libBeamAnalysisLib.so`。
- `pubilc/`：共享头文件（`MatrixUtils.h`、`MicroTPCData.h`、`WaveformProcessing.h`、`SimulationResponse.h`、`RootPlotUtils.h`、`TrackLineFit_AIinit.h`、`ResidualStats_AIinit.h`）。
- `macro/microtpc/charge/`：单电子、径迹（`track/`、`track1/`）及抽样库电荷重建与研究宏。
- `macro/microtpc/track/`：层位置重建、径迹拟合、DLC560/DLC590 专项与位置相位宏。
- `build_template/`：从 `data/sim/` 生成平均模板与交点电流表并写入 `data/template/`（`garfield_strip_raw_current_AIinit.C`、`garfield_strip_a5_AIinit.C`、`sampleLibraryMeanWaveforms.C`），共用 [analysis/common/](../common/) 的整形与层界宏。
- `diagnostics/`：模拟初级真值分层诊断与分片校验（`MCtrue.C`、`verify_AIinit.C`、`summary_AIinit.C`）。
- `macro/microtpc/posrelation/`：位置相关逐条重建专题（`prepare` → `blind_weighted` / `blind_unweighted` / `joint` / `cross_a5` → `comparison` → `plot`，全流程 ROOT + JSON，复用 [analysis/common/](../common/)、`pubilc/` 与 `track1/data/strip/xy_pos_seg/`）。
- `Script/run_track.sh`：径迹分析/绘图单条件运行脚本（需显式传入配置文件路径）。

## 构建共享库与运行示例

```bash
source /home/wljxs/Software/root/bin/thisroot.sh
cmake -S analysis/sim/beamlib -B analysis/sim/beamlib/build -DCMAKE_BUILD_TYPE=Release
cmake --build analysis/sim/beamlib/build --target BeamAnalysisLib -j4

# 单条件径迹分析示例（需显式传入配置文件路径）
bash analysis/sim/Script/run_track.sh --analysis-only <config.json>
```
