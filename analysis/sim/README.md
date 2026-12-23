# analysis/sim

自包含的 microTPC 模拟分析工程，围绕**单电子（`singleelectron/`）**与**径迹（`track/`）**两大物理对象组织，结果统一通过 `result -> ../../result/sim` 写入 `result/sim/`。

## 目录结构

```text
analysis/sim/
├── public/                              # 公共头文件与求解方法库
│   ├── MatrixUtils.h                    # 统计、白化、GLS、NNLS、GLSNNLS
│   ├── WaveformProcessing.h             # 平均模板读取、整形采样矩阵 H、峰值/积分
│   ├── SimulationResponse.h             # 模拟响应与波形残差协方差
│   ├── RootPlotUtils.h                  # 矩阵绘图工具
│   ├── MicroTPCData.h                   # 历史 AnalysisSettings 参数树结构
│   ├── TrackLineFit_AIinit.h            # 五层电荷加权直线拟合
│   ├── ResidualStats_AIinit.h           # 分位数与残差统计
│   ├── GarfieldChargeDrawing_AIinit.h   # 电荷谱/残差/协方差共用绘图
│   ├── ChargeComparisonFits_AIinit.h    # 方法比较拟合计算
│   ├── DeltaDiagnostics_AIinit.h        # 差分诊断辅助
│   ├── total_charge_solvers/            # 总波形→5层电荷方法库（按方法拆分头文件）
│   ├── strip_solvers/                   # 逐条→5层电荷+位置公共求解与模板头
│   └── tests/                           # 公共头文件单元测试
├── singleelectron/                      # 对象一：单电子分析
│   ├── basic/                           # 基础波形与特性（prepare、gain、总/条波形残差与 PCA）
│   │   ├── data/                        # prepare、gain、total/{calibration,ne,pca}、strip/{calibration,ne,pca}
│   │   ├── plot/                        # 对应绘图入口
│   │   └── sample_library/              # 雪崩抽样库信号、等积分参考、残差修正与 PCA
│   ├── total_charge/                    # 总波形→5层电荷重建
│   │   ├── data/                        # five_layer/（含 xy_ols）、position_charge/
│   │   └── plot/                        # five_layer/ 绘图
│   └── strip_reco/                      # 逐条波形→5层电荷与位置重建
│       ├── data/                        # xy_pos_ols/、position/、library_xy_features/、library_xy_pos_gls/
│       └── plot/                        # library_xy_features/ 绘图
├── track/                               # 对象二：径迹分析
│   ├── basic/                           # 径迹基础诊断
│   │   └── position_covariance/         # 径迹位置相关电荷残差与协方差诊断
│   ├── total_charge/                    # 总波形→5层电荷重建
│   │   ├── data/                        # prepare、comparison、gls_signed/clipped、nnls、integral、peak、xy
│   │   ├── observed_y_phase/            # 观测 Y 相位选档五层电荷重建
│   │   └── phase_het_gls/               # 分相位协方差与电荷异方差 GLS/GLSNNLS
│   ├── strip_reco/                      # 逐条波形→5层电荷与位置重建
│   │   ├── data/                        # prepare、comparison、gls/nnls/glsnnls/integral/peak、xy_pos/、xy_pos_seg/
│   │   ├── plot/                        # 单方法与多方法汇总绘图
│   │   └── posrelation/                 # 位置相关逐条盲迭代/联合/cross_a5 专题
│   └── beamlib_track/                   # 基于 beamlib 的层位置重建、径迹拟合与位置相位宏
├── build_template/                      # 从 data/sim/ 构建平均模板与交点电流表 → data/template/
├── diagnostics/                         # 模拟初级真值分层诊断与分片校验
├── beamlib/                             # 独立 libBeamAnalysisLib.so 构建工程（供 beamlib_track 使用）
├── scripts/                             # 运行脚本（run_track.sh）
└── result -> ../../result/sim           # 分析结果软链
```

## 模块说明入口

- 公共库：[public/README.md](public/README.md) · [total_charge_solvers/](public/total_charge_solvers/README.md)
- 单电子：[singleelectron/README.md](singleelectron/README.md) · [sample_library/](singleelectron/basic/sample_library/README.md) · [position_charge/](singleelectron/total_charge/data/position_charge/README.md) · [xy_pos_ols/](singleelectron/strip_reco/data/xy_pos_ols/README.md) · [library_xy_pos_gls/](singleelectron/strip_reco/data/library_xy_pos_gls/README.md)
- 径迹：[track/README.md](track/README.md) · [xy_pos/](track/strip_reco/data/xy_pos/README.md) · [xy_pos_seg/](track/strip_reco/data/xy_pos_seg/README.md) · [posrelation/](track/strip_reco/posrelation/README.md) · [beamlib_track/](track/beamlib_track/README.md)
- 模板、诊断与脚本：[build_template/](build_template/README.md) · [diagnostics/](diagnostics/README.md) · [scripts/](scripts/README.md)
- 历史归档：[archive/sim/README.md](../../archive/sim/README.md)（单电子单层 1-charge 自重建 `singleelectron_1layer/`、旧版径迹电荷联合入口 `track_charge_legacy/`）

## 物理量与 ROOT 结果约定

- 矩阵命名：`H` 为整形采样矩阵，`A` 为响应矩阵，`M` 为电荷重建矩阵；`Vwave`、`Vcharge`、`Vpos` 分别表示波形、电荷、位置协方差。
- 波形区分 `inputWaveform`、`unitNeTotalResponse` 和 `trainingMeanWaveform`，逐条与总量用成对的 `Strip`、`Total` 命名。
- 参考平面位置用 `microTPC_pos`，其残差用 `microTPC_posRes`；`residual` 表示残差，`error` 表示估计量的不确定度。位置分辨默认报告偏差、标准差、RMSE 和 Gaussian sigma。
- Garfield 模拟分析文件用 `garfield_`，理想构造用 `toy_`。历史条件与数值结论归档在 [record](../../archive/old/analysis_simulation_record/track_results.md)。

## 构建共享库与运行示例

```bash
source /home/wljxs/Software/root/bin/thisroot.sh
cmake -S analysis/sim/beamlib -B analysis/sim/beamlib/build -DCMAKE_BUILD_TYPE=Release
cmake --build analysis/sim/beamlib/build --target BeamAnalysisLib -j4

# 公共库单元测试
root -l -b -q 'analysis/sim/public/tests/test_nnls.C()'
root -l -b -q 'analysis/sim/public/tests/test_template_readers.C()'
root -l -b -q 'analysis/sim/public/tests/test_waveform_statistics.C()'
root -l -b -q 'analysis/sim/public/tests/test_total_charge_solvers_AIinit.C()'

# 单条件径迹分析示例（需显式传入配置文件路径）
bash analysis/sim/scripts/run_track.sh --analysis-only <config.json>
```
