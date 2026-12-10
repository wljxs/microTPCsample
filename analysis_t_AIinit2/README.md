# run334_t / run338_t 分析

目录和入口沿用 [analysis_t](../analysis_t/) 的布局。几何、波形、数据模型及脚本放在
`include/` 和 `src/` 的原分类下，主反卷积流程按阶段拆分为定时标定、逐条 NNLS、
对齐协方差拟合与诊断绘图四个独立入口：
[`DeconvDelayScript_AIinit.cpp`](src/Script/DeconvDelayScript_AIinit.cpp)、
[`DeconvNNLSScript_AIinit.cpp`](src/Script/DeconvNNLSScript_AIinit.cpp)、
[`DeconvAlignScript_AIinit.cpp`](src/Script/DeconvAlignScript_AIinit.cpp)、
[`DeconvPlotScript_AIinit.cpp`](src/Script/DeconvPlotScript_AIinit.cpp)。
共用初始化工具、DUT 对齐、时间标定和绘图模块位于 `Algorithm/Deconvolution/`。

## 代码入口

| 用途 | 入口 | 读取与输出 |
| --- | --- | --- |
| Tracker 径迹 | [`TrackAnalysisScript.cpp`](src/Script/TrackAnalysisScript.cpp) | 原始波形 → `TrackInfo.root` |
| 定时标定 | [`DeconvDelayScript_AIinit.cpp`](src/Script/DeconvDelayScript_AIinit.cpp) | `TrackInfo.root` + 响应矩阵 + 原始波形 → `DeconvDelay_t0.root`（含逐条延迟表与 `scopeFileTiming`） |
| 逐条 NNLS | [`DeconvNNLSScript_AIinit.cpp`](src/Script/DeconvNNLSScript_AIinit.cpp) | `TrackInfo.root` + `DeconvDelay_t0.root` + 原始波形 → `DeConvInfo.root` |
| 对齐与协方差拟合 | [`DeconvAlignScript_AIinit.cpp`](src/Script/DeconvAlignScript_AIinit.cpp) | `DeConvInfo.root` → `DeconvAnalysis_t0.root`（纯数值树与直方图） |
| 诊断绘图 | [`DeconvPlotScript_AIinit.cpp`](src/Script/DeconvPlotScript_AIinit.cpp) | 只读 `DeconvAnalysis_t0.root` + `DeConvInfo.root` → `DeconvPlots_t0.root` |
| 338t MAP-NNLS | [`TrackGuidedMAPNNLS_AIinit.cpp`](src/Script/MAPNNLS/TrackGuidedMAPNNLS_AIinit.cpp) | 读取普通 NNLS 候选、延迟及原波形，保存重建径迹和逐层电荷。 |

两个 run 的默认入口按顺序执行前五个脚本，也可通过 `analyze_run_t_AIinit.sh` 传入
`tracker|delay|nnls|align|plot|map` 单独重跑某一步。共用路径与物理参数集中在配置的
顶层 `deconvCommon` 块中，由 `DeconvInit_AIinit` 合并到各脚本配置。
[配对汇总、电荷＋扩散和串扰诊断](../analysis_t_AIinit/comparison/README.md)位于
`analysis_t_AIinit`，继续读取这里生成的结果文件。

## Tracker 径迹重建

[`TrackAnalysisScript.cpp`](src/Script/TrackAnalysisScript.cpp) 沿用 `analysis_t` 的
Tracker 重建、对齐和 QA 入口。只运行 Tracker 时，可用：

```bash
bash analysis_t_AIinit2/analyze_run_t_AIinit.sh 334 tracker
bash analysis_t_AIinit2/analyze_run_t_AIinit.sh 338 tracker
```

输出为 `result/study/334t_tracker/TrackInfo.root` 或 `result/study/338t_tracker/TrackInfo.root`，
包含 `Tracks`、`TrackerValidation` 和 Tracker 残差直方图。原实验记录见
[run334](../analysis_t/RUN334_T1.md) 和 [run338](../analysis_t/RUN338_T1.md)。

run338 的三台 Tracker 在聚类前只保留 `stripHits.time > 75 ns` 的条。这里的时间
是相对于 APV 首个采样点的 10% CFD 上升沿时间，阈值由各 Tracker 的
`WaveformProcessor.minTimeNs` 指定。两个 run 都在成簇后只保留
`cluster.maxAmp > 200 ADC`，即簇内至少一条的峰值严格超过 200 ADC，由
`ClusterBuilder.minMaxAmp` 指定。run334 未配置条时间下限。

## 运行全流程

从项目根目录执行，工具链与 `analysis_t` 相同，使用 CMake、ROOT 和 Eigen3。

```bash
bash analysis_t_AIinit2/analyze_run_t_AIinit.sh 334
bash analysis_t_AIinit2/analyze_run_t_AIinit.sh 338
```

配置仅保留 `config/config334_t.json` 和 `config/config338_t.json`。默认先由 Tracker
从原始波形重建参考径迹，再用本次生成的 `TrackInfo.root` 运行普通 NNLS。
采样间隔为 25 ns，`cuts.fit_point` 的顺序为
`[X, Y]`。原有整数写法表示两个方向使用同样的点数。

| Run | 响应矩阵 | X 拟合点数 | Y 拟合点数 |
| --- | --- | ---: | ---: |
| 334 | 九层回归矩阵 | 12 | 12 |
| 338 | 五层响应矩阵 | 7 | 7 |

表中是当前主流程配置和已保存 DUT 结果使用的窗口。此前 334t 的 12/15 点和
338t 的 7/15 点结果保存在 [换窗前归档](result/study/history/before_equal_xy_windows_2026-12-10/)。

`raw` 与 `analysis_t/raw` 一样链接到 `analysis/raw`。每次执行一组配置，输出写到
本目录下的 `result/334t/` 或
`result/338t/`。配置中的 `maxEvents: 0` 表示处理该组全部 Tracker 事件。
独立诊断和重建对照放在 `result/study/334t/` 或 `result/study/338t/`，
旧批次归档放在 `result/study/history/`。
旧对照配置及结果也可查阅 [analysis_t_AIinit](../analysis_t_AIinit/)。

## 计算与结果

先用塑闪时间和通道延迟校正波形，逐条用 Lawson–Hanson NNLS 求分层电荷，再用
分层电荷重心计算层位置。DUT 对齐、用分层位置协方差拟合径迹和残差定义沿用原实现。
位置残差在 DUT 局域 `z = 2.5 mm` 相对于 Tracker 计算，单位 mm。投影角残差单位 °。
残差摘要沿用同样本对齐和协方差标定口径。

- `TrackInfo.root` 保存本次重建的 Tracker 径迹和 QA。
- `DeconvDelay_t0.root` 保存定时标定（方向/逐条延迟表与 `scopeFileTiming`）。
- `DeConvInfo.root` 保存逐条电荷和候选 cluster。
- `DeconvAnalysis_t0.root` 保存选中 cluster、径迹、位置协方差和残差摘要与直方图。
- `DeconvPlots_t0.root` 保存汇总诊断画布与逐事例显示画布。

### 334t（22/22 点）与 338t（7/22 点）关闭逐条延迟 + 平台 `t1` 基准全量结果（2026-12-10）

复用 16:09 轮已重建的 `TrackInfo.root`。定时标定关闭逐条延迟（`usePerStripDelay: false`），
各方向全部 256 条统一使用前沿起跳公共延迟；塑闪 `t1` 改为按 `scope_file_index` 连续零点平台
合并计算 `0.5 * (p01 + p99)` 基准（334 为 4 段、338 为 3 段），并剔除 `|t1 - mid| > 13.5 ns`
的极少数异常点（334 剔除 9 条、338 剔除 15 条）。上一轮结果已归档至
[关闭逐条延迟与平台 t1 修正前归档](result/study/history/before_t1_plateau_and_uniform_delay_2026-12-10/)。

- 公共延迟 X/Y：334t 为 `84.015 / 81.575 ns`，338t 为 `77.072 / 77.993 ns`。
- 精对齐 DUT 全局 `z`：334t 为 `324.777 mm`，338t 为 `321.296 mm`。

| Run | 方向 | 有效 DUT 径迹 | 位置标准差 [μm] | 位置 Gaussian σ [μm] | 角度标准差 [°] | 角度 Gaussian σ [°] |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 334 | X | 7839 | 112.45 | 75.19 ± 1.20 | 2.409 | 1.125 ± 0.019 |
| 334 | Y | 7868 | 104.26 | 71.72 ± 0.92 | 2.528 | 1.742 ± 0.026 |
| 338 | X | 9189 | 75.43 | 53.50 ± 0.70 | 2.042 | 1.302 ± 0.020 |
| 338 | Y | 9232 | 96.04 | 68.06 ± 0.94 | 2.337 | 1.594 ± 0.021 |

相比归档的 16:09 结果，338t Y 的位置标准差从 `108.73` 降至 `96.04 μm`（Gaussian σ 从 `78.71` 降至 `68.06 μm`），
334t Y 从 `109.28` 降至 `104.26 μm`（Gaussian σ 从 `80.18` 降至 `71.72 μm`）。
已从 `selectedClusters` 独立复算四个方向的位置和角度标准差，与 `resolution` 树最大绝对差小于 `1e-12`；
已核对 `DeconvDelay_t0.root` 中 X/Y 256 条 `delayMap` 与各自 `directionDelay` 完全一致，以及
`DeconvPlots_t0.root` 中全部汇总画布正常生成。

同口径下的 338t 全量 MAP-NNLS（7/8 点窗口，共 138,160 行全部有效，产物保存于
[`result/study/338t/TrackGuidedMAPNNLS_t1plateau_uniform_AIinit.root`](result/study/338t/TrackGuidedMAPNNLS_t1plateau_uniform_AIinit.root)，
比较日志见 [`map_nnls_comparison_t1plateau_uniform.log`](result/study/338t/map_nnls_comparison_t1plateau_uniform.log)）：
- **X ValCov**（配对 4,595 条，`lambda=0.10`）：位置 Gaussian σ `52.89 → 45.07 μm`，角度标准差 `2.080 → 1.907°`，角度 Gaussian σ `1.255 → 1.229°`（位置标准差 `75.49 → 82.07 μm`）。
- **Y ValCov**（配对 4,616 条，`lambda=0.01`）：位置 Gaussian σ `67.64 → 65.82 μm`，位置标准差 `97.21 → 109.49 μm`，角度 Gaussian σ `1.480 → 1.573°`。
- **X / Y WLS**（配对 9,189 / 9,232 条，`lambda=0.01`）：位置 Gaussian σ 分别为 `53.50 → 47.56 μm`、`68.06 → 63.11 μm`。

### 334t 12/12 点和 338t 7/7 点全量结果（2026-12-10）

复用现有的全部 13,740 和 12,666 条 Tracker 径迹。保持原筛选、响应矩阵、25 ns 采样间隔
和局部参考深度 2.5 mm，重新运行 DUT 定时、普通 NNLS、选簇、协方差对齐和残差输出。
两个 run 的精对齐均在第 7 轮收敛，分别有 8,166 和 9,633 个事例通过双向选簇。

| Run | 方向 | 有效 DUT 径迹 | 位置标准差 [μm] | 位置 Gaussian σ [μm] | 角度标准差 [°] | 角度 Gaussian σ [°] |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 334 | X | 8120 | 121.29 | 76.06 | 2.7573 | 2.0456 |
| 334 | Y | 8156 | 115.80 | 86.12 | 2.5875 | 1.7801 |
| 338 | X | 9553 | 84.27 | 62.70 | 2.1242 | 1.3820 |
| 338 | Y | 9618 | 122.32 | 92.54 | 2.5288 | 1.7351 |

同事例配对后，334t 的 8,132 条 Y 径迹位置标准差从 115.19 到 115.32 μm，角度标准差从
2.622 到 2.582°。338t 的 9,541 条 Y 径迹位置标准差从 116.32 到 119.59 μm，角度标准差
从 2.538 到 2.448°。两个 run 的 X 延迟表和逐事例 X 候选簇的分层电荷保持一致，
最终的 X 统计也会受双向选簇和 DUT 对齐影响。

已逐事例复算位置和角度标准差，与 `resolution` 树相差小于 `1e-12`（按 mm 或 °）。
Tracker 文件和换窗前归档通过 SHA-256 核对。运行日志保留隔离运行时的路径，正式
结果见 [334t](result/334t/) 和 [338t](result/338t/)。

## run338 径迹引导 MAP-NNLS

迁移 `analysis_t_AIinit/src/ExpIterativeTrack_AIinit.cpp` 的方案 B。入口位于
[`src/Script/MAPNNLS/TrackGuidedMAPNNLS_AIinit.cpp`](src/Script/MAPNNLS/TrackGuidedMAPNNLS_AIinit.cpp)，
从当前 run338 的普通 NNLS 结果读取有效且无坏道标记的径迹。
`maxTracksPerDirection: 0` 表示读取两个方向的全部合格记录，正整数用于限制每方向的记录数。
读取已保存的逐条延迟、scope 文件时间中位数、五层响应和原始波形，沿用
25 ns 采样间隔、局部参考深度 2.5 mm 和既有 Tracker 选样。MAP 的 `fit_point`
按 `[X, Y]` 取校正后波形和响应的前 7/8 点，缺省时使用普通 NNLS 的窗口点数。
响应矩阵各列按旧法归一化。普通 NNLS 的径迹提供初值和配对基准，MAP 在普通电荷重心条
附近分别取 X ±2、Y ±4 条。下方已保存的 MAP 对照基于归档中的普通 NNLS 7/15 点结果，
当前主流程的普通 NNLS 为 7/7 点。需要用当前主流程重新生成 MAP 时，在配置里指定新的
MAP 输出文件名以保留已有研究结果。

逐条求非负层电荷，对每层加入 `lambda * ((条位置 - 当前径迹层位置)/0.35 mm)^2 * q^2`。
随后以层电荷为权重更新直线。沿用旧版活动集、`1e-9` 对角项和
`lambda = 0, 0.01, 0.02, 0.05, 0.10`。零权重执行 1 轮，非零权重执行 5 轮。
Tracker 参考径迹用于残差评价，也用于 ValCov 分支的前半样本标定。ValCov 沿用
完整层、各层绝对残差小于 1 mm、完整样本数大于层数加 10、对角加
`1e-6 mm²` 的旧条件，在每方向后半样本上与普通 NNLS 配对。两种拟合使用同一份
既有 DUT 对齐和普通 NNLS 候选，前后半只针对 MAP 的层位置协方差。

单独运行和比较的入口如下。输出写入 `result/study/338t/`。

```bash
bash analysis_t_AIinit2/analyze_run_t_AIinit.sh 338 map
root -l -b -q 'analysis_t_AIinit/comparison/CompareMAPNNLS_AIinit.C("analysis_t_AIinit2/result/study/338t/TrackGuidedMAPNNLSWithCharge_AIinit.root","analysis_t_AIinit2/result/study/338t/MAPNNLSComparisonWithCharge_AIinit.root")'
```

现行 `TrackGuidedMAPNNLSWithCharge_AIinit.root` 的 `reconstruction` 保存事例号、方向、
普通 NNLS 初值、重建位置和斜率、各层位置及总电荷、更新次数及有效性。
比较文件的 `summary` 汇总同事例位置和角度残差的 (N-1) 样本标准差。历史 7/8 和
7/15 点输出以 `TrackGuidedMAPNNLS_AIinit.root` 命名。

### 7/8 点全量配对（2026-12-10）

Y 从 15 点缩到前 8 点，X 仍取前 7 点。继续使用 X 9,505 条、Y 9,568 条普通 NNLS
合格记录，ValCov 后半配对数分别为 4,753 和 4,784。Y 的 ValCov 前半在
`lambda=0.02` 时有 4,623 条通过完整层标定条件，在 `lambda=0.10` 时有 4,658 条。

| Y 拟合 | lambda | 位置标准差，普通 NNLS / MAP 15 点 / MAP 8 点 [μm] | 角度标准差，普通 NNLS / MAP 15 点 / MAP 8 点 [°] |
| --- | ---: | ---: | ---: |
| WLS | 0.01 | 117.83 / 126.39 / 123.98 | 2.578 / 2.655 / 2.638 |
| ValCov | 0.02 | 118.09 / 130.75 / 128.59 | 2.532 / 2.866 / 2.843 |
| ValCov | 0.10 | 118.09 / 131.06 / 130.08 | 2.532 / 3.035 / 3.028 |

Y 的两种拟合在全部权重下缩小了位置标准差，角度标准差随权重而变。两项标准差在
全部权重下仍高于普通 NNLS。同一批 ValCov 事例在 `lambda=0.02` 时，普通 NNLS、
MAP 15 点和 MAP 8 点的位置峰 Gaussian σ 分别为 86.77、84.35、83.81 μm，
角度峰 Gaussian σ 为 1.702、1.706、1.698°。位置残差距各自均值超过 0.2 mm 的比例
为 7.63%、8.78%、8.11%。在 `lambda=0.10` 时，Y 的角度峰从 15 点的 1.681° 变宽到
8 点的 1.993°。峰宽用普通 NNLS 流程的两步高斯拟合计算。

核对全部 143,050 行和 20 组比较，所有事例有效并完成预期迭代。新旧窗口的配对事例、
初始径迹和参考参数一致，X 的 71,290 行数值一致。复算标准差最大绝对差小于
`7e-15`（按 mm 或 ° 比较），输入 Tracker、定时及普通 NNLS 文件的 SHA-256 一致。
五个权重的统计见 [7/8 点比较日志](result/study/338t/map_nnls_comparison_full.log)。

### 7/15 点全量配对（2026-12-10）

输入使用全部已有的普通 NNLS 合格记录，X 9,505 条、Y 9,568 条。层电荷加权直线
（WLS）评估全部输入。ValCov 按原顺序用前半标定、后半评估，配对数为 X 4,753、
Y 4,784。在 `lambda=0.10` 时，前半通过完整层标定条件的事例数为 X 4,664、Y 4,619。

| 分支 | 方向 | lambda | 位置标准差，普通 NNLS → MAP [μm] | 角度标准差，普通 NNLS → MAP [°] |
| --- | --- | ---: | ---: | ---: |
| ValCov | X | 0.10 | 82.47 → 86.28 | 2.109 → 1.921 |
| ValCov | Y | 0.10 | 118.09 → 131.06 | 2.532 → 3.035 |
| WLS | X | 0.02 | 83.86 → 92.17 | 2.108 → 2.029 |
| WLS | Y | 0.02 | 117.83 → 126.37 | 2.578 → 2.679 |

全量扫过的权重在两种拟合中均未缩小相对普通 NNLS 的位置标准差。X 在 ValCov
`lambda=0.10` 时角度标准差降低约 9%，此前 200 条小样本中的 X 位置改善未复现。
逐事例核对 143,050 行重建输出和 20 组比较，所有事例完成预期迭代。普通 NNLS 初值
及参考参数与输入文件完全一致，复算残差标准差最大绝对差小于 `7e-15`。
原 Tracker、定时和普通 NNLS 文件的 SHA-256 一致。全量扫描的数值见
[7/15 点比较日志](result/study/history/map_nnls_y15_2026-12-10/338t/map_nnls_comparison_full.log)。

### 200 条小样本对照

此前每方向取前 200 条的试跑共核对 3000 行，普通 NNLS 初值和参考参数均与原结果按事例号一致，
独立复算标准差的最大绝对差小于 `1e-15`。所有事例完成预期迭代。
ValCov 在 `lambda=0.10` 时两方向各用 98 条完整层事例标定。
X 的位置标准差从 75.09 降到 71.47 μm，角度从 2.542 降到 2.015°。
Y 的位置从 107.91 降到 106.84 μm，角度从 2.594 升到 3.321°。
层电荷加权直线分支的 X 角度宽度收窄，位置宽度增加。其他权重见比较日志。
小样本数据和日志见 [200 条试跑归档](result/study/history/map_nnls_200_2026-12-10/338t/)。

## 两个 run 采用 Tracker cluster 峰值 cut 的全量结果（2026-12-10）

run334 和 run338 分别扫描全部 19,300、17,581 条原始记录。两组的三台 Tracker
成簇后均应用 `cluster.maxAmp > 200 ADC`。run338 还沿用聚类前的
`stripHits.time > 75 ns`，run334 未启用该时间条件。用本次生成的 Tracker 径迹
运行普通 NNLS，run334 的 X/Y 窗口为 12/15 点，run338 为 7/15 点，间隔均为 25 ns。
DUT 精对齐分别在第 6、5 轮收敛。X/Y 公共延迟为 84.195/81.804 ns 和 77.199/78.296 ns。

| Run | Tracker 对齐单命中事例 | 保存的 Tracker 径迹 | 方向 | 有效 DUT 径迹 | 位置标准差 [μm] | 位置 Gaussian σ [μm] | 角度标准差 [°] | 角度 Gaussian σ [°] |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 334 | 11587 | 13740 | X | 8109 | 121.08 | 75.36 ± 1.16 | 2.7430 | 2.0389 ± 0.0360 |
| 334 | 11587 | 13740 | Y | 8144 | 115.70 | 84.19 ± 1.21 | 2.6378 | 1.8554 ± 0.0266 |
| 338 | 10169 | 12666 | X | 9505 | 83.86 | 61.89 ± 0.73 | 2.1078 | 1.3888 ± 0.0206 |
| 338 | 10169 | 12666 | Y | 9568 | 117.83 | 87.25 ± 1.13 | 2.5778 | 1.7220 ± 0.0224 |

逐条核对了两组 `TrackerValidation` 中分别保存的 92,973、86,423 个 cluster，
最小 `maxAmp` 均为 201 ADC，最终选中的 cluster 下标全部有效。run338 的条时间均
大于 75 ns。NNLS 候选树引用的参考径迹均与同次运行的 `TrackInfo.root` 一致，
有效径迹数和残差摘要复算通过。结果和日志见归档的
[run334](result/study/history/before_equal_xy_windows_2026-12-10/334t/) 和
[run338](result/study/history/before_equal_xy_windows_2026-12-10/338t/)。

## run338 采用 Tracker 时间 cut 的全量对照（2026-12-10）

run338 从全部 17,581 条原始记录重建 Tracker。三台 Tracker 在聚类前应用
`stripHits.time > 75 ns`，用于对齐的单命中事例为 2,371 条，最终保存 14,773 条
参考径迹。普通 NNLS 读取同一次运行的 `TrackInfo.root`，使用五层响应和 X/Y
前 7/15 个 25 ns 采样点。方向定时用平均波形前沿，X/Y 公共延迟为
77.242/78.325 ns，DUT 精对齐在第 5 轮收敛。
本节结果生成时尚未加入 Tracker 的 200 ADC cluster 峰值 cut。

| 方向 | 有效径迹 | 位置标准差 [μm] | 位置 Gaussian σ [μm] | 角度标准差 [°] | 角度 Gaussian σ [°] |
| --- | ---: | ---: | ---: | ---: | ---: |
| X | 10971 | 96.85 | 71.74 ± 0.78 | 2.1642 | 1.3870 ± 0.0195 |
| Y | 11033 | 125.56 | 88.99 ± 1.09 | 2.5010 | 1.6895 ± 0.0210 |

逐条核对了 `TrackerValidation` 保存的 277,140 个条命中，最早的时间是 75.0043 ns。
候选树中 14,188 条参考径迹与本次生成的 Tracker 文件逐事例一致。有效径迹数和
全分布残差复算通过。产物和日志保存在
[run338 峰值 cut 前的归档](result/study/history/before_tracker_amp200_2026-12-10/338t/)。
两项配置同时改变，本节与上一版的差异包含 Tracker 时间 cut、NNLS 窗口和重新对齐的影响。

## run334 全量结果及 run338 时间 cut 前的全量结果（2026-12-10）

使用两份主配置从全部原始记录重建 Tracker，然后在同一输出目录运行普通 NNLS。
run334 从 19,300 条原始记录保存 15,902 条 Tracker 径迹，使用 12/15 点和九层响应。
run338 从 17,581 条原始记录保存 15,290 条 Tracker 径迹，当时使用 8/15 点和五层响应。
本次 DUT 使用更新后的初始位置，两个 run 的精对齐均在第 6 轮收敛。
平均波形前沿标定的 X/Y 公共延迟分别为 84.28/81.75 ns 和 77.29/78.42 ns。

| Run | 方向 | 有效径迹 | 位置标准差 [μm] | 位置 Gaussian σ [μm] | 角度标准差 [°] | 角度 Gaussian σ [°] |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 334 | X | 9213 | 117.45 | 77.13 | 2.7410 | 2.0853 |
| 334 | Y | 9248 | 113.79 | 80.51 | 2.5372 | 1.8004 |
| 338 | X | 11269 | 115.28 | 89.69 | 2.2479 | 1.4403 |
| 338 | Y | 11301 | 132.38 | 88.11 | 2.5308 | 1.6973 |

已按事例号核对候选树中引用的 Tracker 参数，全部与本次生成的同目录
`TrackInfo.root` 一致。有效径迹数以及残差均值和标准差已从
`selectedClusters` 复算，最大绝对差小于 `4e-15`（位置单位 mm，角度单位 °）。
四个方向的位置和角度高斯拟合均有效。结果见
[run334 峰值 cut 前的归档](result/study/history/before_tracker_amp200_2026-12-10/334t/) 和
[run338 时间 cut 前的归档](result/study/history/before_tracker_time75_2026-12-10/338t/)。

## 使用已有 Tracker 径迹的历史结果（2026-12-10）

此轮从原 `analysis_t_AIinit` 的 `334t_full_bugfix`、`338t_nnls` 读取已有
`TrackInfo.root`。run334 输入 15,575 条，使用九层回归响应，X/Y 拟合点数为
12/15。run338 输入 15,290 条，使用五层响应，X/Y 拟合点数为 8/15。
两组塑闪时间均按 scope 文件减中位数，
方向绝对延迟采用平均波形前沿拟合，延迟 X/Y 分别为 84.25/81.61 ns 和
77.29/78.42 ns。两组 DUT 精对齐均在 6 轮后收敛，四个方向的位置和角度高斯拟合有效。

| Run | 方向 | 有效径迹 | 位置标准差 [μm] | 位置 Gaussian σ [μm] | 角度标准差 [°] | 角度 Gaussian σ [°] |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 334 | X | 8815 | 119.70 | 73.30 ± 1.11 | 2.7559 | 2.0646 ± 0.0372 |
| 334 | Y | 8847 | 112.57 | 78.95 ± 1.04 | 2.6075 | 1.7909 ± 0.0241 |
| 338 | X | 11269 | 115.32 | 89.45 ± 1.01 | 2.2479 | 1.4217 ± 0.0197 |
| 338 | Y | 11305 | 132.58 | 88.83 ± 1.09 | 2.5307 | 1.6923 ± 0.0216 |

有效径迹数和全分布均值、标准差已从 `selectedClusters` 独立复算，最大绝对差
小于 `6e-15`（位置单位 mm，角度单位 °）。产物和 `run.log` 归档于
[`result/study/history/previous_tracker_2026-12-10/`](result/study/history/previous_tracker_2026-12-10/)。
表中的宽度为相对于外部 Tracker 的残差，采用同样本对齐和标定。

这批结果生成时，两个 run 的 DUT 初始位置均为 `[-0.37161, -0.7658, 349.0] mm`。
当前配置已将各自保存的精对齐位置写回 DUT 的初始 `position`，作为下次对齐的起点。
旋转角仍采用原配置，本节结果来自更新前的运行。

## 迁移核对

Tracker 使用 run334、run338 各前 400 条原始记录和原 pedestal 树，与
`analysis_t` 的入口对照。分别保存 347、365 条径迹，事件号、径迹参数、`t0`、
验证命中位置和残差在 `1e-10` 绝对容差下通过，已比较的有限数值最大绝对差为 0。
`TrackerValidation.clusterIndices` 使用本目录已有的 `Planar` 原始 cluster 下标。
分别有 920、955 条索引记录与旧结果不同，新索引回查的 cluster 位置均与保存的命中位置一致。

Release 构建通过。此前两套 22 点主配置和 run338 的 7 点对照各用前 400 条 Tracker 记录，在临时目录与
`analysis_t_AIinit` 的普通 NNLS 入口对照。逐条延迟和电荷、选中 cluster、层点 mask、
对齐、位置协方差、径迹和残差摘要在 `1e-10` 绝对容差下通过，有限值最大绝对差为 0。
run338 的 22 点主配置在这批小样本上，两边的 Y 角残差高斯拟合均无效。
其余配置核对了输入路径。本轮未运行全量样本，验证时关闭逐事例画布输出。

在 run334 的历史双向 12 点对照中，以同一份原始波形、九层回归矩阵和前 400 条 Tracker
记录，对照原 22 点窗口，沿用各自重算定时、对齐及协方差的现有流程。两组均完成，
逐条延迟的最大绝对差为 0 ns。12 点和 22 点的有效径迹数分别为 X/Y
235/236 和 230/231，共同有效数为 230/231。位置残差标准差分别为 X/Y
112.6/96.4 μm 和 115.4/124.1 μm。分别拟合的 DUT 全局 z 为 328.491 mm 和
335.633 mm。这是配置和流程的小样本验证，正式比较窗口需用同一参考几何和配对样本。

方向点数配置在临时目录验证。run334 使用前 400 条 Tracker 记录，run338 使用前
1200 条 Tracker 记录，均完成反卷积与径迹分析，并从保存的 X/Y 波形确认各自的
点数和 25 ns 间隔。run338 前 400 条的初次试跑在 DUT 六参数精对齐阶段返回
Minuit 状态 3，随后沿用原求解条件，换用前 1200 条记录完成。两组的 Tracker
模式另用各自前 400 条原始记录验证，均由相同的主 JSON 单独生成 `TrackInfo.root`。
未运行全量。

run338 的 Tracker 时间 cut 用同一批前 1200 条原始记录对照验证，保留原 pedestal
和其他条件。启用前后分别保存 1083 和 1037 条参考径迹，用于 Tracker 对齐的单命中
事例分别为 94 和 160 条。启用后，`TrackerValidation` 保存的三台 Tracker 条命中
时间均严格大于 75 ns，保存的 cluster 时间和 `Tracks.t0` 也满足该下限。

run338 的 Tracker 峰值 cut 用同一批前 1200 条原始记录验证，两组均启用
`time > 75 ns`。加入 `cluster.maxAmp > 200 ADC` 后，Tracker 对齐的单命中
事例从 160 增至 686，保存的参考径迹从 1037 降至 837。逐条核对了
`TrackerValidation` 中的 5600 个 cluster 和最终选中的 cluster 下标，
保存的最小 `maxAmp` 为 201 ADC，条时间均仍大于 75 ns。全量验证见本页最新结果。
