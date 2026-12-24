# DLC560 原始电流模拟

在本目录执行，路径相对本目录。C++17、CMake、ROOT、Garfield++（含 GarfieldRandom）、OpenMP、nlohmann/json。先加载 ROOT 和 Garfield++ 环境。当前 0.5 ns 主流程源码（`microtpc_raw_AIinit.C`、`microtpc_sample_AIinit.C`、`microtpc_simulation_AIinit.C` 与 `sim_config.h`）统一遵循 [coding_style.md](../coding_style.md)（默认单位 `mm`/`ns`/`deg`/`fC`，调 Garfield++ 时统一经 `sim_config::mm_to_cm` / `cm_to_mm` 换算）；辅助与历史 5 ns 工具源码放 [tools](tools/)，ROOT 宏及抽库工具放 [macro](macro/)。运行前选新输出路径。

## 从现有库取两条径迹和两个单电子

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
build/track config/track_AIinit.json
build/template --z-uniform config/template_AIinit.json ../data/sim/track/events.root 0
root -l -b -q '../analysis/sim/diagnostics/MCtrue.C("../data/sim/track/events.root","../data/sim/track/MCtrue.root")'
```

[track](microtpc_simulation_AIinit.C) 写正常入射的 `../data/sim/track/events.root`。[template](microtpc_sample_AIinit.C) 核对其中场图、气体、几何和 25 ns 分层元数据，层内均匀抽 z，输出 `../data/sim/template/tier0.root`。去掉 --z-uniform 用层中心。MCtrue 已迁至 [analysis/sim/diagnostics/MCtrue.C](../analysis/sim/diagnostics/MCtrue.C)，用初级电子真值做分层诊断。

[500 V 规范库](../data/sim/sample_library_dlc560_500v.root) 可用 `RAW_SAMPLE_LIBRARY` 指定（250 V 规范库为 `../data/sim/sample_library_dlc560_250v.root`，可用 `RAW_SAMPLE_LIBRARY_250` 指定）。10×10 个 region（`t_region_<ix>_<iy>`），位置单位 `mm`，八路原极性电流（`vec_sig_*`），0.5 ns × 1400，单位 fC/ns。每电子一次随机抽取，按相位映射、分数时移并叠加，一阶 τ=50 ns 整形后每 25 ns 采一次，共 28 点，单位 fC。ADC 前按双精度累加，写原电流时转 float。

```bash
export ROOT_INCLUDE_PATH="$GARFIELD_INSTALL/include:${ROOT_INCLUDE_PATH:-}"
root -l -b -q 'macro/avalanche_library_AIinit.C(0.60,0.60,0.40)'
root -l -b -q 'macro/raw_sample_AIinit.C(0,0,42)'
root -l -b -q '../analysis/common/StripCurrentShape_AIinit.C()'
```

依次查询坐标与条距（mm）、抽取一条、整形单位电荷脉冲。编译程序直接包含 `macro/` 下的抽库宏；全库均值已迁至 [analysis/sim/build_template/sampleLibraryMeanWaveforms.C](../analysis/sim/build_template/sampleLibraryMeanWaveforms.C)。

## 250 V 漂移场

```bash
export RAW_SAMPLE_LIBRARY_250=/data/samplelibrary_avalanche_drift250.root
build/track config/track_drift250_AIinit.json
build/template --z-uniform config/template_drift250_AIinit.json ../data/sim/track_drift250/events.root 0
```

250 V 库默认位于 `../data/sim/sample_library_dlc560_250v.root`（亦可用 `RAW_SAMPLE_LIBRARY_250` 指定），要求同格式、同时间轴和 `mm` 格点，且 `TNamed field_file` 的文件名为 `dlc560_drift250.txt`，严禁与 500 V 库混用。配置沿用 X0 Y20°，层界由此场下的 track 计算。

## 雪崩与模板

[雪崩入口](microtpc_raw_AIinit.C) 用 microTPC5mmsmall_dlc 的场图、网格、气体、八路权重场及根目录离子迁移率表，输出规范化的 `mm` 单位三棵树（`t_wave`/`t_avalanche`/`t_init`）。单次示例为 `build/microtpc_raw_AIinit --run-id 0 --events 1 --output ../data/sim/test.root`，250 V 另加 `--field-file dlc560_drift250.txt`。历史 `cm` 单位分片可用 `macro/convert_raw_avalanche_shards_AIinit.C` 无损另存为 `mm` 单位规范分片；备齐 1000 片后用 `root -l -b -q 'macro/build_sample_library_AIinit.C("../data/sim/avalanche/dlc560_500v_raw_mm","../data/sim/sample_library_dlc560_500v.root")'` 建库（要求 `|z0 − 0.10 mm| ≤ 10⁻⁵ mm`）。

## 逐条电流矩阵与标定

现用 [40 μm 四倍统计矩阵](../data/template/raw_current_40um_AIinit.root) 与 [中心条及 A5 标定](../data/template/a5_AIinit.root) 统一存放于 `data/template/`，直接供分析读取。建表宏已迁至 [analysis/sim/build_template/](../analysis/sim/build_template/)，公共整形与层界宏已迁至 [analysis/common/](../analysis/common/)。以下命令从仓库根目录执行，须使用新输出名，已有文件不会被覆盖。

```bash
root -l -b -q 'analysis/sim/build_template/garfield_strip_raw_current_AIinit.C(40,"data/template/repeat.root")'
root -l -b -q 'analysis/sim/build_template/garfield_strip_a5_AIinit.C("data/sim/raw_adc_full_AIinit","data/template/repeat_a5.root")'
```

输入均为 template --z-uniform 生成的 tierL/partPP/tierL.root。两宏共用 [TemplateLayerEdges_AIinit](../analysis/common/TemplateLayerEdges_AIinit.C) 中的标准场层界（mm），分析直接读取各 ROOT 树的 z 分支，检查连续性、等分及标定一致性。各层分 5 个 z 子桶，波形 1400 点、0.5 ns 间隔。

- [交点建表](../analysis/sim/build_template/garfield_strip_raw_current_AIinit.C) 默认从 `data/sim/raw_adc_full_AIinit` 取原 25 片，另从 `data/sim/raw_adc_supplement_AIinit` 取补 75 片。需各片 config.json 和 OpenSSL。按指定层逐片检查文件、配置、ROOT 元数据、种子唯一性、10000 条尝试与成功事件对应、时轴和重复坐标分片。参数依次为格宽（20、40、80、800 μm）、输出、层数、原目录、补片目录、仅原片。默认写 `data/template/raw_current_格宽um_AIinit.root`，仅原片在 um 后加 `_25`。
- templates 树每层一条。对有效电子的两轴交点要求两轴 |Δu| 均小于 0.4 mm。按方向、子桶、物理 ix、iy 累计 count、shared_count、sum_ne、sum_f、sum_f_ne。测量轴权重 f=1−|Δu|/0.4 仅用于分母。current_sum 为原极性 ΣI，current 为 ΣI/Σ(f·ne)，单位 fC/ns/电子。分析端按需调用 [ShapeStripCurrent](../analysis/common/StripCurrentShape_AIinit.C) 整形，位置相关重建用 25…675 ns 共 27 点，Y 反号。
- [中心条及 A5](../analysis/sim/build_template/garfield_strip_a5_AIinit.C) 仅用原 25 片，默认写 `data/template/a5_AIinit.root`。calibration 每层一条，z[6] 为层内边界。global[2][1400] 以物理条 2 的 ΣI/Σne 提供盲重建初值标定，不能从重复共享条的交点表反推。a5[2][5][8][5][1400] 用于对照，按方向、子桶、测量轴 8 格、正交轴 X 5 格或 Y 4 格、时间排列。缺失局部通道分子按零，分母仍计 Σ(f·ne)。两分支均为 fC/ns/电子，Y 已反号，未整形。

复建需另备单电子分片。正式原片目录 tierL/partPP 各 5 片 × 10000 次，径迹 y角度/partPP 各 10 片 × 1000 条。组 j=0…4 为五层，5…9 为 X0 Y0…40° 步长 10°、φ=90°、uniform、无 δ。每片保存 config.json，runid=P、seed=420000+10000j+P，程序给单电子再加 1009L。建表无需验证文件。若另需径迹诊断汇总，用 `/usr/bin/time -f 'wall=%e rss=%M'` 将各片两路输出写入 run.log，再运行以下命令。见[历史核验](HISTORY.md)。

```bash
set -o pipefail
root -l -b -q '../analysis/sim/diagnostics/verify_AIinit.C("DIR","tracks")' 2>DIR/tracks_diagnostics.txt | root -l -b -q '../analysis/sim/diagnostics/summary_AIinit.C("DIR","tracks")' >DIR/tracks_summary.txt
```

## 其他入口和参考配置（源码位于 [tools/](tools/)）

- [原始配置](config/reference/original/) 与 [DLC560 配置](config/reference/dlc560/) 保留旧条件和注释，路径从本目录解析。5 ns、矩形库、分析配置和分片参数仅供对应格式参考。当前 0.5 ns 使用 config 根目录四个示例。
- `build/experiment config/reference/original/experiment_apv25.jsonc` 生成实验分层元数据，另有 experiment_apv25_250v.jsonc。两者使用 microTPC5mmone 的 field.txt 或 field250.txt。
- `build/microTPCsimulationxray --events 1 --sample-library /data/samplelibrarysmall.root --output result/xray.root` 使用 5 ns 原始库，叠加后整形。Ar95 时指定 `--gas-file Ar_95_ic4h10_5.gas` 和匹配库。
- `build/microTPC_xray_AIinit config/reference/dlc560/xray_cf4_8kev_AIinit.jsonc /data/shaped.root 8000` 要求含 5 ns 原始与整形分支的库。Ar95 另有 xray_ar95_8kev_AIinit.jsonc。运行前按需缩小 nEvents。两套旧库均需自备。
- `build/microTPCsimulationtime result/xray.root result/time.root 25 42` 只用于同网格嵌套 waveforms 与 waveforms_conv，按事例统一时移。不能直接用于扁平 0.5 ns 电流及 25 ns ADC。
- `build/gas --help` 查看生成 Ar95/iC4H10 5% 气体表的入口。现有气体文件可直接使用。
