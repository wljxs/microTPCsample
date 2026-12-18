# 模拟分析

本目录处理模拟波形、电荷和microTPC径迹。所有命令从项目根目录运行；原始模拟输入保留在 `simulation/result/`、`comsolunit2/result/` 等原位置。

## 项目结构

```text
analysis_simulation/
├── README.md                  # 项目导航、默认约定与运行入口
├── record/                    # 结果索引、研究记录与代码变更
├── Script/                    # 组织运行流程的脚本
├── config/microtpc/
│   ├── track/                 # 径迹配置；scan按是否含delta电子归类
│   ├── charge/                # 电荷配置及study研究配置
│   └── simulation/            # 模拟生成配置，按是否含delta电子归类
├── macro/
│   ├── README.md
│   ├── microtpc/
│   │   ├── README.md
│   │   ├── track/
│   │   │   ├── track_analysis.C                 # 层位置重建和径迹拟合
│   │   │   ├── track_draw.C                     # 径迹结果统计与绘图
│   │   │   ├── comparison_draw.C                # 电子学和入射条件比较
│   │   │   ├── garfield_position_phase.C        # 位置残差与条内相位研究
│   │   │   └── README.md
│   │   └── charge/
│   │       ├── garfield_total_charge_analysis.C # 总波形五层电荷重建
│   │       ├── garfield_strip_charge_analysis.C # 各条独立重建后逐层求和
│   │       ├── garfield_charge_draw.C           # 电荷谱、残差、积分和峰值对比
│   │       ├── garfield_comparison.C            # 不同分析条件比较
│   │       ├── garfield_comparison_test.C       # 直入射与双20°比较
│   │       ├── study/
│   │       │   ├── garfield_charge_mean_comparison.C       # 扣波形均值前后比较
│   │       │   ├── garfield_charge_xy_combination_study.C  # X/Y电荷组合
│   │       │   └── test/
│   │       │       ├── garfield_strip_response_diagnostic.C # 中心条/邻条与求解顺序
│   │       │       ├── garfield_fixed_matrix_diagnostic.py  # 固定矩阵及非负约束
│   │       │       └── README.md
│   │       └── README.md
│   ├── shaper/
│   │   └── study_shaper_covariance.C            # 整形、采样与电荷协方差
│   ├── waveform/
│   │   ├── waveform_truth_covariance.C         # 初级电离电子真值波形残差
│   │   ├── waveform_avalanche_covariance.C     # 雪崩电子真值波形残差
│   │   └── strip_waveform_residual_mean.C      # 逐条波形预测残差均值
│   ├── decorrelation/
│   │   ├── study_linear_decorrelation.C        # 线性左逆与去相关研究
│   │   └── study_decorrelation_tracks.C        # 去相关方法的径迹验证
│   ├── comparison/
│   │   └── compare_single.C                    # 单条独立读出几何比较
│   └── toy/
│       ├── Covproduce.C                        # 构造相关层误差并拟合径迹
│       └── poisson5_independent.C              # 独立泊松变量的相关性检查
├── pubilc/                    # 现有共享头文件，保留当前目录拼写
└── result/                    # ROOT结果；单条件按角度/成形时间/采样间隔归类
```

- [径迹入口与输入要求](macro/microtpc/track/README.md)、[电荷入口与输入要求](macro/microtpc/charge/track/README.md)。
- [径迹结果记录](record/track_results.md)、[电荷结果记录](record/charge_results.md)、[代码变更](record/code_changes.md)。
- [共享函数](pubilc/README.md)、[运行脚本](Script/README.md)、[配置分类](config/microtpc/README.md)。
- 位置相位研究放在track内；当前整理未把修正应用到径迹主流程。
- 结果主要保存到ROOT文件，仅保存总画布及必要数据树、矩阵，不输出PNG/PDF。
  结果目录后缀 `_strip` 表示逐条重建后相加，`_total` 表示先合并波形再重建，不表示是否画总电荷。

## 配置与结果的条件层级

单条件分析的配置和结果均按“角度 → 成形时间 → 采样间隔”保存，原文件名保留：

```text
config/microtpc/track/scan/without_delta/
└── inclined_x25_y0/
    └── tau50ns/
        └── dt25ns/
            └── inclined_x25_y0_native_n1_tau50_25ns.json
result/microtpc/track_analysis_simple/
├── comparison.root                 # 跨条件比较
└── inclined_x25_y0/
    └── tau50ns/
        └── dt25ns/
            ├── inclined_x25_y0_native_n1_tau50_25ns.root
            └── inclined_x25_y0_native_n1_tau50_25ns_draw.root
```

`normal`为直入射，`tau`和`dt`的单位均为ns。含delta径迹、电荷研究、位置相位及单条件shaper结果采用相同层级。
电荷研究先保留original/corrected，再分角度和时间；比较宏递归读取条件目录。
跨条件总图、联合诊断留在研究目录顶层；未整形的原始输入及模拟生成配置不添加电子学时间目录。

## 新代码与默认验证约定

- AI初次新增、尚未经用户确认的代码文件，在扩展名前加 `_AIinit`，ROOT入口函数与文件名一致；
  例如 `garfield_charge_analysis_AIinit.C`。有 `_single` 等用途后缀时，`_AIinit` 放在最后。
  只有用户明确确认后才能移除，测试通过不等于用户已确认；本次移动的既有代码不自动加后缀。
- 新增microTPC代码默认验证不含delta电子的直入射和X/Y投影角均为20°两组，
  τ=50 ns、采样间隔25 ns、700 ns窗口；用户另有指定时按指定执行。
- 先少量事件检查，再分开训练和验证；测试产物独立保存，不覆盖已有结果。
  既有含delta电子的研究保留原条件，不因默认约定改变而自动重跑。

## 运行入口

默认径迹配置仍是已有的不含delta电子、直入射、τ=50 ns/25 ns采样配置：

```sh
analysis_simulation/Script/run_track.sh --analysis-only
analysis_simulation/Script/run_track.sh --draw-only
```

可在第二个参数指定 `config/microtpc/track/` 下的单组配置。脚本逐次只执行分析或绘图，
不自动运行角度/电子学全量扫描。输出路径由配置的 `outputFile` 决定，默认保存到
`result/microtpc/track_analysis_simple/normal/tau50ns/dt25ns/`。

手动加载宏也从项目根目录进行：

```cpp
.L analysis_simulation/macro/microtpc/track/track_analysis.C+
track_analysis("analysis_simulation/config/microtpc/track/normal/tau50ns/dt25ns/track_analysis.json");
.L analysis_simulation/macro/shaper/study_shaper_covariance.C+
study_charge();
```

`CompareSingle` 仍由 `analysis/CMakeLists.txt` 构建。实验平均波形比较继续位于
`analysis/macro/comparison/`，不归入本目录。详细历史结论见record，历史配置不代表任务已完成或当前结果仍存在。
