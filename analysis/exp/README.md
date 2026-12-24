# analysis/exp

实验分析使用 CMake ≥ 3.14、C++17、ROOT（含字典工具）、Eigen3 和 nlohmann/json.hpp。
七个独立程序链接同一个 `exp_public` 共享库，参数统一为 `<config_json> <output_dir>`。
原始数据从仓库的 `data/exp_raw/` 读取，矩阵与模板从 `data/template/` 读取。
`result` 是指向 `../../result/exp` 的符号链接。

## 从仓库根目录运行

脚本接受 `[run] [step] [config_path] [result_subdir]`，默认值为 338、all、该 run 的 M0 配置和按方法隔离的结果目录。
每次启动会配置和构建，默认使用本目录下的 `build/`，可用 `EXP_BUILD_DIR` 指定独立构建目录。

```bash
source /home/wljxs/Software/root/bin/thisroot.sh
bash analysis/exp/run_exp_AIinit.sh 338 all
USE_PATHSEG=0 bash analysis/exp/run_exp_AIinit.sh 338 all

# 对已有同方法产物单步复跑，保持 run、配置、方法和输出目录一致
bash analysis/exp/run_exp_AIinit.sh 338 pathseg
bash analysis/exp/run_exp_AIinit.sh 338 align
bash analysis/exp/run_exp_AIinit.sh 338 track
bash analysis/exp/run_exp_AIinit.sh 338 plot
USE_PATHSEG=0 bash analysis/exp/run_exp_AIinit.sh 338 plot

# 第三参数为配置文件，第四参数指定最终目录
bash analysis/exp/run_exp_AIinit.sh 338 all analysis/exp/config/M1/500/config338_t.json study/338t/M1/pathseg
```

## 阶段与数据流

shell 决定执行顺序。`all` 按表中顺序执行，单步只执行指定入口，不补跑前置阶段。
`USE_PATHSEG=1`（默认）在 NNLS 后精修，`USE_PATHSEG=0` 跳过精修。直接运行二进制也要保持同一环境变量。
源文件均以 `_AIinit.cpp` 结尾，目标名为 `exp_` 加步骤名，唯有 `pathseg` 对应 `exp_path_seg`。

| 步骤 | 源文件（省略后缀） | 输入 | 默认输出 |
| --- | --- | --- | --- |
| tracker | data/prepare/tracker | 原始数据 | TrackInfo.root |
| delay | data/prepare/delay | 原始数据、Tracker 径迹、响应矩阵 | DeconvDelay_t0.root |
| nnls | data/deconv/nnls | 原始数据、Tracker 径迹、延迟、矩阵 | DeConvInfo.root |
| pathseg | data/deconv/path_seg | 原始数据、延迟、NNLS 初值、局部模板 | DeConvInfo_pathseg.root |
| align | data/reconstruction/align | 所选反卷积文件 | DeconvAligned_t0.root |
| track | data/reconstruction/track | 对齐文件、所选反卷积文件 | DeconvAnalysis_t0.root |
| plot | plot/plot_deconv | 分析文件、所选反卷积文件 | DeconvPlots_t0.root |

`public/model` 定义 ROOT 数据和字典，`io` 读取配置和原始数据，`geometry`、`mask`、`waveform` 处理几何、坏道和波形。
`solver` 提供反卷积、模板及共用读写，`alignment` 负责对齐，`statistics/gaussian_fit_AIinit` 提供对齐和径迹统计使用的高斯拟合，`public/plot` 只保留绘图辅助函数。

## 配置与结果迁移

- `config/base/run338_t.json` 等保存每个 run 的基础配置。M0、M1、aiinit2、fitpoint 用 `baseConfig` 继承，对象递归合并，`scripts` 按 `type` 合并，其余数组整体覆盖。各阶段从 `deconvCommon` 和对应的 `scripts[].config` 取参数，`enabled` 不决定执行顺序。外部输入优先相对声明该字段的 JSON 解析。`trackFile` 可指定已有 Tracker 输入，tracker 仍写本目录的 TrackInfo.root。
- 默认路径从 `result/M0/338t/` 改为 `result/338t/M0/{nnls,pathseg}/`。fitpoint 再按配置文件主名细分，其他自定义方案默认取文件主名。第四参数相对 `result/` 或使用绝对路径，不再自动追加目录。同一目录复跑会重写同名产物，两种方法请分别指定目录。
- `deconvFile` 指 NNLS 初值，`pathSegDeconvFile` 指精修结果，两者不能同名。align、track、plot 根据方法统一选取。输出键（另有 `delayMapFile`、`alignedFile`、`analysisFile`、`plotFile`）在生成该文件的阶段配置中优先，其次取 `deconvCommon`。相对路径以最终输出目录为基准，自定义子目录请预先建立，绝对路径会绕过目录隔离。
- 旧目录不自动移动。旧版精修会覆盖初值，若已确认旧文件为精修结果，可在独立目录中将其副本命名为 `DeConvInfo_pathseg.root` 再跑下游。需要初值时重跑 nnls。原 `data/track` 已迁移到 `data/reconstruction`，可执行程序名不变。
- 两种方法默认各自准备输入。仅在原始样本、几何、坏道（含输出目录的 `bad_strips.json`）、矩阵、采样和相关阶段参数确认一致时，才可将同一份 Tracker 和延迟产物复制到两个新目录，再从 nnls 分步运行。没有自动跨方案缓存。
- `macro/`（响应矩阵生成与 shaper 拟合宏）与 `scripts/`（示波器 `t1` 合并与角度/电压汇总绘图宏）已保留在本目录；旧版 `BeamAnalysis` 工程已归档至 `archive/exp/legacy_beam_analysis/`。
