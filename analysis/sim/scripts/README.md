# 运行脚本

`run_track.sh` 单次执行一组径迹分析或绘图（调用 `analysis/sim/track/beamlib_track/`）。
主流程仍在 ROOT 宏中，脚本使用纯 shell 定位项目、读取配置、构建 `beamlib` 并用 Cling 执行。

```sh
bash analysis/sim/scripts/run_track.sh --analysis-only <config.json>
bash analysis/sim/scripts/run_track.sh --draw-only <config.json>
```

需显式传入 `<config.json>`（历史参考配置见 `simulation/config/reference/dlc560/analysis/`）；结果路径取配置 `outputFile`。
脚本运行需先有 CMake 构建目录 `analysis/sim/beamlib/build`。后续新脚本带 `_AIinit`。
