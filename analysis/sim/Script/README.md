# 运行脚本

`run_track.sh` 从原 `scripts/run_microtpc.sh` 整理而来，单次只执行一组径迹分析或绘图。
主流程仍在ROOT宏中，脚本使用纯 shell（不依赖 Python）定位项目、读取配置、构建依赖并直接用 Cling 执行（不使用 ACLiC）。

```sh
bash analysis/sim/Script/run_track.sh --analysis-only <config.json>
bash analysis/sim/Script/run_track.sh --draw-only <config.json>
```

需显式传入 `<config.json>`（历史参考配置见 `simulation/config/reference/dlc560/analysis/`）；结果路径取配置 `outputFile`。
脚本运行需先有CMake构建目录 `analysis/sim/beamlib/build`。
当前没有新增批量运行或charge脚本，避免仅为目录结构增加空入口。后续新脚本带 `_AIinit`。
