# archive/sim

本目录归档从 `analysis/sim/` 移出的历史研究代码，保持原有 `#include` 可解析，便于复查与复算：

- `singleelectron_1layer/`：单电子单层 1-charge 自重建（原 `singleelectron/data/total/{gls,lcmv}`、`singleelectron/data/regional/` 及对应 `plot/`）。
- `track_charge_legacy/`：旧版径迹电荷联合分析入口与早期残差形状/积分修正 `study/`（原 `charge/track/`；仍在复用的 `GarfieldChargeDrawing_AIinit.h` 已保留在 `analysis/sim/public/`）。
