#ifndef GARFIELD_STRIP_CHANNELS_AIINIT_H
#define GARFIELD_STRIP_CHANNELS_AIINIT_H

namespace GarfieldStrip {
// 每行是该读出模式 strip_signal 的列顺序，编号沿用旧八路相对条位。
inline constexpr const char* kModes[] = {"X_center", "X_between", "Y_center"};
inline constexpr int kSizes[] = {3, 2, 3};
inline constexpr int kChannels[][3] = {{1, 0, 2}, {3, 4, -1}, {6, 5, 7}};
inline constexpr const char* kLabels[] = {
    "X center strip", "X left neighbor", "X right neighbor",
    "X left strip (gap)", "X right strip (gap)", "Y center strip",
    "Y left neighbor", "Y right neighbor"
};
}

#endif
