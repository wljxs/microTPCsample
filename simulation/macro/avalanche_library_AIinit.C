#ifndef MICROTPC_AVALANCHE_LIBRARY_AIINIT_C
#define MICROTPC_AVALANCHE_LIBRARY_AIINIT_C

#include <cmath>
#include <iostream>

namespace avalanche_library {

// 8 路感应电流通道名（与物理顺序一致：0..1 为 X 跨条对，2..4 为 X 中心三路，5..7 为 Y 三路）。
inline constexpr int kNChannels = 8;
inline constexpr const char* kSignalNames[kNChannels] = {
    "vec_sig_x_m1", "vec_sig_x_p1", "vec_sig_x_m2", "vec_sig_x_0",
    "vec_sig_x_p2", "vec_sig_y_m1", "vec_sig_y_0",  "vec_sig_y_p1"};

// 历史分片通道名映射（供 convert_raw_avalanche_shards_AIinit.C 读取旧分片使用，顺序与 kSignalNames 一一对应）。
inline constexpr const char* kLegacySignalNames[kNChannels] = {
    "sigxtestminus1", "sigxtest1", "sigxtestminus2", "sigzero",
    "sigxtest2",      "sigytestminus1", "sigy", "sigytest1"};

// 雪崩源坐标默认单位 mm（对应 Garfield++ 中的 0.056..0.064 cm × 0.040..0.080 cm，z = 0.01 cm）。
inline constexpr int kBins = 10;
inline constexpr double kZTarget = 0.10;      // mm
inline constexpr double kZTolerance = 1.e-5;  // mm

struct Region {
    int ix = -1;
    int iy = -1;
    bool is_valid() const { return ix >= 0 && ix < kBins && iy >= 0 && iy < kBins; }
};

struct Grid {
    double x_min = 0.; // mm
    double x_max = 0.; // mm
    double y_min = 0.; // mm
    double y_max = 0.; // mm

    constexpr double dx() const { return (x_max - x_min) / kBins; }
    constexpr double dy() const { return (y_max - y_min) / kBins; }

    // 统一使用 floor 避免负偏移向零截断误落入 0 号格。
    Region locate_source(double x, double y) const {
        return {static_cast<int>(std::floor((x - x_min) / dx())),
                static_cast<int>(std::floor((y - y_min) / dy()))};
    }
};

inline constexpr Grid kSourceGrid{0.56, 0.64, 0.40, 0.80}; // mm

struct LookupResult {
    Region region;
    int phase = -1;
    double query_x = 0.; // mm
    double query_y = 0.; // mm
};

// x、y、pitch 均使用默认单位 mm。
inline LookupResult lookup_region(const Grid& grid, double x, double y, double pitch,
                                  bool is_at_readout = false) {
    const int phase = (static_cast<int>(std::floor(x / (pitch / 4.))) % 4 + 4) % 4;
    const double x_mod = x - std::floor(x / pitch) * pitch;
    double offset = x_mod + 0.5 * (grid.x_max - grid.x_min);
    if (phase == 1 || phase == 2)
        offset -= 0.5 * pitch;
    else if (phase == 3)
        offset -= pitch;
    // 仅固定点试验将边界舍入误差对齐至右格。
    const auto to_index = [is_at_readout](double v) {
        if (is_at_readout && std::abs(v - std::round(v)) < 1.e-12)
            v = std::round(v);
        return static_cast<int>(std::floor(v));
    };
    const double dy = y - std::floor(y / pitch) * pitch;
    return {{to_index(offset / grid.dx()), to_index(dy / grid.dy())}, phase,
            grid.x_min + offset, grid.y_min + dy};
}

// 中心可用实际条号或局部中心槽号。越界统计和波形累加由调用方处理。
template <class Apply>
inline void for_each_strip(int phase, int x_strip, int y_strip, Apply apply) {
    const bool is_center = (phase == 1 || phase == 2);
    const int first_strip = x_strip - (is_center || phase == 0);
    for (int i_chan = 0; i_chan < (is_center ? 3 : 2); ++i_chan)
        apply(0, first_strip + i_chan, (is_center ? 2 : 0) + i_chan);
    for (int i_chan = 0; i_chan < 3; ++i_chan)
        apply(1, y_strip - 1 + i_chan, 5 + i_chan);
}

struct DelayIndex {
    int begin = 0;
    double alpha = 0.;
};

inline DelayIndex calc_delay(double arrival, double dt) {
    const double frac = arrival / dt;
    const int begin = static_cast<int>(std::floor(frac));
    return {begin, frac - begin};
}

}  // namespace avalanche_library

// 命令行自检入口（默认单位 mm）。
inline void avalanche_library_AIinit(double x = 0.60, double y = 0.60, double pitch = 0.40) {
    const auto q = avalanche_library::lookup_region(avalanche_library::kSourceGrid, x, y, pitch);
    std::cout << "t_region_" << q.region.ix << "_" << q.region.iy << " phase=" << q.phase << '\n';
}

#endif
