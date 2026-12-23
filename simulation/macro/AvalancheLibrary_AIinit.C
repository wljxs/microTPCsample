#ifndef AVALANCHE_LIBRARY_AIINIT_C
#define AVALANCHE_LIBRARY_AIINIT_C
#include <iostream>
#include <cmath>

namespace AvalancheLibrary {
// 雪崩源坐标用 cm。X 两条模式、X 三条模式、Y 三条模式依次占 2、3、3 路。
inline constexpr const char* signalNames[] = {
    "sigxtestminus1", "sigxtest1", "sigxtestminus2", "sigzero",
    "sigxtest2", "sigytestminus1", "sigy", "sigytest1"};
inline constexpr int bins = 10;
inline constexpr double zTarget = .01, zTolerance = 1.e-6;

struct Region {
    int ix, iy;
    bool valid() const { return ix >= 0 && ix < bins && iy >= 0 && iy < bins; }
};

struct Grid {
    double xmin, xmax, ymin, ymax;
    constexpr double dx() const { return (xmax - xmin) / bins; }
    constexpr double dy() const { return (ymax - ymin) / bins; }

    // 统一使用 floor 避免负偏移向零截断误落入 0 号格。
    Region source(double x, double y) const {
        return {static_cast<int>(std::floor((x - xmin) / dx())),
                static_cast<int>(std::floor((y - ymin) / dy()))};
    }
};
inline constexpr Grid sourceGrid{.056, .064, .04, .08};

struct Lookup {
    Region region;
    int phase;
    double queryX, queryY;
};

inline Lookup lookup(const Grid& grid, double x, double y, double pitch, bool atReadout = false) {
    const int phase = (static_cast<int>(std::floor(x / (pitch / 4.))) % 4 + 4) % 4;
    const double xMod = x - std::floor(x / pitch) * pitch;
    double offset = xMod + .5 * (grid.xmax - grid.xmin);
    if (phase == 1 || phase == 2)
        offset -= .5 * pitch;
    else if (phase == 3)
        offset -= pitch;
    // 仅原固定点试验将边界舍入误差对齐至右格。
    const auto index = [atReadout](double v) {
        if (atReadout && std::abs(v - std::round(v)) < 1.e-12)
            v = std::round(v);
        return static_cast<int>(std::floor(v));
    };
    const double dy = y - std::floor(y / pitch) * pitch;
    return {{index(offset / grid.dx()), index(dy / grid.dy())}, phase,
            grid.xmin + offset, grid.ymin + dy};
}

// 中心可用实际条号或局部中心槽号。越界统计和波形累加由调用方处理。
template <class Apply>
inline void forEachStrip(int phase, int xStrip, int yStrip, Apply apply) {
    const bool center = phase == 1 || phase == 2;
    const int first = xStrip - (center || phase == 0);
    for (int c = 0; c < (center ? 3 : 2); ++c)
        apply(0, first + c, (center ? 2 : 0) + c);
    for (int c = 0; c < 3; ++c)
        apply(1, yStrip - 1 + c, 5 + c);
}

struct Delay {
    int begin;
    double alpha;
};

inline Delay delay(double arrival, double dt) {
    const double frac = arrival / dt;
    const int begin = std::floor(frac);
    return {begin, frac - begin};
}
} // namespace AvalancheLibrary

inline void AvalancheLibrary_AIinit(double x = .06, double y = .06, double pitch = .04) {
    const auto q = AvalancheLibrary::lookup(AvalancheLibrary::sourceGrid, x, y, pitch);
    std::cout << "region_" << q.region.ix << "_" << q.region.iy << " phase=" << q.phase << std::endl;
}
#endif
