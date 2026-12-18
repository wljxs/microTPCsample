#ifndef TRACK1_STRIP_SEG_TRACK_LINE_FIT_AIINIT_H
#define TRACK1_STRIP_SEG_TRACK_LINE_FIT_AIINIT_H

#include <cmath>
#include <limits>

namespace Track1StripSeg {
inline double QuietNaN() {
    return std::numeric_limits<double>::quiet_NaN();
}

// 直线：mid 为 z_ref 处横坐标（mm），slope 为 du/dz，valid 表示加权拟合是否有效
struct TrackLine {
    double mid;
    double slope;
    bool valid;
};

// 五层加权直线拟合：权重为层电荷 Q_l，仅位置有限且 Q_l>0 的层参与；
// 返回 zRef（z_ref=2.5 mm）处中点与斜率；有效层<2 或 det<=1e-12 时返回无效。
inline TrackLine FitTrackLine(const double z[5], const double u[5], const double charge[5],
                              double zRef) {
    double sumW = 0., sumWz = 0., sumWu = 0., sumWzz = 0., sumWzu = 0.;
    int validCount = 0;
    for (int layer = 0; layer < 5; ++layer) {
        const double pos = u[layer];
        const double weight = charge[layer];
        if (!std::isfinite(pos) || !(weight > 0.))
            continue;
        const double layerZ = z[layer];
        ++validCount;
        sumW += weight;
        sumWz += weight * layerZ;
        sumWu += weight * pos;
        sumWzz += weight * layerZ * layerZ;
        sumWzu += weight * layerZ * pos;
    }
    const double det = sumW * sumWzz - sumWz * sumWz;
    const double nan = QuietNaN();
    if (validCount < 2 || !(det > 1e-12))
        return TrackLine{nan, nan, false};
    const double slope = (sumW * sumWzu - sumWz * sumWu) / det;
    const double intercept = (sumWu - slope * sumWz) / sumW;
    return TrackLine{slope * zRef + intercept, slope, true};
}
}  // namespace Track1StripSeg

#endif
