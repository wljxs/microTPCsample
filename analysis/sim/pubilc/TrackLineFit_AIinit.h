#ifndef SIM_PUBLIC_TRACK_LINE_FIT_AIINIT_H
#define SIM_PUBLIC_TRACK_LINE_FIT_AIINIT_H

#include <cmath>
#include <limits>

namespace SimAnalysis {

inline double QuietNaN() {
    return std::numeric_limits<double>::quiet_NaN();
}

// 五层加权直线：mid 为 z_ref 处横坐标（mm），slope 为 du/dz，valid 表示拟合是否有效。
struct TrackLine {
    double mid;
    double slope;
    bool valid;
};

// 五层加权直线拟合：权重为层电荷 charge，仅位置有限且 charge>0 的层参与；
// 返回 z_ref（常用 2.5 mm）处中点与斜率；有效层<2 或 det<=1e-12 时返回无效。
inline TrackLine FitTrackLine(const double z[5], const double u[5], const double charge[5],
                              double z_ref) {
    double sum_w = 0., sum_wz = 0., sum_wu = 0., sum_wzz = 0., sum_wzu = 0.;
    int n_valid = 0;
    for (int i_layer = 0; i_layer < 5; ++i_layer) {
        const double u_layer = u[i_layer];
        const double weight = charge[i_layer];
        if (!std::isfinite(u_layer) || !(weight > 0.))
            continue;
        const double z_layer = z[i_layer];
        ++n_valid;
        sum_w += weight;
        sum_wz += weight * z_layer;
        sum_wu += weight * u_layer;
        sum_wzz += weight * z_layer * z_layer;
        sum_wzu += weight * z_layer * u_layer;
    }
    const double det = sum_w * sum_wzz - sum_wz * sum_wz;
    const double nan_value = QuietNaN();
    if (n_valid < 2 || !(det > 1e-12))
        return TrackLine{nan_value, nan_value, false};
    const double slope = (sum_w * sum_wzu - sum_wz * sum_wu) / det;
    const double intercept = (sum_wu - slope * sum_wz) / sum_w;
    return TrackLine{slope * z_ref + intercept, slope, true};
}

}  // namespace SimAnalysis

#endif
