#ifndef GARFIELD_GRID_MAP_NUMBER_AIINIT_H
#define GARFIELD_GRID_MAP_NUMBER_AIINIT_H

#include <TColor.h>
#include <TH2.h>
#include <TLatex.h>
#include <TROOT.h>
#include <TString.h>

#include <algorithm>
#include <cmath>

// 在已绘制的格网中标注一个有数据的格。标签随画布保存，单位沿用色标。
inline void draw_grid_map_number(const TH2& map, int x_bin, int y_bin) {
    const double value = map.GetBinContent(x_bin, y_bin);
    if (!std::isfinite(value))
        return;
    TLatex text_label;
    text_label.SetTextAlign(22);
    text_label.SetTextFont(42);
    text_label.SetTextSize(std::min(.036, .29 / map.GetNbinsX()));
    text_label.SetTextColor(kBlack);
    const double minimum_value = map.GetMinimum();
    const double maximum_value = map.GetMaximum();
    if (maximum_value > minimum_value && (value != 0. || minimum_value < 0.)) {
        const double fraction = std::clamp((value - minimum_value) / (maximum_value - minimum_value), 0., 1.);
        const int color_index = static_cast<int>(fraction * (TColor::GetNumberOfColors() - 1));
        const auto* color = gROOT->GetColor(TColor::GetColorPalette(color_index));
        if (color) {
            const double brightness = .299 * color->GetRed() + .587 * color->GetGreen() + .114 * color->GetBlue();
            text_label.SetTextColor(brightness < .53 ? kWhite : kBlack);
        }
    }
    text_label.DrawLatex(map.GetXaxis()->GetBinCenter(x_bin), map.GetYaxis()->GetBinCenter(y_bin),
                    TString::Format("%.3g", value));
}

#endif
