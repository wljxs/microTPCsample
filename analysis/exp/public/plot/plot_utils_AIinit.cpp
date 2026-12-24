#include "plot/plot_utils_AIinit.h"

#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>

#include <algorithm>

namespace AnalysisPlotUtils {

void DrawMatrixWithValues(TH2D* histogram, const char* format) {
  histogram->DrawCopy("COLZ");
  TLatex valueLabel;
  valueLabel.SetTextAlign(22);
  valueLabel.SetTextFont(42);
  valueLabel.SetTextSize(0.035);
  valueLabel.SetTextColor(kBlack);
  for (int x = 1; x <= histogram->GetNbinsX(); ++x)
    for (int y = 1; y <= histogram->GetNbinsY(); ++y)
      valueLabel.DrawLatex(
          histogram->GetXaxis()->GetBinCenter(x),
          histogram->GetYaxis()->GetBinCenter(y),
          Form(format, histogram->GetBinContent(x, y)));
}

void DrawResidualPair(TH1D* x, TH1D* y) {
  x->SetStats(false);
  y->SetStats(false);
  x->SetLineColor(kBlue + 1);
  y->SetLineColor(kRed + 1);
  x->SetMaximum(1.15 * std::max(x->GetMaximum(), y->GetMaximum()));
  x->DrawCopy("HIST");
  y->DrawCopy("HIST SAME");
  TLegend legend(0.58, 0.76, 0.88, 0.88);
  legend.AddEntry(x, "X", "l");
  legend.AddEntry(y, "Y", "l");
  legend.DrawClone();
}

}  // namespace AnalysisPlotUtils
