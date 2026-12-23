#include "../../../analysis/sim/public/GarfieldChargeDrawing_AIinit.h"
#include <TSystem.h>
#include <TString.h>

// 输入为联合电荷分析结果，输出同目录的 _draw.root。
void garfield_charge_draw(const char* analysis_file = "result/sim/microtpc/charge/track/shaped_replay/total/normal/tau50ns/dt25ns/normal_n1_tau50_25ns_wave_residual_mean.root") {
    TFile file_input(analysis_file, "READ");
    TString path_destination(gSystem->BaseName(analysis_file));
    const int dot_index = path_destination.Last('.');
    if (dot_index > 0)
        path_destination.Remove(dot_index);
    path_destination = TString::Format("%s/%s_draw.root", gSystem->DirName(analysis_file), path_destination.Data());
    SimAnalysis::DrawGarfieldCharge(file_input, analysis_file, path_destination.Data(), "RECREATE");
}
