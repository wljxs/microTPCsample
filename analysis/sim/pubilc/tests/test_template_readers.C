#include "../WaveformProcessing.h"
#include <TNamed.h>
#include <array>
#include <TSystem.h>
#include <TString.h>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace template_reader_checks {
inline void require(bool is_ok) {
    if (!is_ok)
        throw std::runtime_error("Template reader validation failed");
}
inline void write_fixture(const TString& directory, int layer, bool is_total) {
    gSystem->mkdir(directory, true);
    const TString file_path =
        TString::Format("%s/%s%d.root", directory.Data(), is_total ? "mean_total" : "mean", layer);
    TFile file_in(file_path.Data(), "RECREATE");
    TTree t_mean(is_total ? "tree_mean_total" : "tree_mean", "Template fixture");
    std::vector<double> vec_time{0., 2.5, 5.};
    std::array<std::vector<double>, 4> vec_mean, vec_unit;
    double gain_value = layer + 2.;
    Long64_t selected_entries = 3;
    const char* total_names[]{"sigx_raw", "sigy_raw", "sigx_conv", "sigy_conv"};
    const char* center_names[]{"sigzero_ori", "sigy_ori", "sigzero", "sigy"};
    const char* unit_names[]{"unitx_raw", "unity_raw", "unitx_conv", "unity_conv"};
    t_mean.Branch("t", &vec_time);
    for (int i_kind = 0; i_kind < 4; ++i_kind) {
        vec_mean[i_kind].resize(3);
        vec_unit[i_kind].resize(3);
        for (int i_t = 0; i_t < 3; ++i_t) {
            vec_mean[i_kind][i_t] = (is_total ? 10. : 100.) + layer + i_kind + i_t;
            vec_unit[i_kind][i_t] = vec_mean[i_kind][i_t] / gain_value;
        }
        t_mean.Branch(is_total ? total_names[i_kind] : center_names[i_kind], &vec_mean[i_kind]);
        if (is_total)
            t_mean.Branch(unit_names[i_kind], &vec_unit[i_kind]);
    }
    if (is_total) {
        t_mean.Branch("mean_gain", &gain_value);
        t_mean.Branch("selected_entries", &selected_entries);
    }
    t_mean.Fill();
    t_mean.Write();
    if (is_total)
        TNamed("selection", "ne>0").Write();
}
} // namespace template_reader_checks

void test_template_readers() {
    using namespace template_reader_checks;
    const TString base =
        TString::Format("%s/microtpc_template_reader_test_%d", gSystem->TempDirectory(), gSystem->GetPid());
    for (int i_layer = 0; i_layer < 2; ++i_layer) {
        write_fixture(TString::Format("%s/mean_total", base.Data()), i_layer, true);
        write_fixture(TString::Format("%s/mean", base.Data()), i_layer, false);
    }
    auto total_templates = SimAnalysis::ReadMeanTemplates(base.Data());
    require(total_templates.time.size() == 3 && total_templates.A[0].GetNcols() == 2 &&
            total_templates.gain.size() == 2);
    require(total_templates.A[0](0, 0) == 42000. && total_templates.A[1](0, 0) == -46200.);
    require(total_templates.Aconv[0](0, 0) == 50400. &&
            total_templates.Aunit[0](0, 0) == 21000.);
    auto center_templates = SimAnalysis::ReadMeanTemplates(base.Data(), 0, false, 1., false);
    require(center_templates.A[0](0, 0) == 100. && center_templates.A[1](0, 0) == 101. &&
            center_templates.Aconv[1](2, 1) == 106.);
    require(center_templates.gain.empty() && center_templates.Aunit[0].GetNrows() == 0 &&
            center_templates.AunitConv[1].GetNrows() == 0);
    auto native_templates = SimAnalysis::ReadMeanTemplates(base.Data(), 2, true, 1., false);
    require(native_templates.A[1](0, 0) == 11. && native_templates.gain[1] == 3.);
    bool is_rejected = false;
    try {
        SimAnalysis::ReadMeanTemplates(base.Data(), 3, false);
    } catch (const std::runtime_error&) {
        is_rejected = true;
    }
    require(is_rejected);
    std::cout << "TEMPLATE READER TESTS PASSED" << std::endl;
}
