// A5 对照重建入口（use_truth_line=false 为盲迭代 A5；use_truth_line=true 为真线诊断模式）
// 运行：root -l -b -q 'analysis/sim/track/strip_reco/posrelation/data/cross_a5/garfield_posrelation_cross_a5_AIinit.C+("result/sim/microtpc/posrelation/prepared.root")'

#include "../PosRelationUtils_AIinit.h"

void garfield_posrelation_cross_a5_AIinit(
    const char* prepared_file = "result/sim/microtpc/posrelation/prepared.root",
    const char* output_file = "",
    bool use_truth_line = false,
    const char* config_path = "") {
    using namespace PosRelation;

    const Config cfg = load_config(config_path ? config_path : "");
    TFile file_in(prepared_file, "READ");
    if (file_in.IsZombie()) throw std::runtime_error(std::string("Cannot open ") + prepared_file);

    const auto tpl = load_prepared_templates(file_in);
    auto* t_events = file_in.Get<TTree>("events");
    if (!t_events) throw std::runtime_error("Missing events tree in prepared.root");

    int event = 0, angle = 0;
    StripWaveforms mat_adc{};
    double true_mid[kAxes]{}, true_slope[kAxes]{}, true_charge[kAxes]{};
    t_events->SetBranchAddress("event", &event);
    t_events->SetBranchAddress("angle_deg", &angle);
    t_events->SetBranchAddress("adc", mat_adc);
    t_events->SetBranchAddress("true_mid", true_mid);
    t_events->SetBranchAddress("true_slope", true_slope);
    t_events->SetBranchAddress("true_charge", true_charge);

    const std::string method_name = use_truth_line ? "cross_a5_truth" : "cross_a5";
    const TString out_path = (output_file && *output_file)
                                 ? TString(output_file)
                                 : TString::Format("%s/%s.root", gSystem->DirName(prepared_file), method_name.c_str());
    gSystem->mkdir(gSystem->DirName(out_path.Data()), true);
    TFile file_out(out_path.Data(), "RECREATE");
    TTree t_reco("reco", "A5 template reconstruction");
    RecoRow row;
    branch_reco_tree(t_reco, row);

    int n_converged = 0, n_cap = 0, n_invalid = 0;
    const Long64_t n_entries = t_events->GetEntries();
    for (Long64_t i_entry = 0; i_entry < n_entries; ++i_entry) {
        t_events->GetEntry(i_entry);
        row = RecoRow{};
        row.event = event;
        row.angle_deg = angle;
        for (int i_axis = 0; i_axis < kAxes; ++i_axis) {
            row.true_mid[i_axis] = true_mid[i_axis];
            row.true_slope[i_axis] = true_slope[i_axis];
            row.true_charge[i_axis] = true_charge[i_axis];
        }
        if (use_truth_line) {
            Track1StripSeg::TrackLine truth[kAxes]{};
            for (int i_axis = 0; i_axis < kAxes; ++i_axis) {
                truth[i_axis].mid = true_mid[i_axis];
                truth[i_axis].slope = true_slope[i_axis];
                truth[i_axis].valid = true;
            }
            row.status = 0;
            row.iterations = 1;
            for (int i_axis = 0; i_axis < kAxes; ++i_axis) {
                const auto fit = solve_strip_axis_a5(tpl, mat_adc, i_axis, truth[i_axis], truth[1 - i_axis]);
                row.mid[i_axis] = fit.line.mid;
                row.slope[i_axis] = fit.line.slope;
                row.charge[i_axis] = fit.total_charge;
            }
        } else {
            run_blind_iteration(
                tpl, mat_adc, cfg,
                [&](int i_axis, const Track1StripSeg::TrackLine& u, const Track1StripSeg::TrackLine& v) {
                    return solve_strip_axis_a5(tpl, mat_adc, i_axis, u, v);
                },
                row);
        }
        if (row.status == 0) ++n_converged;
        else if (row.status == 1) ++n_cap;
        else ++n_invalid;
        t_reco.Fill();
    }

    t_reco.Write();
    TNamed("method", method_name.c_str()).Write();
    TNamed("prepared_file", prepared_file).Write();
    TParameter<int>("n_converged", n_converged).Write();
    TParameter<int>("n_cap", n_cap).Write();
    TParameter<int>("n_invalid", n_invalid).Write();
    file_out.Close();

    std::cout << "[" << method_name << "] wrote " << out_path.Data() << " (total=" << n_entries
              << ", converged=" << n_converged << ", cap=" << n_cap << ", invalid=" << n_invalid << ")" << std::endl;
}
