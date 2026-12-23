// 方法 W / U：沿给定径迹（默认用盲迭代末线）将单轴全部活跃条堆叠后联合 NNLS 求解 5 层电荷。
// use_weighted=true 为方法 W（有权模板），use_weighted=false 为方法 U（无权模板）。
// 运行：root -l -b -q 'analysis/sim/track/strip_reco/posrelation/data/joint/garfield_posrelation_joint_AIinit.C+("result/sim/microtpc/posrelation/prepared.root","",true)'

#include "../PosRelationUtils_AIinit.h"

void garfield_posrelation_joint_AIinit(
    const char* prepared_file = "result/sim/microtpc/posrelation/prepared.root",
    const char* output_file = "",
    bool use_weighted = true,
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

    const std::string method_name = use_weighted ? "joint_weighted" : "joint_unweighted";
    const TString out_path = (output_file && *output_file)
                                 ? TString(output_file)
                                 : TString::Format("%s/%s.root", gSystem->DirName(prepared_file), method_name.c_str());
    gSystem->mkdir(gSystem->DirName(out_path.Data()), true);
    TFile file_out(out_path.Data(), "RECREATE");
    TTree t_reco("reco", "Joint multi-strip NNLS per-event reconstruction");
    RecoRow row;
    branch_reco_tree(t_reco, row);

    const auto& table = use_weighted ? tpl.vec_weighted_response : tpl.vec_unweighted_response;
    const int n_bins = tpl.bins;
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

        // 先用盲迭代获得径迹，再在该径迹上将单轴活跃条联合堆叠做一次 5 层 NNLS
        run_blind_iteration(
            tpl, mat_adc, cfg,
            [&](int i_axis, const Track1StripSeg::TrackLine& u, const Track1StripSeg::TrackLine& v) {
                return solve_strip_axis_grid(tpl, mat_adc, i_axis, u, v, !use_weighted);
            },
            row);

        if (row.status != 2) {
            for (int i_axis = 0; i_axis < kAxes; ++i_axis) {
                Track1StripSeg::TrackLine u{}, v{};
                u.mid = row.mid[i_axis];
                u.slope = row.slope[i_axis];
                u.valid = true;
                v.mid = row.mid[1 - i_axis];
                v.slope = row.slope[1 - i_axis];
                v.valid = true;
                std::vector<int> vec_active;
                for (int i_strip = 0; i_strip < kStrips; ++i_strip) {
                    TVectorD vec_y_strip(kAdcPts, mat_adc[i_axis][i_strip]);
                    if (vec_y_strip.Norm2Sqr() > 0.0) vec_active.push_back(i_strip);
                }
                if (vec_active.empty()) {
                    row.charge[i_axis] = 0.0;
                    continue;
                }
                const int n_rows = static_cast<int>(vec_active.size()) * kAdcPts;
                TVectorD vec_y_all(n_rows);
                TMatrixD mat_a_all(n_rows, kLayers);
                for (size_t i_active = 0; i_active < vec_active.size(); ++i_active) {
                    const int i_strip = vec_active[i_active];
                    const double center = (i_strip + 0.5) * kPitchMm;
                    for (int i_pt = 0; i_pt < kAdcPts; ++i_pt) {
                        vec_y_all[static_cast<int>(i_active) * kAdcPts + i_pt] = mat_adc[i_axis][i_strip][i_pt];
                    }
                    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                        double wf_sum[kAdcPts]{}, w_sum = 0.0;
                        for (int i_slice = 0; i_slice < 20; ++i_slice) {
                            const double z =
                                tpl.layer_edges_mm[i_layer][0] +
                                (i_slice + 0.5) * (tpl.layer_edges_mm[i_layer][5] - tpl.layer_edges_mm[i_layer][0]) /
                                    20.0;
                            const double du = u.slope * z + (u.mid - kZRefMm * u.slope) - center;
                            if (std::fabs(du) >= kPitchMm) continue;
                            const int i_ortho = orthogonal_bin(v.slope * z + (v.mid - kZRefMm * v.slope), n_bins);
                            const double weight = use_weighted ? (1.0 - std::fabs(du) / kPitchMm) : 1.0;
                            const double bin_pos =
                                std::clamp((du + kPitchMm) / (0.8 / n_bins) - 0.5, 0.0, n_bins - 1.0);
                            const int i_bin0 = static_cast<int>(bin_pos);
                            const int i_bin1 = std::min(i_bin0 + 1, n_bins - 1);
                            const double r = bin_pos - i_bin0;
                            const size_t offset_0 = tpl.offset(i_axis, i_layer, i_slice / 4, i_bin0, i_ortho);
                            const size_t offset_1 = tpl.offset(i_axis, i_layer, i_slice / 4, i_bin1, i_ortho);
                            for (int i_pt = 0; i_pt < kAdcPts; ++i_pt) {
                                wf_sum[i_pt] +=
                                    weight * ((1.0 - r) * table[offset_0 + i_pt] + r * table[offset_1 + i_pt]);
                            }
                            w_sum += weight;
                        }
                        if (w_sum > 0.0) {
                            for (int i_pt = 0; i_pt < kAdcPts; ++i_pt) {
                                mat_a_all(static_cast<int>(i_active) * kAdcPts + i_pt, i_layer) =
                                    wf_sum[i_pt] / w_sum;
                            }
                        }
                    }
                }
                const auto vec_q = SimAnalysis::SolveNNLSLawHanson(vec_y_all, mat_a_all).first;
                double sum_q = 0.0;
                for (int i_layer = 0; i_layer < kLayers; ++i_layer) sum_q += vec_q[i_layer];
                row.charge[i_axis] = sum_q;
            }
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
