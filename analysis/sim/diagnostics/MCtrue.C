// 读取模拟初级电子真值，按层统计位置与径迹拟合残差。
// 在仓库根目录运行：root -l -b -q 'analysis/sim/diagnostics/MCtrue.C()'
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

std::array<double, 3> track_fit_mc(const std::vector<double>& vec_z,
                                   const std::vector<double>& vec_x,
                                   const std::vector<double>& vec_x_err) {
    const double nan_value = std::numeric_limits<double>::quiet_NaN();
    if (vec_z.size() < 2 || vec_z.size() != vec_x.size() || vec_x.size() != vec_x_err.size())
        return {nan_value, nan_value, nan_value};

    std::vector<double> vec_weight(vec_z.size());
    double sum_weight = 0.;
    for (size_t i_tier = 0; i_tier < vec_z.size(); ++i_tier) {
        if (!std::isfinite(vec_x_err[i_tier]) || vec_x_err[i_tier] <= 0.)
            return {nan_value, nan_value, nan_value};
        vec_weight[i_tier] = 1. / (vec_x_err[i_tier] * vec_x_err[i_tier]);
        sum_weight += vec_weight[i_tier];
    }
    if (!std::isfinite(sum_weight) || sum_weight <= 0.) return {nan_value, nan_value, nan_value};

    double mean_z = 0., mean_x = 0.;
    for (size_t i_tier = 0; i_tier < vec_z.size(); ++i_tier) {
        mean_z += vec_weight[i_tier] * vec_z[i_tier] / sum_weight;
        mean_x += vec_weight[i_tier] * vec_x[i_tier] / sum_weight;
    }

    double variance_z = 0., covariance_zx = 0.;
    for (size_t i_tier = 0; i_tier < vec_z.size(); ++i_tier) {
        variance_z += vec_weight[i_tier] * (vec_z[i_tier] - mean_z) * (vec_z[i_tier] - mean_z);
        covariance_zx += vec_weight[i_tier] * (vec_z[i_tier] - mean_z) * (vec_x[i_tier] - mean_x);
    }
    if (variance_z <= 0.) return {nan_value, nan_value, nan_value};

    const double slope = covariance_zx / variance_z;
    const double intercept = mean_x - slope * mean_z;
    double chi2 = 0.;
    for (size_t i_tier = 0; i_tier < vec_z.size(); ++i_tier) {
        const double residual = vec_x[i_tier] - (intercept + slope * vec_z[i_tier]);
        chi2 += vec_weight[i_tier] * residual * residual;
    }
    return {chi2, slope, intercept};
}

int MCtrue(const char* input_file = "data/sim/track/events.root",
           const char* output_file = "result/sim/MCtrue.root") {
    TFile file_in(input_file, "READ");
    auto* t_primary = file_in.Get<TTree>("tree3");
    auto* t_track = file_in.Get<TTree>("tree");
    auto* t_metadata = file_in.Get<TTree>("simulation_metadata");
    if (!t_primary || !t_track || !t_metadata ||
        t_primary->GetEntries() != t_track->GetEntries()) return 1;

    std::vector<double>* vec_tier_lower = nullptr;
    std::vector<double>* vec_tier_upper = nullptr;
    std::vector<double>* vec_tier_center = nullptr;
    double gap = 0.;
    double pitch = 0.;
    int n_strips = 0;
    t_metadata->SetBranchAddress("tierLower", &vec_tier_lower);
    t_metadata->SetBranchAddress("tierUpper", &vec_tier_upper);
    t_metadata->SetBranchAddress("tierCenter", &vec_tier_center);
    t_metadata->SetBranchAddress("gap", &gap);
    t_metadata->SetBranchAddress("pitch", &pitch);
    t_metadata->SetBranchAddress("nStrips", &n_strips);
    t_metadata->GetEntry(0);
    if (!vec_tier_lower || !vec_tier_upper || !vec_tier_center ||
        vec_tier_lower->empty() ||
        vec_tier_lower->size() != vec_tier_upper->size() ||
        vec_tier_lower->size() != vec_tier_center->size() ||
        pitch <= 0. || n_strips <= 0) return 1;
    const int n_tier = vec_tier_center->size();
    const double detector_width = n_strips * pitch;

    int event = 0;
    std::vector<double>* vec_xe0 = nullptr;
    std::vector<double>* vec_ye0 = nullptr;
    std::vector<double>* vec_ze0 = nullptr;
    t_primary->SetBranchAddress("event", &event);
    t_primary->SetBranchAddress("xe0", &vec_xe0);
    t_primary->SetBranchAddress("ye0", &vec_ye0);
    t_primary->SetBranchAddress("ze0", &vec_ze0);

    double true_kx = 0., true_ky = 0., true_bx = 0., true_by = 0.;
    t_track->SetBranchAddress("kx", &true_kx);
    t_track->SetBranchAddress("ky", &true_ky);
    t_track->SetBranchAddress("bx", &true_bx);
    t_track->SetBranchAddress("by", &true_by);

    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) return 1;

    std::vector<int> vec_n_electrons(n_tier);
    std::vector<double> vec_mean_x(n_tier), vec_mean_y(n_tier), vec_mean_z(n_tier);
    std::vector<double> vec_position_variance(n_tier);
    std::vector<double> vec_pos_res_x(n_tier), vec_pos_res_y(n_tier);
    double fit_kx = 0., fit_ky = 0.;
    double slope_res_x = 0., slope_res_y = 0.;
    double middle_res_x = 0., middle_res_y = 0.;
    TTree t_result("tree", "Primary electrons in each tier");
    t_result.Branch("event", &event);
    t_result.Branch("nElectrons", &vec_n_electrons);
    t_result.Branch("meanX", &vec_mean_x);
    t_result.Branch("meanY", &vec_mean_y);
    t_result.Branch("meanZ", &vec_mean_z);
    t_result.Branch("positionVariance", &vec_position_variance);
    t_result.Branch("positionResidualX", &vec_pos_res_x);
    t_result.Branch("positionResidualY", &vec_pos_res_y);
    t_result.Branch("fitKx", &fit_kx);
    t_result.Branch("fitKy", &fit_ky);
    t_result.Branch("slopeResidualX", &slope_res_x);
    t_result.Branch("slopeResidualY", &slope_res_y);
    t_result.Branch("middleResidualX", &middle_res_x);
    t_result.Branch("middleResidualY", &middle_res_y);

    std::vector<TH1D*> vec_h_n_electrons(n_tier), vec_h_mean_x(n_tier);
    std::vector<TH1D*> vec_h_mean_y(n_tier), vec_h_mean_z(n_tier);
    std::vector<TH1D*> vec_h_pos_res_x(n_tier), vec_h_pos_res_y(n_tier);
    for (int i_tier = 0; i_tier < n_tier; ++i_tier) {
        vec_h_n_electrons[i_tier] = new TH1D(Form("nElectrons%d", i_tier),
                                             Form("tier %d;electrons;events", i_tier), 100, 0., 100.);
        vec_h_mean_x[i_tier] = new TH1D(Form("meanX%d", i_tier),
                                        Form("tier %d;mean x [mm];events", i_tier),
                                        100, 0., detector_width);
        vec_h_mean_y[i_tier] = new TH1D(Form("meanY%d", i_tier),
                                        Form("tier %d;mean y [mm];events", i_tier),
                                        100, 0., detector_width);
        vec_h_mean_z[i_tier] = new TH1D(Form("meanZ%d", i_tier),
                                        Form("tier %d;mean z [mm];events", i_tier), 100,
                                        vec_tier_lower->at(i_tier), vec_tier_upper->at(i_tier));
        vec_h_pos_res_x[i_tier] = new TH1D(Form("positionResidualX%d", i_tier),
                                           Form("tier %d X position residual;MC - true [mm];events", i_tier),
                                           200, -1., 1.);
        vec_h_pos_res_y[i_tier] = new TH1D(Form("positionResidualY%d", i_tier),
                                           Form("tier %d Y position residual;MC - true [mm];events", i_tier),
                                           200, -1., 1.);
    }
    TH1D h_slope_res_x("slopeResidualX", "X slope residual;MC fit - true;events", 200, -0.2, 0.2);
    TH1D h_slope_res_y("slopeResidualY", "Y slope residual;MC fit - true;events", 200, -0.2, 0.2);
    TH1D h_middle_res_x("middleResidualX",
                        "X residual at gap center;MC fit - true [mm];events", 200, -1., 1.);
    TH1D h_middle_res_y("middleResidualY",
                        "Y residual at gap center;MC fit - true [mm];events", 200, -1., 1.);

    for (Long64_t i_evt = 0; i_evt < t_primary->GetEntries(); ++i_evt) {
        t_primary->GetEntry(i_evt);
        t_track->GetEntry(i_evt);
        std::fill(vec_n_electrons.begin(), vec_n_electrons.end(), 0);
        std::fill(vec_mean_x.begin(), vec_mean_x.end(), 0.);
        std::fill(vec_mean_y.begin(), vec_mean_y.end(), 0.);
        std::fill(vec_mean_z.begin(), vec_mean_z.end(), 0.);
        std::fill(vec_position_variance.begin(), vec_position_variance.end(),
                  std::numeric_limits<double>::quiet_NaN());
        std::fill(vec_pos_res_x.begin(), vec_pos_res_x.end(),
                  std::numeric_limits<double>::quiet_NaN());
        std::fill(vec_pos_res_y.begin(), vec_pos_res_y.end(),
                  std::numeric_limits<double>::quiet_NaN());

        for (size_t i_electron = 0; i_electron < vec_ze0->size(); ++i_electron) {
            for (int i_tier = 0; i_tier < n_tier; ++i_tier) {
                const bool is_in_tier = vec_ze0->at(i_electron) >= vec_tier_lower->at(i_tier) &&
                    (vec_ze0->at(i_electron) < vec_tier_upper->at(i_tier) ||
                     (i_tier == n_tier - 1 && vec_ze0->at(i_electron) <= vec_tier_upper->at(i_tier)));
                if (!is_in_tier) continue;
                ++vec_n_electrons[i_tier];
                vec_mean_x[i_tier] += vec_xe0->at(i_electron);
                vec_mean_y[i_tier] += vec_ye0->at(i_electron);
                vec_mean_z[i_tier] += vec_ze0->at(i_electron);
                break;
            }
        }

        for (int i_tier = 0; i_tier < n_tier; ++i_tier) {
            vec_h_n_electrons[i_tier]->Fill(vec_n_electrons[i_tier]);
            if (vec_n_electrons[i_tier] == 0) {
                vec_mean_x[i_tier] = vec_mean_y[i_tier] = vec_mean_z[i_tier] =
                    std::numeric_limits<double>::quiet_NaN();
                continue;
            }
            vec_mean_x[i_tier] /= vec_n_electrons[i_tier];
            vec_mean_y[i_tier] /= vec_n_electrons[i_tier];
            vec_mean_z[i_tier] /= vec_n_electrons[i_tier];
            const double drift_length = vec_tier_center->at(i_tier) - vec_tier_lower->front();
            // sigma^2 = pitch^2 * L / (1 mm * N)，当前所有长度均为 mm。
            vec_position_variance[i_tier] = pitch * pitch * drift_length / vec_n_electrons[i_tier];
            vec_h_mean_x[i_tier]->Fill(vec_mean_x[i_tier]);
            vec_h_mean_y[i_tier]->Fill(vec_mean_y[i_tier]);
            vec_h_mean_z[i_tier]->Fill(vec_mean_z[i_tier]);
            vec_pos_res_x[i_tier] = vec_mean_x[i_tier] -
                (true_bx + true_kx * vec_tier_center->at(i_tier));
            vec_pos_res_y[i_tier] = vec_mean_y[i_tier] -
                (true_by + true_ky * vec_tier_center->at(i_tier));
            vec_h_pos_res_x[i_tier]->Fill(vec_pos_res_x[i_tier]);
            vec_h_pos_res_y[i_tier]->Fill(vec_pos_res_y[i_tier]);
        }

        std::vector<double> vec_fit_z, vec_fit_x, vec_fit_y, vec_fit_err;
        for (int i_tier = 0; i_tier < n_tier; ++i_tier) {
            if (vec_n_electrons[i_tier] == 0) continue;
            vec_fit_z.push_back(vec_tier_center->at(i_tier));
            vec_fit_x.push_back(vec_mean_x[i_tier]);
            vec_fit_y.push_back(vec_mean_y[i_tier]);
            vec_fit_err.push_back(std::sqrt(vec_position_variance[i_tier]));
        }

        const auto fit_result_x = track_fit_mc(vec_fit_z, vec_fit_x, vec_fit_err);
        const auto fit_result_y = track_fit_mc(vec_fit_z, vec_fit_y, vec_fit_err);
        if (std::isfinite(fit_result_x[1]) && std::isfinite(fit_result_y[1])) {
            fit_kx = fit_result_x[1];
            fit_ky = fit_result_y[1];
            const double fit_bx = fit_result_x[2];
            const double fit_by = fit_result_y[2];
            slope_res_x = fit_kx - true_kx;
            slope_res_y = fit_ky - true_ky;
            middle_res_x = fit_bx + fit_kx * gap / 2. -
                           (true_bx + true_kx * gap / 2.);
            middle_res_y = fit_by + fit_ky * gap / 2. -
                           (true_by + true_ky * gap / 2.);
            h_slope_res_x.Fill(slope_res_x);
            h_slope_res_y.Fill(slope_res_y);
            h_middle_res_x.Fill(middle_res_x);
            h_middle_res_y.Fill(middle_res_y);
        } else {
            fit_kx = fit_ky = slope_res_x = slope_res_y =
                middle_res_x = middle_res_y =
                    std::numeric_limits<double>::quiet_NaN();
        }
        t_result.Fill();
    }

    TCanvas c_mc("MCtrue", "MC truth", 1600, 1300);
    c_mc.Divide(4, n_tier);
    for (int i_tier = 0; i_tier < n_tier; ++i_tier) {
        TH1D* hists[] = {vec_h_n_electrons[i_tier], vec_h_mean_x[i_tier],
                         vec_h_mean_y[i_tier], vec_h_mean_z[i_tier]};
        for (int i_col = 0; i_col < 4; ++i_col) {
            c_mc.cd(4 * i_tier + i_col + 1);
            hists[i_col]->Draw("HIST");
            hists[i_col]->Write();
        }
    }
    t_result.Write();
    c_mc.Write();

    TCanvas c_mc_residual("MCtrueResidual", "MC truth residuals", 1000, 300 * (n_tier + 2));
    c_mc_residual.Divide(2, n_tier + 2);
    for (int i_tier = 0; i_tier < n_tier; ++i_tier) {
        c_mc_residual.cd(2 * i_tier + 1);
        vec_h_pos_res_x[i_tier]->Draw("HIST");
        vec_h_pos_res_x[i_tier]->Write();
        c_mc_residual.cd(2 * i_tier + 2);
        vec_h_pos_res_y[i_tier]->Draw("HIST");
        vec_h_pos_res_y[i_tier]->Write();
    }
    c_mc_residual.cd(2 * n_tier + 1);
    h_slope_res_x.Draw("HIST");
    c_mc_residual.cd(2 * n_tier + 2);
    h_slope_res_y.Draw("HIST");
    c_mc_residual.cd(2 * n_tier + 3);
    h_middle_res_x.Draw("HIST");
    c_mc_residual.cd(2 * n_tier + 4);
    h_middle_res_y.Draw("HIST");
    h_slope_res_x.Write();
    h_slope_res_y.Write();
    h_middle_res_x.Write();
    h_middle_res_y.Write();
    c_mc_residual.Write();
    file_out.cd();
    TNamed named_length_unit("lengthUnit", "mm");
    named_length_unit.Write();
    file_out.Close();
    std::cout << "已统计 " << t_primary->GetEntries() << " 个事例。" << std::endl;
    return 0;
}

#ifndef __CLING__
int main(int argc, char** argv) {
    return MCtrue(argc > 1 ? argv[1] : "data/sim/track/events.root",
                  argc > 2 ? argv[2] : "result/sim/MCtrue.root");
}
#endif
