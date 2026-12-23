// 读取 8 个斜入射 run（10°/20°/30°/40° × -250 V/-500 V）已保存的
// DeconvAnalysis_t0.root（resolution 树），绘制双电压跨角度的位置与角度分辨率对比图。
// 用法（在仓库根目录执行）：
//   root -l -b -q 'analysis/exp/scripts/plot_angle_voltage_summary_AIinit.C()'
//   root -l -b -q 'analysis/exp/scripts/plot_angle_voltage_summary_AIinit.C("result/exp/study/angle_scan")'

#include <TAxis.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TMultiGraph.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>
#include <TTree.h>

#include <cstdio>
#include <cstring>
#include <vector>

namespace {

struct DirectionResolution {
    int count_ = 0;
    double pos_sigma_ = 0.;
    double pos_sigma_err_ = 0.;
    double pos_rms_ = 0.;
    double ang_sigma_ = 0.;
    double ang_sigma_err_ = 0.;
    double ang_rms_ = 0.;
    bool is_pos_valid_ = false;
    bool is_ang_valid_ = false;
};

struct Point3 {
    double x_ = 0.;
    double y_ = 0.;
    double ey_ = 0.;
};

struct GraphStyle {
    int color_ = 1;
    int marker_ = 20;
    int line_style_ = 1;
    const char* label_ = "";
};

struct VoltageSeries {
    int volt_ = 0;
    int vec_angles_[4] = {};
    int vec_runs_[4] = {};
};

struct ConditionResult {
    bool is_ok_ = false;
    DirectionResolution vec_res_[2];
    bool is_found_[2] = {false, false};
};

bool load_resolution(const char* base_dir, int run_id, DirectionResolution vec_out[2], bool is_found[2]) {
    vec_out[0] = DirectionResolution();
    vec_out[1] = DirectionResolution();
    is_found[0] = false;
    is_found[1] = false;
    const TString path = TString::Format("%s/%dt/DeconvAnalysis_t0.root", base_dir, run_id);
    if (gSystem->AccessPathName(path)) {
        return false;
    }

    TFile file_in(path.Data(), "READ");
    if (file_in.IsZombie()) {
        return false;
    }

    TTree* t_res = file_in.Get<TTree>("resolution");
    if (!t_res || t_res->GetEntries() < 2) {
        return false;
    }

    int type = 0;
    int count = 0;
    double position_sigma = 0.;
    double position_sigma_error = 0.;
    double position_rms = 0.;
    double angle_sigma = 0.;
    double angle_sigma_error = 0.;
    double angle_rms = 0.;
    bool is_position_fit_valid = false;
    bool is_angle_fit_valid = false;

    t_res->SetBranchAddress("type", &type);
    t_res->SetBranchAddress("count", &count);
    t_res->SetBranchAddress("positionSigma", &position_sigma);
    t_res->SetBranchAddress("positionSigmaError", &position_sigma_error);
    t_res->SetBranchAddress("positionRMS", &position_rms);
    t_res->SetBranchAddress("angleSigma", &angle_sigma);
    t_res->SetBranchAddress("angleSigmaError", &angle_sigma_error);
    t_res->SetBranchAddress("angleRMS", &angle_rms);
    t_res->SetBranchAddress("positionFitValid", &is_position_fit_valid);
    t_res->SetBranchAddress("angleFitValid", &is_angle_fit_valid);

    bool has_any = false;
    const Long64_t n_entries = t_res->GetEntries();
    for (Long64_t i_evt = 0; i_evt < n_entries; ++i_evt) {
        if (t_res->GetEntry(i_evt) <= 0) {
            continue;
        }
        DirectionResolution res;
        res.count_ = count;
        res.pos_sigma_ = position_sigma * 1.e3;       // mm -> um
        res.pos_sigma_err_ = position_sigma_error * 1.e3;
        res.pos_rms_ = position_rms * 1.e3;
        res.ang_sigma_ = angle_sigma;                 // deg
        res.ang_sigma_err_ = angle_sigma_error;
        res.ang_rms_ = angle_rms;
        res.is_pos_valid_ = is_position_fit_valid;
        res.is_ang_valid_ = is_angle_fit_valid;
        if (type >= 0 && type < 2) {
            vec_out[type] = res;
            is_found[type] = true;
        }
        has_any = true;
    }
    t_res->ResetBranchAddresses();
    return has_any;
}

TGraphErrors* make_graph(const std::vector<Point3>& vec_points, const char* name, const char* title,
                         int color, int marker, int line_style = 1) {
    TGraphErrors* g_curve = new TGraphErrors(static_cast<int>(vec_points.size()));
    g_curve->SetName(name);
    g_curve->SetTitle(title);
    for (size_t i_pt = 0; i_pt < vec_points.size(); ++i_pt) {
        g_curve->SetPoint(static_cast<int>(i_pt), vec_points[i_pt].x_, vec_points[i_pt].y_);
        g_curve->SetPointError(static_cast<int>(i_pt), 0.0, vec_points[i_pt].ey_);
    }
    g_curve->SetLineColor(color);
    g_curve->SetMarkerColor(color);
    g_curve->SetMarkerStyle(marker);
    g_curve->SetMarkerSize(1.2);
    g_curve->SetLineWidth(2);
    g_curve->SetLineStyle(line_style);
    return g_curve;
}

} // namespace

void plot_angle_voltage_summary_AIinit(const char* base_dir = "result/exp/study/angle_scan") {
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);

    const TString base_path(base_dir);
    const TString out_png = base_path + "/angle_voltage_resolution_summary_AIinit.png";
    const TString out_pdf = base_path + "/angle_voltage_resolution_summary_AIinit.pdf";
    const TString out_root = base_path + "/angle_voltage_resolution_summary_AIinit.root";

    // (voltage_V, angles_deg[4], run_ids[4])
    const VoltageSeries kSeries[2] = {
        {250, {10, 20, 30, 40}, {384, 334, 366, 346}},
        {500, {10, 20, 30, 40}, {388, 338, 370, 350}},
    };

    // ===== 1. 读取各角度与电压条件下的分辨率汇总表并打印 =====
    ConditionResult mat_results[2][4];
    std::printf("=== Angle x Voltage Resolution Summary ===\n");
    for (int i_voltage = 0; i_voltage < 2; ++i_voltage) {
        for (int i_angle = 0; i_angle < 4; ++i_angle) {
            const int volt = kSeries[i_voltage].volt_;
            const int deg = kSeries[i_voltage].vec_angles_[i_angle];
            const int run = kSeries[i_voltage].vec_runs_[i_angle];
            if (!load_resolution(base_dir, run, mat_results[i_voltage][i_angle].vec_res_,
                                 mat_results[i_voltage][i_angle].is_found_)) {
                std::printf("  %2d deg, -%d V (run%d): MISSING/FAILED\n", deg, volt, run);
                continue;
            }
            mat_results[i_voltage][i_angle].is_ok_ = true;
            const char* dir_names[2] = {"X", "Y"};
            for (int i_dir = 0; i_dir < 2; ++i_dir) {
                if (!mat_results[i_voltage][i_angle].is_found_[i_dir]) {
                    continue;
                }
                const DirectionResolution& res = mat_results[i_voltage][i_angle].vec_res_[i_dir];
                std::printf(
                    "  %2d deg, -%d V (run%d) %s: "
                    "N=%4d | "
                    "posGaus=%6.2f+/-%4.2f um "
                    "(RMS=%6.2f um) | "
                    "angGaus=%5.3f+/-%5.3f deg "
                    "(RMS=%5.3f deg)\n",
                    deg, volt, run, dir_names[i_dir],
                    res.count_,
                    res.pos_sigma_, res.pos_sigma_err_,
                    res.pos_rms_,
                    res.ang_sigma_, res.ang_sigma_err_,
                    res.ang_rms_);
            }
        }
    }

    // ===== 2. 绘制双电压跨角度分辨率对比 =====
    TCanvas* c_summary = new TCanvas(
        "cAngleVoltageSummary",
        "Y-direction micro-TPC Resolution vs Incident Angle (-250 V vs -500 V)",
        1400, 560);
    c_summary->Divide(2, 1);

    struct PanelSpec {
        int pad_idx_;
        int dir_idx_;
        const char* dir_name_;
        const char* quantity_;
        const char* title_;
        double ymin_;
        double ymax_;
    };

    // 旋转轴为 X 轴，仅 Y 方向为斜入射角度扫描（X 始终为 0° 直入射，不按角度画曲线）。
    const PanelSpec kPanels[2] = {
        {1, 1, "Y", "pos",
         "Y Position Resolution vs Incident Angle;Incident angle [deg];Position resolution [#mum]",
         40.0, 260.0},
        {2, 1, "Y", "ang",
         "Y Angle Resolution vs Incident Angle;Incident angle [deg];Angle resolution [deg]",
         1.0, 5.8},
    };

    // [电压序号][0=gaus, 1=rms]
    const GraphStyle kStyles[2][2] = {
        {{kBlue + 1, 20, 1, "-250 V Gaussian #sigma"},
         {kBlue + 1, 24, 2, "-250 V RMS"}},
        {{kRed + 1, 21, 1, "-500 V Gaussian #sigma"},
         {kRed + 1, 25, 2, "-500 V RMS"}},
    };

    std::vector<TGraphErrors*> vec_graphs;
    std::vector<TMultiGraph*> vec_multigraphs;
    std::vector<TLegend*> vec_legends;

    for (int i_panel = 0; i_panel < 2; ++i_panel) {
        const PanelSpec& panel = kPanels[i_panel];
        c_summary->cd(panel.pad_idx_);
        gPad->SetGrid(1, 1);
        gPad->SetLeftMargin(0.13);
        gPad->SetRightMargin(0.04);

        const TString mg_name = TString::Format("mg_%s_%s", panel.dir_name_, panel.quantity_);
        TMultiGraph* mg = new TMultiGraph(mg_name.Data(), panel.title_);
        vec_multigraphs.push_back(mg);

        TLegend* leg = new TLegend(0.15, 0.72, 0.55, 0.89);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetTextSize(0.032);
        vec_legends.push_back(leg);

        for (int i_voltage = 0; i_voltage < 2; ++i_voltage) {
            std::vector<Point3> vec_pts_sigma, vec_pts_rms;
            for (int i_angle = 0; i_angle < 4; ++i_angle) {
                const ConditionResult& cr = mat_results[i_voltage][i_angle];
                if (!cr.is_ok_) {
                    continue;
                }
                if (!cr.is_found_[panel.dir_idx_]) {
                    continue;
                }
                const DirectionResolution& res = cr.vec_res_[panel.dir_idx_];
                const double angle_deg = static_cast<double>(kSeries[i_voltage].vec_angles_[i_angle]);
                if (std::strcmp(panel.quantity_, "pos") == 0) {
                    if (res.is_pos_valid_) {
                        Point3 pt;
                        pt.x_ = angle_deg;
                        pt.y_ = res.pos_sigma_;
                        pt.ey_ = res.pos_sigma_err_;
                        vec_pts_sigma.push_back(pt);
                    }
                    Point3 pt_rms;
                    pt_rms.x_ = angle_deg;
                    pt_rms.y_ = res.pos_rms_;
                    pt_rms.ey_ = 0.0;
                    vec_pts_rms.push_back(pt_rms);
                } else {
                    if (res.is_ang_valid_) {
                        Point3 pt;
                        pt.x_ = angle_deg;
                        pt.y_ = res.ang_sigma_;
                        pt.ey_ = res.ang_sigma_err_;
                        vec_pts_sigma.push_back(pt);
                    }
                    Point3 pt_rms;
                    pt_rms.x_ = angle_deg;
                    pt_rms.y_ = res.ang_rms_;
                    pt_rms.ey_ = 0.0;
                    vec_pts_rms.push_back(pt_rms);
                }
            }

            for (int i_mode = 0; i_mode < 2; ++i_mode) {
                const std::vector<Point3>& vec_points = (i_mode == 0) ? vec_pts_sigma : vec_pts_rms;
                if (vec_points.empty()) {
                    continue;
                }
                const char* mode_name = (i_mode == 0) ? "gaus" : "rms";
                const GraphStyle& style = kStyles[i_voltage][i_mode];
                const TString g_name = TString::Format("g_%s_%s_%d_%s", panel.dir_name_, panel.quantity_,
                                                       kSeries[i_voltage].volt_, mode_name);
                TGraphErrors* g_curve = make_graph(vec_points, g_name.Data(), style.label_, style.color_,
                                                   style.marker_, style.line_style_);
                mg->Add(g_curve, "LP");
                leg->AddEntry(g_curve, style.label_, "lp");
                vec_graphs.push_back(g_curve);
            }
        }

        mg->Draw("A");
        if (mg->GetXaxis()) {
            mg->GetXaxis()->SetLimits(5.0, 45.0);
        }
        mg->SetMinimum(panel.ymin_);
        mg->SetMaximum(panel.ymax_);
        leg->Draw();
    }

    c_summary->Update();
    c_summary->SaveAs(out_png.Data());
    c_summary->SaveAs(out_pdf.Data());

    TFile file_out(out_root.Data(), "RECREATE");
    if (!file_out.IsZombie()) {
        file_out.cd();
        c_summary->Write();
        for (size_t i_graph = 0; i_graph < vec_graphs.size(); ++i_graph) {
            vec_graphs[i_graph]->Write();
        }
        file_out.Close();
    }

    std::printf("SAVED: %s, %s and %s\n",
                out_png.Data(), out_pdf.Data(), out_root.Data());
}
