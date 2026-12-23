// 位置相关逐条重建统一准备入口：
// 从 data/template/ 读取交点原电流表与 A5/中心条标定（调用 analysis/common/StripResponse_AIinit.C），
// 按需读取 data/sim/ 下的逐角径迹 ADC 波形与真值，统一输出单个 prepared.root 与 prepare_meta.json。
//
// 运行（从仓库根目录）：
//   root -l -b -q 'analysis/sim/track/strip_reco/posrelation/data/garfield_posrelation_prepare_AIinit.C+("analysis/sim/track/strip_reco/posrelation/config/default_AIinit.json")'

#include "PosRelationUtils_AIinit.h"

#include <TRandom3.h>

#include <cmath>
#include <sys/stat.h>
#include <fstream>
#include <iostream>
#include <vector>

void garfield_posrelation_prepare_AIinit(
    const char* config_path = "analysis/sim/track/strip_reco/posrelation/config/default_AIinit.json",
    const char* output_file = "") {
    using namespace PosRelation;

    const Config cfg = load_config(config_path ? config_path : "");
    const TString out_path = (output_file && *output_file)
                                 ? TString(output_file)
                                 : TString::Format("%s/prepared.root", cfg.outputDir.c_str());
    gSystem->mkdir(gSystem->DirName(out_path.Data()), true);

    // ===== 1. 准备五层模板与标定（复用 analysis/common/StripResponse_AIinit.C） =====
    if (!cfg.templateDir.empty()) {
        TString template_dir_abs(cfg.templateDir.c_str());
        if (!template_dir_abs.BeginsWith("/"))
            template_dir_abs = TString::Format("%s/%s", gSystem->WorkingDirectory(), template_dir_abs.Data());
        setenv("TEMPLATE_ROOT", template_dir_abs.Data(), 1);
    }
    const auto tables = StripResponse::LoadLayerTables(cfg.shards, cfg.gridBins);
    const auto cal = StripResponse::LoadCalibration(tables.z);

    const size_t n_cells = tables.count.size();
    std::vector<double> vec_weighted(n_cells * kAdcPts, 0.0);
    std::vector<double> vec_unweighted(n_cells * kAdcPts, 0.0);
    for (size_t i_cell = 0; i_cell < n_cells; ++i_cell) {
        const double inv_weight = 1.0 / tables.sumFNe[i_cell];
        const double inv_unweighted = 1.0 / tables.sumNe[i_cell];
        for (int i_pt = 0; i_pt < kAdcPts; ++i_pt) {
            const double adc_sum = tables.adcSum[i_cell * kAdcPts + i_pt];
            vec_weighted[i_cell * kAdcPts + i_pt] = adc_sum * inv_weight;
            vec_unweighted[i_cell * kAdcPts + i_pt] = adc_sum * inv_unweighted;
        }
    }
    StripResponse::OrientStrips(vec_weighted, cfg.gridBins, kAdcPts);
    StripResponse::OrientStrips(vec_unweighted, cfg.gridBins, kAdcPts);

    TFile file_out(out_path.Data(), "RECREATE");
    if (file_out.IsZombie()) throw std::runtime_error("Cannot create " + std::string(out_path.Data()));

    TTree t_templates("templates", "Prepared 27-point shaped strip response templates");
    double layer_edges[kLayers][6]{};
    double global_response[kAxes][kLayers][kAdcPts]{};
    double a5_response[kAxes][kLayers][kSubZ][8][5][kAdcPts]{};
    std::memcpy(layer_edges, tables.z, sizeof(layer_edges));
    std::memcpy(global_response, cal.globalAdc, sizeof(global_response));
    std::memcpy(a5_response, cal.a5Adc, sizeof(a5_response));
    t_templates.Branch("layer_edges_mm", layer_edges, "layer_edges_mm[5][6]/D");
    t_templates.Branch("global_response", global_response, "global_response[2][5][27]/D");
    t_templates.Branch("a5_response", a5_response, "a5_response[2][5][5][8][5][27]/D");
    t_templates.Branch("weighted_response", &vec_weighted);
    t_templates.Branch("unweighted_response", &vec_unweighted);
    t_templates.Fill();
    t_templates.Write();

    // ===== 2. 按需读取径迹模拟并加噪写入统一 events 树 =====
    TTree t_events("events", "Prepared strip ADC waveforms and truth");
    int out_event = 0, out_angle = 0;
    StripWaveforms mat_adc{};
    double true_mid[kAxes]{}, true_slope[kAxes]{}, true_charge[kAxes]{};
    t_events.Branch("event", &out_event);
    t_events.Branch("angle_deg", &out_angle);
    t_events.Branch("adc", mat_adc, "adc[2][20][27]/D");
    t_events.Branch("true_mid", true_mid, "true_mid[2]/D");
    t_events.Branch("true_slope", true_slope, "true_slope[2]/D");
    t_events.Branch("true_charge", true_charge, "true_charge[2]/D");

    TRandom3 rng(static_cast<UInt_t>(cfg.noiseSeed));
    int n_total_events = 0;

    for (int angle : cfg.anglesDeg) {
        int n_saved_for_angle = 0;
        for (int i_part = 0; i_part < 10; ++i_part) {
            if (cfg.maxEventsPerAngle > 0 && n_saved_for_angle >= cfg.maxEventsPerAngle) break;
            const TString track_path =
                TString::Format("%s/y%d/part%02d/events.root", cfg.simDir.c_str(), angle, i_part);
            FileStat_t track_stat;
            if (gSystem->GetPathInfo(track_path.Data(), track_stat) != 0 || !S_ISREG(track_stat.fMode)) continue;

            TFile file_track(track_path.Data(), "READ");
            auto* t_tree = file_track.Get<TTree>("tree");
            if (file_track.IsZombie() || !t_tree)
                throw std::runtime_error("Invalid track file: " + std::string(track_path.Data()));

            int event = 0;
            std::vector<int>* vec_axis = nullptr;
            std::vector<int>* vec_strip = nullptr;
            std::vector<double>* vec_adc = nullptr;
            std::vector<double>* vec_t = nullptr;
            double true_mid_x = 0, true_mid_y = 0, true_slope_x = 0, true_slope_y = 0;
            std::vector<double>* vec_tier_ne = nullptr;
            t_tree->SetBranchAddress("event", &event);
            t_tree->SetBranchAddress("types", &vec_axis);
            t_tree->SetBranchAddress("stripIDs", &vec_strip);
            t_tree->SetBranchAddress("waveforms_adc", &vec_adc);
            t_tree->SetBranchAddress("t_adc", &vec_t);
            if (t_tree->GetBranch("true_mid_x")) t_tree->SetBranchAddress("true_mid_x", &true_mid_x);
            if (t_tree->GetBranch("true_mid_y")) t_tree->SetBranchAddress("true_mid_y", &true_mid_y);
            if (t_tree->GetBranch("true_slope_x")) t_tree->SetBranchAddress("true_slope_x", &true_slope_x);
            if (t_tree->GetBranch("true_slope_y")) t_tree->SetBranchAddress("true_slope_y", &true_slope_y);
            if (t_tree->GetBranch("tier_avalanche_ne")) t_tree->SetBranchAddress("tier_avalanche_ne", &vec_tier_ne);

            const Long64_t n_entries = t_tree->GetEntries();
            for (Long64_t i_entry = 0; i_entry < n_entries; ++i_entry) {
                if (cfg.maxEventsPerAngle > 0 && n_saved_for_angle >= cfg.maxEventsPerAngle) break;
                t_tree->GetEntry(i_entry);
                std::memset(mat_adc, 0, sizeof(mat_adc));
                if (vec_axis && vec_strip && vec_adc && vec_t && vec_t->size() == 28 &&
                    vec_adc->size() == vec_axis->size() * 28) {
                    for (size_t i_hit = 0; i_hit < vec_axis->size(); ++i_hit) {
                        const int i_axis = (*vec_axis)[i_hit], i_strip = (*vec_strip)[i_hit];
                        if (i_axis < 0 || i_axis >= kAxes || i_strip < 0 || i_strip >= kStrips) continue;
                        const double sign = (i_axis == 1) ? -1.0 : 1.0;
                        for (int i_pt = 1; i_pt <= kAdcPts; ++i_pt) {
                            mat_adc[i_axis][i_strip][i_pt - 1] = sign * (*vec_adc)[i_hit * 28 + i_pt];
                        }
                    }
                }
                if (cfg.noiseAdc > 0.0) {
                    for (int i_axis = 0; i_axis < kAxes; ++i_axis)
                        for (int i_strip = 0; i_strip < kStrips; ++i_strip)
                            for (int i_pt = 0; i_pt < kAdcPts; ++i_pt)
                                mat_adc[i_axis][i_strip][i_pt] += rng.Gaus(0.0, cfg.noiseAdc);
                }
                out_event = i_part * 1000 + event;
                out_angle = angle;
                true_mid[0] = true_mid_x;
                true_mid[1] = true_mid_y;
                true_slope[0] = true_slope_x;
                true_slope[1] = true_slope_y;
                const double sum_q =
                    vec_tier_ne ? std::accumulate(vec_tier_ne->begin(), vec_tier_ne->end(), 0.0) : 0.0;
                true_charge[0] = sum_q;
                true_charge[1] = sum_q;
                t_events.Fill();
                ++n_saved_for_angle;
                ++n_total_events;
            }
        }
    }
    t_events.Write();

    TParameter<int>("shards", cfg.shards).Write();
    TParameter<int>("grid_bins", cfg.gridBins).Write();
    TParameter<double>("noise_adc", cfg.noiseAdc).Write();
    TParameter<int>("total_events", n_total_events).Write();
    TNamed("config_path", config_path ? config_path : "").Write();
    file_out.Close();

    // 同步写出 JSON 元数据标注
    nlohmann::json meta = {
        {"prepared_root", std::string(out_path.Data())},
        {"config_path", config_path ? config_path : ""},
        {"shards", cfg.shards},
        {"grid_bins", cfg.gridBins},
        {"width_um", 800 / cfg.gridBins},
        {"noise_adc", cfg.noiseAdc},
        {"total_events", n_total_events},
        {"angles_deg", cfg.anglesDeg},
    };
    const TString meta_path = TString::Format("%s/prepare_meta.json", gSystem->DirName(out_path.Data()));
    std::ofstream file_meta(meta_path.Data());
    file_meta << meta.dump(2) << '\n';
    std::cout << "[garfield_posrelation_prepare_AIinit] wrote " << out_path.Data()
              << " (shards=" << cfg.shards << ", bins=" << cfg.gridBins << ", events=" << n_total_events << ")"
              << std::endl;
}
