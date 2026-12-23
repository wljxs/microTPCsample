#include "../SeStripSolver_AIinit.h"

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <iostream>

// 输入：preparedFile 的 data/validation 含 event、layer、ne、x0、y0、xe1、ye1、x_wave[5][28]、
// y_wave[5][28]。本宏为 area_centroid 基线：每根物理条 s=0..4 对 j=1..27 求和得面积权重
// q_s，条中心 (s+0.5)*0.40 mm；signed 用全部 q_s，clipped 将负 q_s 截零；
// |denom|<=1e-12（clipped 为 denom<=1e-12）记无效不纳入统计。位置误差统一 μm。
void garfield_se_strip_xy_ols_area_centroid_AIinit(const char* prepared_file, const char* output_file) {
    using namespace SeStrip;
    TFile file_prepared(prepared_file, "READ");
    const auto* p_prepare_status = file_prepared.Get<TNamed>("data/prepare_status");
    auto* t_validation = file_prepared.Get<TTree>("data/validation");
    if (file_prepared.IsZombie() || !p_prepare_status || !t_validation ||
        TString(p_prepare_status->GetTitle()) != "success") {
        std::cerr << "无法读取单电子单读出条验证事例：" << prepared_file << '\n';
        return;
    }
    SeValidationEvent event_data;
    bind_se_validation_event(*t_validation, event_data);
    const Long64_t validation_count = t_validation->GetEntries();
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建 area_centroid 输出：" << output_file << '\n';
        return;
    }
    auto* dir_data = file_out.mkdir("data");
    begin_se_method_data(
        dir_data, "area_centroid", prepared_file, nullptr,
        "物理条 s=0..4 中心 (s+0.5)*0.40 mm；q_s=Σ_{j=1..27} wave_s[j]；"
        "signed 质心 x_hat=Σ q_s*x_s/Σ q_s；clipped 将负 q_s 截零；"
        "signed 在 |Σq_s|<=1e-12、clipped 在 Σmax(q_s,0)<=1e-12 时无效并排除统计；"
        "x0/y0 为逐层与总计初始位置真值，xe1/ye1 为总计终点位置真值；位置残差单位 μm。");
    SeEventResult result;
    TTree t_events("events", "逐验证事例 area_centroid 位置重建");
    bind_se_event_result_branches(t_events, event_data, result, false, false);
    SeValidationStats stats;
    // ===== 1. 逐验证事例计算 X/Y signed 与 clipped 面积质心 =====
    for (Long64_t i_entry = 0; i_entry < validation_count; ++i_entry) {
        t_validation->GetEntry(i_entry);
        const double (*arr_waves[2])[kSamples] = {event_data.arr_x_wave, event_data.arr_y_wave};
        SeStripReco arr_reco[2];
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            SeCentroidAccumulator accumulator;
            for (int i_strip = 0; i_strip < kStrips; ++i_strip) {
                double area = 0.;
                for (int i_sample = 1; i_sample < kSamples; ++i_sample)
                    area += arr_waves[i_dir][i_strip][i_sample];
                accumulator.add_weight(area, (i_strip + 0.5) * kPitchMm);
            }
            arr_reco[i_dir] = accumulator.finish(false);
        }
        record_se_event(stats, event_data, arr_reco, false);
        update_se_event_result(result, arr_reco, false);
        t_events.Fill();
    }
    t_events.Write();
    dir_data->cd();
    // ===== 2. 写 X/Y、signed/clipped、逐层与总计位置统计 =====
    write_se_position_summary(dir_data, "area_centroid", stats);
    write_se_method_tail(file_out, dir_data, "area_centroid", output_file, validation_count, 0, 0, 0);
}
