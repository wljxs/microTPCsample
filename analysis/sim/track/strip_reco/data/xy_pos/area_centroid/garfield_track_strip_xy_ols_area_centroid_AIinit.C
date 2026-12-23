#include "../StripNormalSolver_AIinit.h"

#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <algorithm>
#include <iostream>
#include <TSystem.h>

// 输入：preparedFile 的 data/events 含 event、x_wave/y_wave[nStrips][28]；
// data 含 pitch（条距 mm）与 n_strips（条数 <=32）。
// 每条取 area=Σ_{j=1..27} w_s[j]，条中心 (s+0.5)*pitch 按 max(area,0) 加权得主 track；
// 分母<=1e-12 写 quiet_NaN()，events 仅含 event、x/y_track_mm 3 Branch。
void garfield_track_strip_xy_ols_area_centroid_AIinit(const char* prepared_file,
                                                     const char* output_file) {
    using namespace Track1StripOls;
    TFile prepared(prepared_file, "READ");
    auto* prepared_events = prepared.Get<TTree>("data/events");
    const auto* pitch_param = prepared.Get<TParameter<double>>("data/pitch");
    const auto* strip_param = prepared.Get<TParameter<int>>("data/n_strips");
    if (prepared.IsZombie() || !prepared_events || !pitch_param || !strip_param) {
        std::cerr << "无法读取径迹单读出条准备事例：" << prepared_file << '\n';
        return;
    }
    const double pitch = pitch_param->GetVal();
    const int n_strips = strip_param->GetVal();
    int event = 0;
    double x_wave[kMaxStrips][kNSamples]{};
    double y_wave[kMaxStrips][kNSamples]{};
    bind_normal_wave_inputs(*prepared_events, event, x_wave, y_wave);
    const Long64_t count = prepared_events->GetEntries();
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建 area_centroid 输出：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("solve_status", "failed").Write();
    TNamed("method_name", "area_centroid").Write();
    TNamed("prepared_file", prepared_file).Write();
    TNamed("definition",
           "a_s=sum_{j=1..27} w_s[j]；条中心 (s+0.5)*pitch 按 max(a_s,0) 加权质心；"
           "分母<=1e-12 写 quiet_NaN()；events 含 event、x/y_track_mm。")
        .Write();
    TTree events("events", "逐事例 area_centroid 条级面积质心 track 位置");
    double track_pos[2] = {QuietNaN(), QuietNaN()};
    events.Branch("event", &event);
    events.Branch("x_track_mm", &track_pos[0]);
    events.Branch("y_track_mm", &track_pos[1]);
    for (Long64_t entry = 0; entry < count; ++entry) {
        prepared_events->GetEntry(entry);
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            track_pos[i_dir] = QuietNaN();
            const double (*wave)[kNSamples] = i_dir == 0 ? x_wave : y_wave;
            double denominator = 0.;
            double numerator = 0.;
            for (int i_strip = 0; i_strip < n_strips; ++i_strip) {
                double area = 0.;
                for (int i_sample = 1; i_sample < kNSamples; ++i_sample)
                    area += wave[i_strip][i_sample];
                const double weight = std::max(0., area);
                const double center = (i_strip + 0.5) * pitch;
                denominator += weight;
                numerator += weight * center;
            }
            if (denominator > kPositionDenominator)
                track_pos[i_dir] = numerator / denominator;
        }
        events.Fill();
    }
    events.Write();
    data->cd();
    TParameter<Long64_t>("count", count).Write();
    TParameter<int>("has_layers", 0).Write();
    TParameter<int>("has_charge", 0).Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存 area_centroid 输出：" << output_file << '\n';
        return;
    }
    data->cd();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
}
