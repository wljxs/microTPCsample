#include "../StripNormalSolver_AIinit.h"

#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <algorithm>
#include <filesystem>
#include <iostream>

// 输入：preparedFile 的 data/events 含 event、x_wave/y_wave[nStrips][28]；
// data 含 pitch（条距 mm）与 n_strips（条数 <=32）。
// 每条取 area=Σ_{j=1..27} w_s[j]，条中心 (s+0.5)*pitch 按 max(area,0) 加权得主 track；
// 分母<=1e-12 写 quiet_NaN()，events 仅含 event、x/y_track_mm 3 Branch。
void garfield_track_strip_xy_ols_area_centroid_AIinit(const char* preparedFile,
                                                     const char* outputFile) {
    using namespace Track1StripOls;
    TFile prepared(preparedFile, "READ");
    auto* preparedEvents = prepared.Get<TTree>("data/events");
    const auto* pitchParam = prepared.Get<TParameter<double>>("data/pitch");
    const auto* stripParam = prepared.Get<TParameter<int>>("data/n_strips");
    if (prepared.IsZombie() || !preparedEvents || !pitchParam || !stripParam) {
        std::cerr << "无法读取径迹单读出条准备事例：" << preparedFile << '\n';
        return;
    }
    const double pitch = pitchParam->GetVal();
    const int nStrips = stripParam->GetVal();
    int event = 0;
    double xWave[kMaxStrips][kNSamples]{};
    double yWave[kMaxStrips][kNSamples]{};
    BindNormalWaveInputs(*preparedEvents, event, xWave, yWave);
    const Long64_t count = preparedEvents->GetEntries();
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建 area_centroid 输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("solve_status", "failed").Write();
    TNamed("method_name", "area_centroid").Write();
    TNamed("prepared_file", preparedFile).Write();
    TNamed("definition",
           "a_s=sum_{j=1..27} w_s[j]；条中心 (s+0.5)*pitch 按 max(a_s,0) 加权质心；"
           "分母<=1e-12 写 quiet_NaN()；events 含 event、x/y_track_mm。")
        .Write();
    TTree events("events", "逐事例 area_centroid 条级面积质心 track 位置");
    double trackPos[2] = {QuietNaN(), QuietNaN()};
    events.Branch("event", &event);
    events.Branch("x_track_mm", &trackPos[0]);
    events.Branch("y_track_mm", &trackPos[1]);
    for (Long64_t entry = 0; entry < count; ++entry) {
        preparedEvents->GetEntry(entry);
        for (int direction = 0; direction < 2; ++direction) {
            trackPos[direction] = QuietNaN();
            const double (*wave)[kNSamples] = direction == 0 ? xWave : yWave;
            double denominator = 0.;
            double numerator = 0.;
            for (int strip = 0; strip < nStrips; ++strip) {
                double area = 0.;
                for (int sample = 1; sample < kNSamples; ++sample)
                    area += wave[strip][sample];
                const double weight = std::max(0., area);
                const double center = (strip + 0.5) * pitch;
                denominator += weight;
                numerator += weight * center;
            }
            if (denominator > kPositionDenominator)
                trackPos[direction] = numerator / denominator;
        }
        events.Fill();
    }
    events.Write();
    data->cd();
    TParameter<Long64_t>("count", count).Write();
    TParameter<int>("has_layers", 0).Write();
    TParameter<int>("has_charge", 0).Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存 area_centroid 输出：" << outputFile << '\n';
        return;
    }
    data->cd();
    TNamed("solve_status", "success").Write("", TObject::kOverwrite);
}
