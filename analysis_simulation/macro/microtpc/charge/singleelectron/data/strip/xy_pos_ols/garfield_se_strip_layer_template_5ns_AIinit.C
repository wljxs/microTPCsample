#include <TDirectory.h>
#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <vector>

namespace {
constexpr int kSamples5ns = 140;
constexpr int kLayers = 5;
constexpr int kStrips = 5;
constexpr int kUs = 8;
constexpr int kRefs = 3;
constexpr double kPitch = 0.40;
constexpr double kUHalf = 0.40;
constexpr double kVMin = 0.80;
constexpr double kVMax = 1.20;
constexpr double kTierLower[kLayers] = {
    0.1, 1.045181963678409, 2.090363927356818, 3.1355458910352274, 4.180727854713636};
constexpr double kTierUpper[kLayers] = {
    1.045181963678409, 2.090363927356818, 3.1355458910352274, 4.180727854713636, 5.0};
constexpr double kTierCenter[kLayers] = {
    0.5725909818392045, 1.5677729455176137, 2.6129549091960227, 3.6581368728744317,
    4.590363927356818};
}  // namespace

// 输入：preparedFile 的 data/training（24,896 条）含 layer、ne、x0、y0、x_wave_5ns/y_wave_5ns[5][140]
// （5 ns 采样，单位电子）。
// 输出：data/global_X(global_Y)/wave5ns 为参考条 s=2 的 140×5 平均波形；
// data/strip_layer_X(strip_layer_Y) 含 du_edges(9)/duCenters(8)/v_edges(6 或 5)/tier_lower/upper/center(5)
// 与逐格 cell_<iu>_<iv>/wave5ns(140×5，列 layer=0..4)；X 分 8×5 格（u=x0,v=y0），Y 分 8×4 格（u=y0,v=x0）。
// 层表取物理条 s=1..3（中心 (s+0.5)*0.40 mm），仅 |Δu|<0.40、f=1-|Δu|/0.40；
// 每格每层 wave5ns(m,l)=Σ_s w_s(m)/Σ(f*ne)。全精度 tier 界与 prepared/simulation_metadata 一致。
void garfield_se_strip_layer_template_5ns_AIinit(const char* preparedFile, const char* outputFile) {
    const int nVs[2] = {5, 4};
    TFile prepared(preparedFile, "READ");
    const auto* prepareStatus = prepared.Get<TNamed>("data/prepare_status");
    auto* training = prepared.Get<TTree>("data/training");
    if (prepared.IsZombie() || !prepareStatus || !training ||
        TString(prepareStatus->GetTitle()) != "success") {
        std::cerr << "无法读取单电子单读出条训练事例：" << preparedFile << '\n';
        return;
    }
    training->SetBranchStatus("*", 0);
    for (const char* name : {"layer", "ne", "x0", "y0", "x_wave_5ns", "y_wave_5ns"})
        training->SetBranchStatus(name, 1);
    int layer = 0;
    int ne = 0;
    double x0 = 0.;
    double y0 = 0.;
    double xWave5ns[kStrips][kSamples5ns]{};
    double yWave5ns[kStrips][kSamples5ns]{};
    training->SetBranchAddress("layer", &layer);
    training->SetBranchAddress("ne", &ne);
    training->SetBranchAddress("x0", &x0);
    training->SetBranchAddress("y0", &y0);
    training->SetBranchAddress("x_wave_5ns", &xWave5ns[0][0]);
    training->SetBranchAddress("y_wave_5ns", &yWave5ns[0][0]);
    const Long64_t trainingCount = training->GetEntries();
    // 全局参考条 s=2 的波形和与 Σne 分母
    TMatrixD globalNumerator[2] = {TMatrixD(kSamples5ns, kLayers),
                                   TMatrixD(kSamples5ns, kLayers)};
    globalNumerator[0].Zero();
    globalNumerator[1].Zero();
    std::array<std::array<double, kLayers>, 2> globalDenominator{};
    // 每格 140×5 分子矩阵与 5 层 Σ(f*ne) 分母，避免扁平 sample*nLayers+layer 索引
    struct CellAccumulator {
        TMatrixD numerator;
        std::array<double, kLayers> denominator{};
        CellAccumulator() : numerator(kSamples5ns, kLayers) {
            numerator.Zero();
        }
    };
    std::array<std::vector<std::vector<CellAccumulator>>, 2> tables;
    for (int direction = 0; direction < 2; ++direction) {
        tables[direction].resize(kUs);
        for (auto& row : tables[direction])
            row.resize(nVs[direction]);
    }
    for (Long64_t entry = 0; entry < trainingCount; ++entry) {
        training->GetEntry(entry);
        for (int direction = 0; direction < 2; ++direction) {
            const double (*wave)[kSamples5ns] = direction == 0 ? xWave5ns : yWave5ns;
            const double u0 = direction == 0 ? x0 : y0;
            const double v0 = direction == 0 ? y0 : x0;
            globalDenominator[direction][layer] += ne;
            for (int m = 0; m < kSamples5ns; ++m)
                globalNumerator[direction](m, layer) += wave[2][m];
            const int nv = nVs[direction];
            const int iv = std::clamp(
                static_cast<int>(std::floor((v0 - kVMin) / (kVMax - kVMin) * nv)), 0, nv - 1);
            for (int strip = 1; strip <= kRefs; ++strip) {
                const double stripCenter = (strip + 0.5) * kPitch;
                const double deltaU = u0 - stripCenter;
                if (!(std::abs(deltaU) < kUHalf))
                    continue;
                const double fraction = 1. - std::abs(deltaU) / kUHalf;
                const int iu = std::clamp(
                    static_cast<int>(std::floor((deltaU + kUHalf) / (2. * kUHalf) * kUs)),
                    0, kUs - 1);
                CellAccumulator& cell = tables[direction][iu][iv];
                cell.denominator[layer] += fraction * ne;
                for (int m = 0; m < kSamples5ns; ++m)
                    cell.numerator(m, layer) += wave[strip][m];
            }
        }
    }
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建单电子单读出条层模板文件：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("template_status", "failed").Write();
    TNamed("prepared_file", preparedFile).Write();
    TNamed("definition",
           "训练集逐事例取物理条 s=1..3（中心 0.60/1.00/1.40 mm）：仅 |Δu|<0.40、"
           "f=1-|Δu|/0.40、nu=8；X 正交 v=y0 分 5 格，Y 正交 v=x0 分 4 格；"
           "每格每层 wave5ns(m,l)=Σ_s w_s(m)/Σ(f*ne)（140 点 5 ns 波形，m=0..139）；"
           "全局表取参考条 s=2 的 Σ w_2(m)/Σ ne；tier_lower/upper/center 为五层 z 界与中心（mm），"
           "采用 simulation_metadata 全精度值。")
        .Write();
    for (int direction = 0; direction < 2; ++direction) {
        const char* axis = direction == 0 ? "X" : "Y";
        const int nv = nVs[direction];
        auto* globalDir = data->mkdir(TString::Format("global_%s", axis));
        globalDir->cd();
        TMatrixD globalWave(kSamples5ns, kLayers);
        for (int l = 0; l < kLayers; ++l) {
            const double denominator = globalDenominator[direction][l];
            for (int m = 0; m < kSamples5ns; ++m) {
                globalWave(m, l) = denominator > 0.
                                       ? globalNumerator[direction](m, l) / denominator
                                       : 0.;
            }
        }
        globalWave.Write("wave5ns");
        auto* tableDir = data->mkdir(TString::Format("strip_layer_%s", axis));
        tableDir->cd();
        TVectorD duEdges(kUs + 1);
        TVectorD vEdges(nv + 1);
        for (int iu = 0; iu <= kUs; ++iu)
            duEdges(iu) = -kUHalf + 2. * kUHalf * iu / kUs;
        for (int iv = 0; iv <= nv; ++iv)
            vEdges(iv) = kVMin + (kVMax - kVMin) * iv / nv;
        duEdges.Write("du_edges");
        vEdges.Write("v_edges");
        TVectorD duCenters(kUs);
        for (int iu = 0; iu < kUs; ++iu)
            duCenters(iu) = 0.5 * (duEdges(iu) + duEdges(iu + 1));
        duCenters.Write("duCenters");
        TVectorD lowerVec(kLayers);
        TVectorD upperVec(kLayers);
        TVectorD centerVec(kLayers);
        for (int l = 0; l < kLayers; ++l) {
            lowerVec(l) = kTierLower[l];
            upperVec(l) = kTierUpper[l];
            centerVec(l) = kTierCenter[l];
        }
        lowerVec.Write("tier_lower");
        upperVec.Write("tier_upper");
        centerVec.Write("tier_center");
        for (int iv = 0; iv < nv; ++iv) {
            for (int iu = 0; iu < kUs; ++iu) {
                const CellAccumulator& cell = tables[direction][iu][iv];
                TMatrixD wave(kSamples5ns, kLayers);
                for (int l = 0; l < kLayers; ++l) {
                    const double denominator = cell.denominator[l];
                    for (int m = 0; m < kSamples5ns; ++m) {
                        wave(m, l) = denominator > 0. ? cell.numerator(m, l) / denominator : 0.;
                    }
                }
                auto* cellDir = tableDir->mkdir(TString::Format("cell_%d_%d", iu, iv));
                cellDir->cd();
                wave.Write("wave5ns");
            }
        }
    }
    data->cd();
    TParameter<Long64_t>("training_count", trainingCount).Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存单电子单读出条层模板文件：" << outputFile << '\n';
        return;
    }
    data->cd();
    TNamed("template_status", "success").Write("", TObject::kOverwrite);
}
