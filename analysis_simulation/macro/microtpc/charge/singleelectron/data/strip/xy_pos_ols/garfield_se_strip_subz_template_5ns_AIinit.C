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
constexpr int kZSub = 10;
constexpr double kPitch = 0.40;
constexpr double kUHalf = 0.40;
constexpr double kVMin = 0.80;
constexpr double kVMax = 1.20;
constexpr double kTierLower[kLayers] = {0.1, 1.04518196, 2.09036393, 3.13554589, 4.18072785};
constexpr double kTierUpper[kLayers] = {1.04518196, 2.09036393, 3.13554589, 4.18072785, 5.0};
}  // namespace

// 输入：preparedFile 的 data/training（24,896 条）含 layer、ne、x0、y0、z0、
// x_wave_5ns/y_wave_5ns[5][140]（5 ns 采样，单位电子）。
// 输出：data/global_X(global_Y)/wave5ns 为参考条 s=2 的 140×5 平均波形；
// data/strip_subz_X(strip_subz_Y) 含 du_edges(9)/duCenters(8)/v_edges(6 或 5)/tier_lower/upper(5，
// 旧 zbin 8 位圆整界)/nz_sub=10、逐格 cell_<iu>_<iv>/wave5ns(140×50，列 layer*10+iz) 与
// cell_zbin_count(50)，父目录 cell_zbin_count(nCells×50，行 iv*8+iu 与旧 response zbin 一致)。
// 层表取物理条 s=1..3，仅 |Δu|<0.40、f=1-|Δu|/0.40；
// iz=clamp(floor((z0-lower)/(upper-lower)*10),0,9)，wave5ns(m,col)=Σ_s w_s(m)/Σ(f*ne)。
void garfield_se_strip_subz_template_5ns_AIinit(const char* preparedFile, const char* outputFile) {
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
    for (const char* name : {"layer", "ne", "x0", "y0", "z0", "x_wave_5ns", "y_wave_5ns"})
        training->SetBranchStatus(name, 1);
    int layer = 0;
    int ne = 0;
    double x0 = 0.;
    double y0 = 0.;
    double z0 = 0.;
    double xWave5ns[kStrips][kSamples5ns]{};
    double yWave5ns[kStrips][kSamples5ns]{};
    training->SetBranchAddress("layer", &layer);
    training->SetBranchAddress("ne", &ne);
    training->SetBranchAddress("x0", &x0);
    training->SetBranchAddress("y0", &y0);
    training->SetBranchAddress("z0", &z0);
    training->SetBranchAddress("x_wave_5ns", &xWave5ns[0][0]);
    training->SetBranchAddress("y_wave_5ns", &yWave5ns[0][0]);
    const Long64_t trainingCount = training->GetEntries();
    // 全局参考条 s=2 的波形和与 Σne 分母
    TMatrixD globalNumerator[2] = {TMatrixD(kSamples5ns, kLayers),
                                   TMatrixD(kSamples5ns, kLayers)};
    globalNumerator[0].Zero();
    globalNumerator[1].Zero();
    std::array<std::array<double, kLayers>, 2> globalDenominator{};
    // 每格 140×50 分子矩阵、[layer][iz] 分母与命中计数
    struct CellAccumulator {
        TMatrixD numerator;
        double denominator[kLayers][kZSub]{};
        Long64_t count[kLayers][kZSub]{};
        CellAccumulator() : numerator(kSamples5ns, kLayers * kZSub) {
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
            const int iz = std::clamp(
                static_cast<int>(std::floor(
                    (z0 - kTierLower[layer]) / (kTierUpper[layer] - kTierLower[layer]) * kZSub)),
                0, kZSub - 1);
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
                const int column = layer * kZSub + iz;
                cell.denominator[layer][iz] += fraction * ne;
                cell.count[layer][iz] += 1;
                for (int m = 0; m < kSamples5ns; ++m)
                    cell.numerator(m, column) += wave[strip][m];
            }
        }
    }
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建单电子单读出条 z 子桶模板文件：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("template_status", "failed").Write();
    TNamed("prepared_file", preparedFile).Write();
    TNamed("definition",
           "训练集逐事例取物理条 s=1..3（中心 0.60/1.00/1.40 mm）：仅 |Δu|<0.40、"
           "f=1-|Δu|/0.40、nu=8；X 正交 v=y0 分 5 格，Y 正交 v=x0 分 4 格；"
           "z0 落层内 10 个等宽子桶 iz=clamp(floor((z0-lower)/(upper-lower)*10),0,9)，"
           "每格每列 wave5ns(m,col)=Σ_s w_s(m)/Σ(f*ne)（140 点 5 ns 波形，列 layer*10+iz）；"
           "全局表取参考条 s=2 的 Σ w_2(m)/Σ ne；tier_lower/upper 采用旧 zbin 8 位圆整界。")
        .Write();
    for (int direction = 0; direction < 2; ++direction) {
        const char* axis = direction == 0 ? "X" : "Y";
        const int nv = nVs[direction];
        const int nCells = kUs * nv;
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
        auto* tableDir = data->mkdir(TString::Format("strip_subz_%s", axis));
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
        for (int l = 0; l < kLayers; ++l) {
            lowerVec(l) = kTierLower[l];
            upperVec(l) = kTierUpper[l];
        }
        lowerVec.Write("tier_lower");
        upperVec.Write("tier_upper");
        TParameter<int>("nz_sub", kZSub).Write();
        TMatrixD cellZbinCountMatrix(nCells, kLayers * kZSub);
        for (int iv = 0; iv < nv; ++iv) {
            for (int iu = 0; iu < kUs; ++iu) {
                const int cellIndex = iv * kUs + iu;
                const CellAccumulator& cell = tables[direction][iu][iv];
                TMatrixD wave(kSamples5ns, kLayers * kZSub);
                TVectorD cellCount(kLayers * kZSub);
                for (int l = 0; l < kLayers; ++l) {
                    for (int iz = 0; iz < kZSub; ++iz) {
                        const int column = l * kZSub + iz;
                        const double denominator = cell.denominator[l][iz];
                        cellCount(column) = static_cast<double>(cell.count[l][iz]);
                        cellZbinCountMatrix(cellIndex, column) =
                            static_cast<double>(cell.count[l][iz]);
                        for (int m = 0; m < kSamples5ns; ++m) {
                            wave(m, column) = denominator > 0.
                                                  ? cell.numerator(m, column) / denominator
                                                  : 0.;
                        }
                    }
                }
                auto* cellDir = tableDir->mkdir(TString::Format("cell_%d_%d", iu, iv));
                cellDir->cd();
                wave.Write("wave5ns");
                cellCount.Write("cell_zbin_count");
            }
        }
        tableDir->cd();
        cellZbinCountMatrix.Write("cell_zbin_count");
    }
    data->cd();
    TParameter<Long64_t>("training_count", trainingCount).Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存单电子单读出条 z 子桶模板文件：" << outputFile << '\n';
        return;
    }
    data->cd();
    TNamed("template_status", "success").Write("", TObject::kOverwrite);
}
