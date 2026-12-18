#include "SeStripTemplate_AIinit.h"
#include "../../../../../../../pubilc/MatrixUtils.h"
#include <TDecompSVD.h>
#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>
#include <TVectorD.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <vector>
namespace {
using namespace SeStrip;
struct TableSpec {                     // 2D 响应表规格
    const char* name;   // 表名
    int direction;      // 方向：0=X，1=Y
    int type;           // 权重类型：0=linear_2p，1=bspline_3p
    int nu;             // Δu 方向格数
    int nv;             // 正交 v 方向格数
    double duHalf;      // Δu 支持半宽（mm）
    double vMin;        // 正交 v 起点（mm）
    double vMax;        // 正交 v 终点（mm）
};
struct CellAccumulator {               // 单格或全局中心条每层训练累加
    double numerator[kSamples][kLayers]{};      // 每采样每层波形和（无量纲）
    double weightDenominator[kLayers]{};        // 每层权重电荷和（e，全局 f=1）
    Long64_t sampleCount[kLayers]{};            // 每层参与训练条数（仅格使用）
};
struct TableAccumulator {              // 2D 表累加器：cells[iu][iv] 为物理 [iu][iv] 格训练累加
    std::vector<std::vector<CellAccumulator>> cells;            // [iu][iv] 训练累加
    TableAccumulator(const TableSpec& tableSpec)
        : cells(tableSpec.nu, std::vector<CellAccumulator>(tableSpec.nv)) {}
};
// 按分母填充 A(j,l)=Σw_s(j)/Σ(f*ne)（无量纲）；分母<=0 时该层置 0。
void FillA(TMatrixD& matrixA, const double numerator[kSamples][kLayers], const double denominator[kLayers]) {
    for (int l = 0; l < kLayers; ++l)
        for (int sample = 0; sample < kSamples; ++sample)
            matrixA(sample, l) = denominator[l] > 0. ? numerator[sample][l] / denominator[l] : 0.;
}
// 返回最终写入格的 27×5 A（j=1..27）的条件数 σmax/σmin；失败或奇异常为零时返回 0。
double ActiveCondition(const TMatrixD& matrixA) {
    TMatrixD active(kSamples - 1, kLayers);
    for (int l = 0; l < kLayers; ++l)
        for (int sample = 1; sample < kSamples; ++sample)
            active(sample - 1, l) = matrixA(sample, l);
    TDecompSVD svd(active);
    if (!svd.Decompose())
        return 0.;
    const TVectorD& values = svd.GetSig();
    return values(0) > 0. && values(kLayers - 1) > 0. ? values(0) / values(kLayers - 1) : 0.;
}
}  // namespace
// 输入 data/training（layer、ne、x0、y0、x_wave/y_wave[5][28]）；输出 global_ols_X/Y 与 linear_2p_X/Y（8×5/8×4）、
// bspline_3p_X/Y（12×5/12×4）四张 2D 表：仅参考条 s=1..3，|Δu| 阈值 0.40/0.60；每格每层 A=Σw_s/Σ(f*ne)。
// 任一层训练数<10 或 Whiten 失败整格回退 global A/M（cell_sparse=1）；cell_cond 取最终 27×5 A(j=1..27) 条件数。
void garfield_se_strip_xy_ols_response_AIinit(const char* preparedFile, const char* outputFile) {
    const int minCellLayerTrain = 10;
    // 【定义】type=0 两周期线性杠杆 f=1-|Δu|/0.40；type=1 三周期二次 B 样条 f=(u<0.5)?(0.75-u²):0.5*(1.5-u)²，u=|Δu|/0.40。
    const TableSpec specs[4] = {
        {"linear_2p_X", 0, 0, 8, 5, 0.40, 0.80, 1.20},
        {"linear_2p_Y", 1, 0, 8, 4, 0.40, 0.80, 1.20},
        {"bspline_3p_X", 0, 1, 12, 5, 0.60, 0.80, 1.20},
        {"bspline_3p_Y", 1, 1, 12, 4, 0.60, 0.80, 1.20},
    };
    TableAccumulator tables[4] = {specs[0], specs[1], specs[2], specs[3]};
    TFile prepared(preparedFile, "READ");
    const auto* prepareStatus = prepared.Get<TNamed>("data/prepare_status");
    auto* training = prepared.Get<TTree>("data/training");
    if (prepared.IsZombie() || !prepareStatus || !training || TString(prepareStatus->GetTitle()) != "success") {
        std::cerr << "无法读取单电子单读出条训练事例：" << preparedFile << '\n';
        return;
    }
    training->SetBranchStatus("*", 0);
    for (const char* name : {"layer", "ne", "x0", "y0", "x_wave", "y_wave"})
        training->SetBranchStatus(name, 1);
    int layer = 0, ne = 0;
    double x0 = 0., y0 = 0.;
    double xWave[kStrips][kSamples]{}, yWave[kStrips][kSamples]{};
    training->SetBranchAddress("layer", &layer);
    training->SetBranchAddress("ne", &ne);
    training->SetBranchAddress("x0", &x0);
    training->SetBranchAddress("y0", &y0);
    training->SetBranchAddress("x_wave", &xWave[0][0]);
    training->SetBranchAddress("y_wave", &yWave[0][0]);
    const Long64_t trainingCount = training->GetEntries();
    CellAccumulator globalAccumulator[2];
    for (Long64_t entry = 0; entry < trainingCount; ++entry) {
        training->GetEntry(entry);
        for (int direction = 0; direction < 2; ++direction) {
            const double (*wave)[kSamples] = direction == 0 ? xWave : yWave;
            CellAccumulator& global = globalAccumulator[direction];
            global.weightDenominator[layer] += ne;
            for (int j = 0; j < kSamples; ++j)
                global.numerator[j][layer] += wave[2][j];
            const double u0 = direction == 0 ? x0 : y0, v0 = direction == 0 ? y0 : x0;
            for (int table = 0; table < 4; ++table) {
                const TableSpec& spec = specs[table];
                if (spec.direction != direction)
                    continue;
                const int iv = std::clamp(
                    static_cast<int>(std::floor((v0 - spec.vMin) / (spec.vMax - spec.vMin) * spec.nv)),
                    0, spec.nv - 1);
                for (int strip = 1; strip <= 3; ++strip) {
                    const double deltaU = u0 - (strip + 0.5) * kPitchMm;
                    if (!(std::abs(deltaU) < spec.duHalf))
                        continue;
                    const double u = std::abs(deltaU) / 0.40;
                    const double fraction = spec.type == 0 ? 1. - u
                        : (u < 0.5 ? 0.75 - u * u : 0.5 * (1.5 - u) * (1.5 - u));
                    const int iu = std::clamp(
                        static_cast<int>(std::floor((deltaU + spec.duHalf) / (2. * spec.duHalf) * spec.nu)),
                        0, spec.nu - 1);
                    CellAccumulator& cell = tables[table].cells[iu][iv];
                    cell.sampleCount[layer] += 1;
                    cell.weightDenominator[layer] += fraction * ne;
                    for (int j = 0; j < kSamples; ++j)
                        cell.numerator[j][layer] += wave[strip][j];
                }
            }
        }
    }
    if (!std::filesystem::path(outputFile).parent_path().empty())
        std::filesystem::create_directories(std::filesystem::path(outputFile).parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建单电子单读出条响应文件：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("response_status", "failed").Write();
    TNamed("prepared_file", preparedFile).Write();
    TNamed("definition", "训练集逐事例取物理条 s=1..3（中心 0.60/1.00/1.40 mm）分 2D 格："
           "linear_2p 仅 |Δu|<0.40、f=1-|Δu|/0.40、nu=8；bspline_3p 仅 |Δu|<0.60、"
           "u=|Δu|/0.40、f=(u<0.5)?(0.75-u²):0.5*(1.5-u)²、nu=12；X 正交 v=y0 分 5 格，"
           "Y 正交 v=x0 分 4 格；每格每层 A(j,l)=Σw_s(j)/Σ(f*ne)，Whiten(A,VwaveOLS) 得 M；"
           "中心全局条 s=2；任一层训练数<10 或 Whiten 失败整格回退 global A/M 并置 cell_sparse=1；"
           "cell_cond 取最终 27×5 A(j=1..27) 的 σmax/σmin。").Write();
    // 【定义】VwaveOLS 为 28×28 对角矩阵，仅 j=1..27 对角为 1、j=0 为 0。
    TMatrixD VwaveOLS(kSamples, kSamples);
    for (int sample = 1; sample < kSamples; ++sample)
        VwaveOLS(sample, sample) = 1.;
    TMatrixD globalA[2] = {TMatrixD(kSamples, kLayers), TMatrixD(kSamples, kLayers)};
    TMatrixD globalM[2] = {TMatrixD(kLayers, kSamples), TMatrixD(kLayers, kSamples)};
    double globalCond[2]{};
    for (int direction = 0; direction < 2; ++direction) {
        const CellAccumulator& accumulator = globalAccumulator[direction];
        FillA(globalA[direction], accumulator.numerator, accumulator.weightDenominator);
        globalCond[direction] = ActiveCondition(globalA[direction]);
        try {
            globalM[direction] = SimAnalysis::Whiten(globalA[direction], VwaveOLS).M;
        } catch (const std::exception& error) {
            std::cerr << "全局中心条响应 Whiten 失败（direction=" << direction << "）：" << error.what() << '\n';
            return;
        }
        auto* globalDir = data->mkdir(direction == 0 ? "global_ols_X" : "global_ols_Y");
        globalDir->cd();
        globalA[direction].Write("A");
        globalM[direction].Write("M");
        TParameter<double>("condition", globalCond[direction]).Write();
    }
    for (int table = 0; table < 4; ++table) {
        const TableSpec& spec = specs[table];
        const int nCells = spec.nu * spec.nv;
        auto* tableDir = data->mkdir(spec.name);
        tableDir->cd();
        TVectorD duEdges(spec.nu + 1), vEdges(spec.nv + 1);
        for (int iu = 0; iu <= spec.nu; ++iu)
            duEdges(iu) = -spec.duHalf + 2. * spec.duHalf * iu / spec.nu;
        for (int iv = 0; iv <= spec.nv; ++iv)
            vEdges(iv) = spec.vMin + (spec.vMax - spec.vMin) * iv / spec.nv;
        duEdges.Write("du_edges");
        vEdges.Write("v_edges");
        TMatrixD cellCount(nCells, kLayers);
        TVectorD cellSparse(nCells), cellCond(nCells);
        int sparseCount = 0;
        for (int iv = 0; iv < spec.nv; ++iv) {
            for (int iu = 0; iu < spec.nu; ++iu) {
                const int cell = iv * spec.nu + iu;
                const CellAccumulator& accumulator = tables[table].cells[iu][iv];
                bool sparse = false;
                for (int l = 0; l < kLayers; ++l) {
                    cellCount(cell, l) = static_cast<double>(accumulator.sampleCount[l]);
                    sparse = sparse || accumulator.sampleCount[l] < minCellLayerTrain;
                }
                TMatrixD finalA(kSamples, kLayers), finalM(kLayers, kSamples);
                double cond = 0.;
                if (!sparse) {
                    FillA(finalA, accumulator.numerator, accumulator.weightDenominator);
                    cond = ActiveCondition(finalA);
                    try {
                        finalM = SimAnalysis::Whiten(finalA, VwaveOLS).M;
                    } catch (const std::exception&) {
                        sparse = true;
                    }
                }
                if (sparse) {
                    ++sparseCount;
                    finalA = globalA[spec.direction];
                    finalM = globalM[spec.direction];
                    cond = globalCond[spec.direction];
                }
                cellSparse(cell) = sparse ? 1. : 0.;
                cellCond(cell) = cond;
                tableDir->mkdir(TString::Format("cell_%d_%d", iu, iv))->cd();
                finalA.Write("A");
                finalM.Write("M");
            }
        }
        tableDir->cd();
        cellCount.Write("cell_count");
        cellSparse.Write("cell_sparse");
        cellCond.Write("cell_cond");
        TParameter<int>("sparse_count", sparseCount).Write();
    }
    data->cd();
    TParameter<Long64_t>("training_count", trainingCount).Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存单电子单读出条响应文件：" << outputFile << '\n';
        return;
    }
    TNamed("response_status", "success").Write("", TObject::kOverwrite);
}
