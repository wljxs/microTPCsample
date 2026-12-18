#include "../../../../../../../../pubilc/MatrixUtils.h"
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
// 输入约定：prepared.root 的 data/training 为偶数训练事例，分支 event、layer(0..4)、ne(>0)、
// x0、y0、z0、te1、total_signal(28 点)与 total_signal_5ns(140 点)，以及 data/tier_lower、
// tier_upper、tier_center 五层 z 边界与中心（mm）；由 prepare 宏按上游约定生成，
// 本宏不重复逐事例校验。
void garfield_five_layer_xy_ols_response_AIinit(const char* preparedFile, const char* outputFile) {
    const int nSamples = 28;
    const int nSamples5ns = 140;
    const int nLayers = 5;
    const int nzSub = 10;
    const int nZbinCols = nLayers * nzSub;
    const int minCellLayerTrain = 10;
    const double dt5ns = 5.0;
    const double xMin = 0.80;
    const double xWidth = 0.40;
    const double yMin = 0.80;
    const double yWidth = 0.40;
    // ===== 1. 读取预处理训练事例并创建输出 =====
    TFile prepared(preparedFile, "READ");
    auto* training = prepared.Get<TTree>("data/training");
    const auto* tierLowerKey = prepared.Get<TVectorD>("data/tier_lower");
    const auto* tierUpperKey = prepared.Get<TVectorD>("data/tier_upper");
    const auto* tierCenterKey = prepared.Get<TVectorD>("data/tier_center");
    if (prepared.IsZombie() || !training || !tierLowerKey || !tierUpperKey || !tierCenterKey ||
        tierLowerKey->GetNoElements() != nLayers || tierUpperKey->GetNoElements() != nLayers ||
        tierCenterKey->GetNoElements() != nLayers) {
        std::cerr << "无法读取预处理训练事例或层元数据：" << preparedFile << '\n';
        return;
    }
    TVectorD tierLower(nLayers);
    TVectorD tierUpper(nLayers);
    TVectorD tierCenter(nLayers);
    for (int readout = 0; readout < nLayers; ++readout) {
        tierLower(readout) = (*tierLowerKey)(readout);
        tierUpper(readout) = (*tierUpperKey)(readout);
        tierCenter(readout) = (*tierCenterKey)(readout);
    }
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建五层 xy OLS 响应文件：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("response_status", "failed").Write();
    TNamed("prepared_file", preparedFile).Write();
    TNamed("definition",
           "训练集偶数事例拟合纯 OLS + A 矩阵。A(j,l) 为第 l 层 28 点总波形和除以 ne 和；"
           "M=pinv(A) 仅用 j=1..27，第 0 列恒 0。电离层完整读出条周期 "
           "x0∈[0.80,1.20]、y0∈[0.80,1.20] mm 内均匀分格：cell_grid 为 4×5；"
           "ix=clamp(int((x0-0.80)/0.40*nx),0,nx-1)，"
           "iy=clamp(int((y0-0.80)/0.40*ny),0,ny-1)。格内任一层训练数 <10 为稀疏并整格"
           "回退全局 A/M 且 g_cell=1；增益对照 A_gain = g_cell * A_global、"
           "M_gain = M_global / g_cell；cell_<ix>_<iy>/{A,M} 保存完整分区拟合矩阵。"
           "另按每层训练集线性回归 te1 = a + dt_dz*z0 得 dt_dz(l)；"
           "5ns 自然三次样条对齐响应：对每个训练单电子 140 点波形在等距格点建立自然三次样条"
           "（M0=M139=0，三对角 Thomas 求解），按 Δt_align=(tier_center[l]-z0)*dt_dz(l) 在 "
           "s=m-Δt_align/5.0（越界取 0）插值对齐到层中点，逐层平均写出 "
           "global_zmid5ns_cubic/{A5ns(140x5),dt_dz,tier_lower,tier_upper,tier_center,dt_5ns} "
           "与 cell_grid_zmid5ns_cubic 每格 A5ns（稀疏回退全局）；另有 10 子 z 桶零插值模板："
           "按 z0 每层均分 nz_sub=10 桶，原样累加 28 点 total_signal 与 ne，写出 "
           "global_zbin/{A_zbin(28x50),nz_sub,tier_lower,tier_upper} 与 cell_grid_zbin/"
           "{cell_zbin_count(20x50),cell_zbin_sparse(20x50),每格 A_zbin(28x50)}，"
           "空桶回退全局对应列。").Write();
    // 【定义】VwaveOLS 为 28×28 对角矩阵，仅 j=1..27 对角为 1、j=0 为 0，
    // 供 Whiten 求 27 点等权 OLS。
    TMatrixD VwaveOLS(nSamples, nSamples);
    for (int time = 1; time < nSamples; ++time)
        VwaveOLS(time, time) = 1.;
    VwaveOLS.Write("VwaveOLS");
    int layer = -1;
    int ne = 0;
    double x0 = 0.;
    double y0 = 0.;
    double z0 = 0.;
    double te1 = 0.;
    TVectorD* totalSignal = nullptr;
    TVectorD* totalSignal5ns = nullptr;
    training->SetBranchAddress("layer", &layer);
    training->SetBranchAddress("ne", &ne);
    training->SetBranchAddress("x0", &x0);
    training->SetBranchAddress("y0", &y0);
    training->SetBranchAddress("z0", &z0);
    training->SetBranchAddress("te1", &te1);
    training->SetBranchAddress("total_signal", &totalSignal);
    training->SetBranchAddress("total_signal_5ns", &totalSignal5ns);
    // ===== 2. 累加全局逐层训练波形和、ne 和与 (z0, te1) 回归统计量 =====
    // 【定义】sumWave 为 28×5，sumWave(j,l)=Σ_train total_signal[j]；sumNe(l)=Σ_train ne。
    // 【定义】regCount/sumZ/sumT/sumZZ/sumZT 为逐层 (z0, te1) 线性回归的计数与一/二阶矩。
    TMatrixD sumWave(nSamples, nLayers);
    TVectorD sumNe(nLayers);
    TVectorD regCount(nLayers);
    TVectorD sumZ(nLayers);
    TVectorD sumT(nLayers);
    TVectorD sumZZ(nLayers);
    TVectorD sumZT(nLayers);
    for (Long64_t entry = 0; entry < training->GetEntries(); ++entry) {
        training->GetEntry(entry);
        sumNe(layer) += ne;
        for (int sample = 0; sample < nSamples; ++sample)
            sumWave(sample, layer) += (*totalSignal)(sample);
        regCount(layer) += 1.;
        sumZ(layer) += z0;
        sumT(layer) += te1;
        sumZZ(layer) += z0 * z0;
        sumZT(layer) += z0 * te1;
    }
    TVectorD dtDz(nLayers);
    for (int readout = 0; readout < nLayers; ++readout) {
        const double count = regCount(readout);
        const double varZ = count > 0. ? sumZZ(readout) - sumZ(readout) * sumZ(readout) / count : 0.;
        const double covZT =
            count > 0. ? sumZT(readout) - sumZ(readout) * sumT(readout) / count : 0.;
        dtDz(readout) = count > 1. && varZ > 0. ? covZT / varZ : 0.;
    }
    std::cout << "dt_dz(ns/mm):";
    for (int readout = 0; readout < nLayers; ++readout)
        std::cout << " L" << readout << '=' << dtDz(readout);
    std::cout << '\n';
    // ===== 3. 求全局 A 与 OLS 权重 M =====
    // 【定义】A_global 为 28×5，行是采样时刻 j（25 ns 步长），列是发射层；单位电子响应。
    TMatrixD AGlobal(nSamples, nLayers);
    for (int readout = 0; readout < nLayers; ++readout) {
        for (int sample = 0; sample < nSamples; ++sample)
            AGlobal(sample, readout) = sumWave(sample, readout) / sumNe(readout);
    }
    const auto globalOls = SimAnalysis::Whiten(AGlobal, VwaveOLS);
    // 【定义】M_global 为 5×28，对 j=1..27 的 27 点子矩阵求 OLS 权重，第 0 列恒为 0。
    const TMatrixD& MGlobal = globalOls.M;
    auto* globalData = data->mkdir("global_ols");
    globalData->cd();
    AGlobal.Write("A");
    MGlobal.Write("M");
    TParameter<Long64_t>("training_count", training->GetEntries()).Write();
    data->cd();
    // ===== 4. 累加完整读出条周期 4×5 均匀分格样本、波形与标量增益 =====
    const int nx = 4;
    const int ny = 5;
    const int nCells = nx * ny;
    TVectorD xEdges(nx + 1);
    TVectorD yEdges(ny + 1);
    for (int edge = 0; edge <= nx; ++edge)
        xEdges(edge) = xMin + xWidth * edge / nx;
    for (int edge = 0; edge <= ny; ++edge)
        yEdges(edge) = yMin + yWidth * edge / ny;
    // 【定义】cellLayerCount(cell,l) 为格内该层训练数，cellGainNumerator/Denominator 为 g_cell
    // 分子/分母；cellSumWave[cell] 与 cellSumNe(cell,l) 为格内波形和与 ne 和；cell=iy*nx+ix。
    TMatrixD cellLayerCount(nCells, nLayers);
    TVectorD cellGainNumerator(nCells);
    TVectorD cellGainDenominator(nCells);
    std::vector<TMatrixD> cellSumWave(nCells, TMatrixD(nSamples, nLayers));
    std::vector<TMatrixD> cellSumWave5ns(nCells, TMatrixD(nSamples5ns, nLayers));
    TMatrixD sumWave5ns(nSamples5ns, nLayers);
    TVectorD cellSumNe(nCells * nLayers);
    // 【定义】splineSecond 为 140 点等距自然三次样条二阶导 M（h=1，M0=M139=0）；
    // sumWaveZbin/sumNeZbin 与 cellSumWaveZbin/cellSumNeZbin/cellZbinCount 为 10 子 z 桶统计，
    // 列号 column=layer*nzSub+iz，iz=clamp(floor((z0-tier_lower[l])/(tier_upper[l]-tier_lower[l])*nzSub),0,9)。
    std::vector<double> splineDiag(nSamples5ns - 2);
    std::vector<double> splineRhs(nSamples5ns - 2);
    std::vector<double> splineSecond(nSamples5ns);
    TMatrixD sumWaveZbin(nSamples, nZbinCols);
    TVectorD sumNeZbin(nZbinCols);
    std::vector<TMatrixD> cellSumWaveZbin(nCells, TMatrixD(nSamples, nZbinCols));
    TVectorD cellSumNeZbin(nCells * nZbinCols);
    TMatrixD cellZbinCount(nCells, nZbinCols);
    TMatrixD cellZbinSparse(nCells, nZbinCols);
    for (Long64_t entry = 0; entry < training->GetEntries(); ++entry) {
        training->GetEntry(entry);
        const int ix = std::clamp(static_cast<int>((x0 - xMin) / xWidth * nx), 0, nx - 1);
        const int iy = std::clamp(static_cast<int>((y0 - yMin) / yWidth * ny), 0, ny - 1);
        const int cell = iy * nx + ix;
        cellLayerCount(cell, layer) += 1.;
        cellSumNe(cell * nLayers + layer) += ne;
        for (int sample = 0; sample < nSamples; ++sample)
            cellSumWave[cell](sample, layer) += (*totalSignal)(sample);
        double dot = 0.;
        double norm = 0.;
        for (int sample = 1; sample < nSamples; ++sample) {
            dot += (*totalSignal)(sample) * AGlobal(sample, layer);
            norm += AGlobal(sample, layer) * AGlobal(sample, layer);
        }
        cellGainNumerator(cell) += ne * dot;
        cellGainDenominator(cell) += double(ne) * ne * norm;
        const double zLow = tierLower(layer);
        const double zHigh = tierUpper(layer);
        const int iz = std::clamp(
            static_cast<int>(std::floor((z0 - zLow) / (zHigh - zLow) * nzSub)), 0, nzSub - 1);
        const int zbinColumn = layer * nzSub + iz;
        for (int sample = 0; sample < nSamples; ++sample) {
            sumWaveZbin(sample, zbinColumn) += (*totalSignal)(sample);
            cellSumWaveZbin[cell](sample, zbinColumn) += (*totalSignal)(sample);
        }
        sumNeZbin(zbinColumn) += ne;
        cellSumNeZbin(cell * nZbinCols + zbinColumn) += ne;
        cellZbinCount(cell, zbinColumn) += 1.;
        splineSecond[0] = 0.;
        splineSecond[nSamples5ns - 1] = 0.;
        for (int i = 0; i < nSamples5ns - 2; ++i) {
            const int knot = i + 1;
            splineDiag[i] = 4.;
            splineRhs[i] = 6. * ((*totalSignal5ns)(knot - 1) - 2. * (*totalSignal5ns)(knot) +
                                 (*totalSignal5ns)(knot + 1));
        }
        for (int i = 1; i < nSamples5ns - 2; ++i) {
            const double factor = 1. / splineDiag[i - 1];
            splineDiag[i] -= factor;
            splineRhs[i] -= factor * splineRhs[i - 1];
        }
        splineSecond[nSamples5ns - 2] = splineRhs[nSamples5ns - 3] / splineDiag[nSamples5ns - 3];
        for (int i = nSamples5ns - 4; i >= 0; --i)
            splineSecond[i + 1] = (splineRhs[i] - splineSecond[i + 2]) / splineDiag[i];
        const double deltaT = (tierCenter(layer) - z0) * dtDz(layer);
        for (int sample = 0; sample < nSamples5ns; ++sample) {
            const double source = sample - deltaT / dt5ns;
            double value = 0.;
            if (source >= 0. && source <= nSamples5ns - 1) {
                const int lower = static_cast<int>(source);
                if (lower >= nSamples5ns - 1) {
                    value = (*totalSignal5ns)(nSamples5ns - 1);
                } else {
                    const double fraction = source - lower;
                    const double remaining = 1. - fraction;
                    const double mLower = splineSecond[lower];
                    const double mUpper = splineSecond[lower + 1];
                    value = mLower * remaining * remaining * remaining / 6. +
                            mUpper * fraction * fraction * fraction / 6. +
                            ((*totalSignal5ns)(lower) - mLower / 6.) * remaining +
                            ((*totalSignal5ns)(lower + 1) - mUpper / 6.) * fraction;
                }
            }
            sumWave5ns(sample, layer) += value;
            cellSumWave5ns[cell](sample, layer) += value;
        }
    }
    TMatrixD AGlobal5ns(nSamples5ns, nLayers);
    for (int readout = 0; readout < nLayers; ++readout) {
        for (int sample = 0; sample < nSamples5ns; ++sample)
            AGlobal5ns(sample, readout) = sumWave5ns(sample, readout) / sumNe(readout);
    }
    TMatrixD AGlobalZbin(nSamples, nZbinCols);
    for (int column = 0; column < nZbinCols; ++column) {
        for (int sample = 0; sample < nSamples; ++sample)
            AGlobalZbin(sample, column) = sumNeZbin(column) > 0.
                ? sumWaveZbin(sample, column) / sumNeZbin(column) : 0.;
    }
    auto* zmidData = data->mkdir("global_zmid5ns_cubic");
    zmidData->cd();
    AGlobal5ns.Write("A5ns");
    dtDz.Write("dt_dz");
    tierLower.Write("tier_lower");
    tierUpper.Write("tier_upper");
    tierCenter.Write("tier_center");
    TParameter<double>("dt_5ns", dt5ns).Write();
    data->cd();
    auto* zmidGridData = data->mkdir("cell_grid_zmid5ns_cubic");
    auto* zbinData = data->mkdir("global_zbin");
    zbinData->cd();
    AGlobalZbin.Write("A_zbin");
    TParameter<int>("nz_sub", nzSub).Write();
    tierLower.Write("tier_lower");
    tierUpper.Write("tier_upper");
    data->cd();
    auto* zbinGridData = data->mkdir("cell_grid_zbin");
    TVectorD cellSparse(nCells);
    TVectorD cellGain(nCells);
    auto* gridData = data->mkdir("cell_grid");
    gridData->cd();
    TParameter<int>("nx", nx).Write("nx");
    TParameter<int>("ny", ny).Write("ny");
    for (int iy = 0; iy < ny; ++iy) {
        for (int ix = 0; ix < nx; ++ix) {
            const int cell = iy * nx + ix;
            bool sparse = false;
            for (int readout = 0; readout < nLayers; ++readout)
                sparse = sparse || cellLayerCount(cell, readout) < minCellLayerTrain;
            cellSparse(cell) = sparse ? 1. : 0.;
            auto* cellData = gridData->mkdir(TString::Format("cell_%d_%d", ix, iy));
            cellData->cd();
            // 【定义】cell_%d_%d/{A,M} 保存该格 28×5 单位电子响应与 5×28 分区拟合 OLS 权重；
            // 稀疏格整格回退全局 A_global/M_global 且 g_cell=1。
            if (sparse) {
                cellGain(cell) = 1.;
                AGlobal.Write("A");
                MGlobal.Write("M");
            } else {
                cellGain(cell) = cellGainNumerator(cell) / cellGainDenominator(cell);
                TMatrixD cellA(nSamples, nLayers);
                for (int readout = 0; readout < nLayers; ++readout) {
                    for (int sample = 0; sample < nSamples; ++sample)
                        cellA(sample, readout) =
                            cellSumWave[cell](sample, readout) / cellSumNe(cell * nLayers + readout);
                }
                cellA.Write("A");
                SimAnalysis::Whiten(cellA, VwaveOLS).M.Write("M");
            }
            auto* zmidCellData = zmidGridData->mkdir(TString::Format("cell_%d_%d", ix, iy));
            zmidCellData->cd();
            if (sparse) {
                AGlobal5ns.Write("A5ns");
            } else {
                TMatrixD cellA5ns(nSamples5ns, nLayers);
                for (int readout = 0; readout < nLayers; ++readout) {
                    for (int sample = 0; sample < nSamples5ns; ++sample)
                        cellA5ns(sample, readout) =
                            cellSumWave5ns[cell](sample, readout) /
                            cellSumNe(cell * nLayers + readout);
                }
                cellA5ns.Write("A5ns");
            }
            auto* zbinCellData = zbinGridData->mkdir(TString::Format("cell_%d_%d", ix, iy));
            zbinCellData->cd();
            TMatrixD cellAZbin(nSamples, nZbinCols);
            for (int column = 0; column < nZbinCols; ++column) {
                const bool empty = cellZbinCount(cell, column) == 0.;
                cellZbinSparse(cell, column) = empty ? 1. : 0.;
                const double neSum = cellSumNeZbin(cell * nZbinCols + column);
                for (int sample = 0; sample < nSamples; ++sample)
                    cellAZbin(sample, column) = empty || neSum <= 0.
                        ? AGlobalZbin(sample, column)
                        : cellSumWaveZbin[cell](sample, column) / neSum;
            }
            cellAZbin.Write("A_zbin");
            gridData->cd();
        }
    }
    gridData->cd();
    xEdges.Write("x_edges");
    yEdges.Write("y_edges");
    cellLayerCount.Write("cell_layer_count");
    cellSparse.Write("cell_sparse");
    cellGain.Write("cell_gain");
    zbinGridData->cd();
    cellZbinCount.Write("cell_zbin_count");
    cellZbinSparse.Write("cell_zbin_sparse");
    data->cd();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存五层 xy OLS 响应文件：" << outputFile << '\n';
        return;
    }
    data->cd();
    TNamed("response_status", "success").Write("", TObject::kOverwrite);
}
