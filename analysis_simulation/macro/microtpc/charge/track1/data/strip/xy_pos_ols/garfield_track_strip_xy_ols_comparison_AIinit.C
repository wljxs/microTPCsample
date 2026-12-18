#include <TF1.h>
#include <TFitResult.h>
#include <TFile.h>
#include <TH1D.h>
#include <TMath.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

// 输入约定：resultFiles 为同一批径迹事例的多个独立方法结果，均含 data/solve_status、
// data/method_name、data/prepared_file、data/count、data/has_layers、data/has_charge
// （解电荷方法与盲迭代方法还含 data/template_file）与 data/events：
// area_centroid 的 events 含 event、x_track_mm、y_track_mm（has_layers=0、has_charge=0）；
// 其余方法含 event、x/y_layer_mm[5]、x/y_charge_layer[5]、x/y_track_mm（has_layers=1、
// has_charge=1）。真值 track_x0/track_y0、kx/ky、tier_avalanche_ne 与层中心 tierCenter 从
// 方法记录的 prepared_file 读取；track_fit 与 slope 由 x/y_layer_mm[5] 的有限层按 tierCenter
// 做 OLS 重算。本宏核对 prepared_file 与 count 一致后生成 data/position_summary、
// data/charge_summary、data/method_%d、data/method_count、data/count、data/z_ref_mm。
void garfield_track_strip_xy_ols_comparison_AIinit(const std::vector<std::string>& resultFiles,
                                                   const char* outputFile) {
    const int nLayers = 5;
    const int nMethods = static_cast<int>(resultFiles.size());
    if (nMethods < 2) {
        std::cerr << "至少需要两个独立方法结果。\n";
        return;
    }
    struct PositionRow {
        int method, direction, observable, layer, unit, count, validCount;
        double bias, stddev, rmse, gausSigma, gausCoreSigma, p50, p68, tailFraction;
        int gausStatus, gausCoreStatus;
    };
    struct ChargeRow {
        int method, direction, layer, count;
        double bias, stddev, rmse;
    };
    std::vector<std::string> methodNames(nMethods);
    std::string preparedFile;
    std::string templateFile;
    bool hasAnyTemplate = false;
    Long64_t referenceCount = 0;
    double referenceZRef = 0.;
    double layerZ[nLayers]{};
    std::vector<double> preparedTrackX0, preparedTrackY0, preparedKx, preparedKy;
    std::vector<Long64_t> preparedTruth;
    bool preparedLoaded = false;
    auto fillStats = [](const std::vector<double>& values, double& mean, double& standardDeviation,
                        double& rms) {
        mean = 0.;
        standardDeviation = 0.;
        rms = 0.;
        const size_t n = values.size();
        if (n == 0)
            return;
        double sum = 0.;
        for (double value : values)
            sum += value;
        mean = sum / n;
        double squared = 0.;
        double centered = 0.;
        for (double value : values) {
            squared += value * value;
            centered += (value - mean) * (value - mean);
        }
        standardDeviation = n > 1 ? std::sqrt(centered / (n - 1)) : 0.;
        rms = std::sqrt(squared / n);
    };
    auto fitGaussian = [](const std::vector<double>& values, double low, double high,
                          double meanInit, double sigmaInit, const char* name, int& status,
                          double& meanOut, double& sigmaOut) {
        status = -1;
        meanOut = sigmaOut = 0.;
        if (values.size() < 2 || !(high > low) || !(sigmaInit > 0.) ||
            !std::isfinite(sigmaInit) || !std::isfinite(meanInit))
            return;
        TH1D histogram(name, "", 120, low, high);
        histogram.SetDirectory(nullptr);
        for (double value : values)
            histogram.Fill(value);
        if (histogram.GetMaximum() <= 0.)
            return;
        TF1 gaussian(TString::Format("%s_func", name).Data(), "gaus", low, high);
        gaussian.SetParameters(histogram.GetMaximum(), meanInit, sigmaInit);
        TFitResultPtr fit = histogram.Fit(&gaussian, "Q0RS");
        status = static_cast<int>(fit);
        if (status != 0) {
            status = -2;
            return;
        }
        const double mean = gaussian.GetParameter(1), sigma = gaussian.GetParameter(2);
        if (!std::isfinite(mean) || !std::isfinite(sigma) || !(sigma > 0.)) {
            status = -2;
            return;
        }
        meanOut = mean;
        sigmaOut = sigma;
    };
    // ===== 1. 逐方法核对 prepared_file 与 count 一致性 =====
    for (int method = 0; method < nMethods; ++method) {
        TFile result(resultFiles[method].c_str(), "READ");
        const auto* status = result.Get<TNamed>("data/solve_status");
        const auto* methodKey = result.Get<TNamed>("data/method_name");
        const auto* preparedKey = result.Get<TNamed>("data/prepared_file");
        const auto* hasLayersParam = result.Get<TParameter<int>>("data/has_layers");
        const auto* hasChargeParam = result.Get<TParameter<int>>("data/has_charge");
        const auto* countParam = result.Get<TParameter<Long64_t>>("data/count");
        const auto* templateKey = result.Get<TNamed>("data/template_file");
        auto* events = result.Get<TTree>("data/events");
        if (result.IsZombie() || !status || !methodKey || !preparedKey || !hasLayersParam ||
            !hasChargeParam || !countParam || !events ||
            std::string(status->GetTitle()) != "success") {
            std::cerr << "无法读取方法结果：" << resultFiles[method] << '\n';
            return;
        }
        if (templateKey) {
            if (!hasAnyTemplate) {
                templateFile = templateKey->GetTitle();
                hasAnyTemplate = true;
            } else if (templateFile != templateKey->GetTitle()) {
                std::cerr << "方法结果对应的 template_file 不一致：" << resultFiles[method]
                          << '\n';
                return;
            }
        }
        if (method == 0) {
            preparedFile = preparedKey->GetTitle();
            referenceCount = countParam->GetVal();
        } else {
            if (preparedFile != preparedKey->GetTitle()) {
                std::cerr << "方法结果对应的 prepared_file 不一致："
                          << resultFiles[method] << '\n';
                return;
            }
            if (referenceCount != countParam->GetVal()) {
                std::cerr << "方法结果对应的 count 不一致：" << resultFiles[method] << '\n';
                return;
            }
        }
        methodNames[method] = methodKey->GetTitle();
        if (events->GetEntries() != countParam->GetVal()) {
            std::cerr << "方法结果的 count 与 events 条目不一致："
                      << resultFiles[method] << '\n';
            return;
        }
    }
    // ===== 2. 由 prepared_file 读取真值、层中心与事例计数 =====
    {
        TFile prepared(preparedFile.c_str(), "READ");
        const auto* prepareStatus = prepared.Get<TNamed>("data/prepare_status");
        auto* preparedEvents = prepared.Get<TTree>("data/events");
        const auto* preparedCountParam = prepared.Get<TParameter<Long64_t>>("data/count");
        const auto* centerVec = prepared.Get<TVectorD>("data/tierCenter");
        if (prepared.IsZombie() || !prepareStatus || !preparedEvents || !preparedCountParam ||
            !centerVec || std::string(prepareStatus->GetTitle()) != "success") {
            std::cerr << "无法读取准备事例：" << preparedFile << '\n';
            return;
        }
        const Long64_t preparedEntries = preparedEvents->GetEntries();
        if (preparedCountParam->GetVal() != preparedEntries ||
            preparedEntries != referenceCount) {
            std::cerr << "准备事例的 count 与 events 条目或方法 count 不一致："
                      << preparedFile << '\n';
            return;
        }
        for (int layer = 0; layer < nLayers; ++layer)
            layerZ[layer] = (*centerVec)(layer);
        referenceZRef = layerZ[2];
        preparedEvents->SetBranchStatus("*", 0);
        for (const char* name : {"track_x0", "track_y0", "kx", "ky", "tier_avalanche_ne"})
            preparedEvents->SetBranchStatus(name, 1);
        double preparedX0 = 0., preparedY0 = 0., preparedKxValue = 0., preparedKyValue = 0.;
        Long64_t preparedNe[nLayers]{};
        preparedEvents->SetBranchAddress("track_x0", &preparedX0);
        preparedEvents->SetBranchAddress("track_y0", &preparedY0);
        preparedEvents->SetBranchAddress("kx", &preparedKxValue);
        preparedEvents->SetBranchAddress("ky", &preparedKyValue);
        preparedEvents->SetBranchAddress("tier_avalanche_ne", preparedNe);
        preparedTrackX0.resize(preparedEntries);
        preparedTrackY0.resize(preparedEntries);
        preparedKx.resize(preparedEntries);
        preparedKy.resize(preparedEntries);
        preparedTruth.resize(static_cast<size_t>(preparedEntries) * nLayers);
        for (Long64_t entry = 0; entry < preparedEntries; ++entry) {
            if (preparedEvents->GetEntry(entry) <= 0) {
                std::cerr << "读取准备事例失败：" << preparedFile << '\n';
                return;
            }
            preparedTrackX0[entry] = preparedX0;
            preparedTrackY0[entry] = preparedY0;
            preparedKx[entry] = preparedKxValue;
            preparedKy[entry] = preparedKyValue;
            for (int layer = 0; layer < nLayers; ++layer)
                preparedTruth[static_cast<size_t>(entry) * nLayers + layer] = preparedNe[layer];
        }
        preparedLoaded = true;
    }
    if (!preparedLoaded) {
        std::cerr << "未能加载准备事例：" << preparedFile << '\n';
        return;
    }
    // ===== 3. 创建比较输出与汇总表 =====
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建径迹单读出条方法比较输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("compare_status", "failed").Write();
    TNamed("prepared_file", preparedFile.c_str()).Write();
    if (hasAnyTemplate)
        TNamed("template_file", templateFile.c_str()).Write();
    TNamed("definition",
           "核对各方法 solve_status、prepared_file 与 count 一致后，按方法记录的 prepared_file "
           "读取 track_x0/y0、kx/ky、tier_avalanche_ne 与 tierCenter；track_fit 与 slope 由 "
           "x/y_layer_mm[5] 的有限层（>=2 层且 Szz>0）按 tierCenter 做 OLS 重算。"
           "position_summary：observable 0=逐层 L0–L4、1=area_centroid 主 track、2=track_fit、"
           "3=slope、4=解电荷方法主 track；direction 0=X、1=Y；layer=-1 为非逐层行；"
           "unit 0=μm、1=mrad；逐层行仅统计 tier_avalanche_ne[layer]>0 且位置有限的事例；"
           "位置真值 X=track_x0、Y=track_y0，track_fit 真值=track_x0/y0+k_true*z_ref_mm，"
           "斜率残差=(k_reco-k_true)*1000；residual=reco-truth；bias=均值、std=样本标准差(n-1)、"
           "rmse=sqrt(mean(res^2))；p50/p68 为 |residual| 的 50%/68% 分位；"
           "tail_gt200_frac 为 |residual|>200 占比；全范围 gaus_sigma 用 [min,max] 120 桶拟合、"
           "core ±2σ 再拟合；sigma=0 表示未拟合/失败，gaus_status 0 成功/-1 未拟合/-2 失败。"
           "charge_summary：layer 0..4 与 -1=Total（Σ_l charge_layer[l]），"
           "residual=reco-truth（e），全事例 count。")
        .Write();
    PositionRow outPos{};
    TTree positionSummary("position_summary", "方法位置汇总；单位见 unit（0=μm，1=mrad）");
    positionSummary.Branch("method", &outPos.method, "method/I");
    positionSummary.Branch("direction", &outPos.direction, "direction/I");
    positionSummary.Branch("observable", &outPos.observable, "observable/I");
    positionSummary.Branch("layer", &outPos.layer, "layer/I");
    positionSummary.Branch("unit", &outPos.unit, "unit/I");
    positionSummary.Branch("count", &outPos.count, "count/I");
    positionSummary.Branch("valid_count", &outPos.validCount, "valid_count/I");
    positionSummary.Branch("bias", &outPos.bias, "bias/D");
    positionSummary.Branch("std", &outPos.stddev, "std/D");
    positionSummary.Branch("rmse", &outPos.rmse, "rmse/D");
    positionSummary.Branch("gaus_sigma", &outPos.gausSigma, "gaus_sigma/D");
    positionSummary.Branch("gaus_core_sigma", &outPos.gausCoreSigma, "gaus_core_sigma/D");
    positionSummary.Branch("p50", &outPos.p50, "p50/D");
    positionSummary.Branch("p68", &outPos.p68, "p68/D");
    positionSummary.Branch("tail_gt200_frac", &outPos.tailFraction, "tail_gt200_frac/D");
    positionSummary.Branch("gaus_status", &outPos.gausStatus, "gaus_status/I");
    positionSummary.Branch("gaus_core_status", &outPos.gausCoreStatus, "gaus_core_status/I");
    ChargeRow outCharge{};
    TTree chargeSummary("charge_summary", "方法五层与总电荷汇总；单位 e");
    chargeSummary.Branch("method", &outCharge.method, "method/I");
    chargeSummary.Branch("direction", &outCharge.direction, "direction/I");
    chargeSummary.Branch("layer", &outCharge.layer, "layer/I");
    chargeSummary.Branch("count", &outCharge.count, "count/I");
    chargeSummary.Branch("bias_e", &outCharge.bias, "bias_e/D");
    chargeSummary.Branch("std_e", &outCharge.stddev, "std_e/D");
    chargeSummary.Branch("rmse_e", &outCharge.rmse, "rmse_e/D");
    auto addPositionRow = [&](int method, int direction, int observable, int layer, int unit,
                              int sampleCount, const std::vector<double>& residuals) {
        PositionRow row{};
        row.method = method;
        row.direction = direction;
        row.observable = observable;
        row.layer = layer;
        row.unit = unit;
        row.count = sampleCount;
        row.validCount = static_cast<int>(residuals.size());
        fillStats(residuals, row.bias, row.stddev, row.rmse);
        row.gausStatus = -1;
        row.gausCoreStatus = -1;
        if (!residuals.empty()) {
            std::vector<double> absoluteValues = residuals;
            for (double& value : absoluteValues)
                value = std::abs(value);
            double probabilities[2] = {0.5, 0.68};
            double quantiles[2] = {0., 0.};
            TMath::Quantiles(absoluteValues.size(), 2, absoluteValues.data(), quantiles,
                             probabilities, false);
            row.p50 = quantiles[0];
            row.p68 = quantiles[1];
            int tailCount = 0;
            for (double value : residuals) {
                if (std::abs(value) > 200.)
                    ++tailCount;
            }
            row.tailFraction = static_cast<double>(tailCount) / residuals.size();
        }
        if (residuals.size() >= 2 && row.stddev > 0.) {
            const auto limits = std::minmax_element(residuals.begin(), residuals.end());
            const double low = *limits.first, high = *limits.second;
            double fitMean = 0., fitSigma = 0.;
            const TString fullName =
                TString::Format("pos_m%d_d%d_o%d_l%d", method, direction, observable, layer);
            fitGaussian(residuals, low, high, row.bias, row.stddev, fullName.Data(),
                        row.gausStatus, fitMean, fitSigma);
            if (row.gausStatus == 0) {
                row.gausSigma = fitSigma;
                const double coreLow = fitMean - 2. * fitSigma;
                const double coreHigh = fitMean + 2. * fitSigma;
                std::vector<double> core;
                for (double value : residuals) {
                    if (value >= coreLow && value <= coreHigh)
                        core.push_back(value);
                }
                if (core.size() >= 2) {
                    double coreMean = 0., coreStd = 0., coreRmse = 0.;
                    fillStats(core, coreMean, coreStd, coreRmse);
                    if (coreStd > 0.) {
                        const TString coreName = TString::Format("pos_m%d_d%d_o%d_l%d_core",
                                                                 method, direction, observable,
                                                                 layer);
                        double coreFitMean = 0., coreFitSigma = 0.;
                        fitGaussian(core, coreLow, coreHigh, coreMean, coreStd, coreName.Data(),
                                    row.gausCoreStatus, coreFitMean, coreFitSigma);
                        if (row.gausCoreStatus == 0)
                            row.gausCoreSigma = coreFitSigma;
                    }
                }
            }
        }
        outPos = row;
        positionSummary.Fill();
    };
    // ===== 4. 逐方法计算位置、电荷统计量并写入汇总树 =====
    for (int method = 0; method < nMethods; ++method) {
        TFile result(resultFiles[method].c_str(), "READ");
        auto* events = result.Get<TTree>("data/events");
        const auto* hasLayersParam = result.Get<TParameter<int>>("data/has_layers");
        const auto* hasChargeParam = result.Get<TParameter<int>>("data/has_charge");
        if (!events || !hasLayersParam || !hasChargeParam) {
            std::cerr << "无法读取方法结果：" << resultFiles[method] << '\n';
            return;
        }
        const int hasLayers = hasLayersParam->GetVal();
        const int hasCharge = hasChargeParam->GetVal();
        const Long64_t entries = events->GetEntries();
        events->SetBranchStatus("*", 0);
        events->SetBranchStatus("x_track_mm", 1);
        events->SetBranchStatus("y_track_mm", 1);
        if (hasLayers == 1) {
            events->SetBranchStatus("x_layer_mm", 1);
            events->SetBranchStatus("y_layer_mm", 1);
        }
        if (hasCharge == 1) {
            events->SetBranchStatus("x_charge_layer", 1);
            events->SetBranchStatus("y_charge_layer", 1);
        }
        double layerPos[2][nLayers]{}, chargeLayer[2][nLayers]{}, trackPos[2]{};
        events->SetBranchAddress("x_track_mm", &trackPos[0]);
        events->SetBranchAddress("y_track_mm", &trackPos[1]);
        if (hasLayers == 1) {
            events->SetBranchAddress("x_layer_mm", layerPos[0]);
            events->SetBranchAddress("y_layer_mm", layerPos[1]);
        }
        if (hasCharge == 1) {
            events->SetBranchAddress("x_charge_layer", chargeLayer[0]);
            events->SetBranchAddress("y_charge_layer", chargeLayer[1]);
        }
        std::vector<double> layerResidual[2][nLayers];
        std::vector<double> trackResidual[2], fitResidual[2], slopeResidual[2];
        std::vector<double> chargeResidual[2][nLayers], chargeTotalResidual[2];
        Long64_t layerSampleCount[nLayers]{};
        for (Long64_t entry = 0; entry < entries; ++entry) {
            if (events->GetEntry(entry) <= 0) {
                std::cerr << "读取方法事例失败：" << resultFiles[method] << '\n';
                return;
            }
            const double truthX0 = preparedTrackX0[entry];
            const double truthY0 = preparedTrackY0[entry];
            const double kxTrue = preparedKx[entry];
            const double kyTrue = preparedKy[entry];
            const Long64_t* truth = &preparedTruth[static_cast<size_t>(entry) * nLayers];
            double truthTotal = 0.;
            for (int layer = 0; layer < nLayers; ++layer) {
                if (truth[layer] > 0)
                    ++layerSampleCount[layer];
                truthTotal += static_cast<double>(truth[layer]);
            }
            for (int direction = 0; direction < 2; ++direction) {
                const double truth0 = direction == 0 ? truthX0 : truthY0;
                const double kTrue = direction == 0 ? kxTrue : kyTrue;
                const double truthFit = truth0 + kTrue * referenceZRef;
                if (hasLayers == 1) {
                    const double* layers = layerPos[direction];
                    for (int layer = 0; layer < nLayers; ++layer) {
                        if (truth[layer] <= 0)
                            continue;
                        const double value = layers[layer];
                        if (!std::isfinite(value))
                            continue;
                        layerResidual[direction][layer].push_back((value - truth0) * 1000.);
                    }
                    int validLayerCount = 0;
                    double sumZ = 0., sumU = 0., sumZZ = 0., sumZU = 0.;
                    for (int layer = 0; layer < nLayers; ++layer) {
                        const double u = layers[layer];
                        if (!std::isfinite(u))
                            continue;
                        const double z = layerZ[layer];
                        ++validLayerCount;
                        sumZ += z;
                        sumU += u;
                        sumZZ += z * z;
                        sumZU += z * u;
                    }
                    const double szz = validLayerCount * sumZZ - sumZ * sumZ;
                    if (validLayerCount >= 2 && szz > 0.) {
                        const double slope = (validLayerCount * sumZU - sumZ * sumU) / szz;
                        const double intercept = (sumU - slope * sumZ) / validLayerCount;
                        const double fitValue = slope * referenceZRef + intercept;
                        fitResidual[direction].push_back((fitValue - truthFit) * 1000.);
                        slopeResidual[direction].push_back((slope - kTrue) * 1000.);
                    }
                }
                const double trackValue = trackPos[direction];
                if (std::isfinite(trackValue))
                    trackResidual[direction].push_back((trackValue - truth0) * 1000.);
                if (hasCharge == 1) {
                    double chargeTotal = 0.;
                    for (int layer = 0; layer < nLayers; ++layer) {
                        chargeTotal += chargeLayer[direction][layer];
                        chargeResidual[direction][layer].push_back(
                            chargeLayer[direction][layer] - static_cast<double>(truth[layer]));
                    }
                    chargeTotalResidual[direction].push_back(chargeTotal - truthTotal);
                }
            }
        }
        for (int direction = 0; direction < 2; ++direction) {
            if (hasLayers == 1) {
                for (int layer = 0; layer < nLayers; ++layer) {
                    addPositionRow(method, direction, 0, layer, 0,
                                   static_cast<int>(layerSampleCount[layer]),
                                   layerResidual[direction][layer]);
                }
                addPositionRow(method, direction, 2, -1, 0, static_cast<int>(entries),
                               fitResidual[direction]);
                addPositionRow(method, direction, 3, -1, 1, static_cast<int>(entries),
                               slopeResidual[direction]);
                addPositionRow(method, direction, 4, -1, 0, static_cast<int>(entries),
                               trackResidual[direction]);
            } else {
                addPositionRow(method, direction, 1, -1, 0, static_cast<int>(entries),
                               trackResidual[direction]);
            }
            if (hasCharge == 1) {
                for (int layer = 0; layer < nLayers; ++layer) {
                    ChargeRow row{};
                    row.method = method;
                    row.direction = direction;
                    row.layer = layer;
                    row.count = static_cast<int>(entries);
                    fillStats(chargeResidual[direction][layer], row.bias, row.stddev, row.rmse);
                    outCharge = row;
                    chargeSummary.Fill();
                }
                ChargeRow totalRow{};
                totalRow.method = method;
                totalRow.direction = direction;
                totalRow.layer = -1;
                totalRow.count = static_cast<int>(entries);
                fillStats(chargeTotalResidual[direction], totalRow.bias, totalRow.stddev,
                          totalRow.rmse);
                outCharge = totalRow;
                chargeSummary.Fill();
            }
        }
    }
    data->cd();
    positionSummary.Write();
    data->cd();
    chargeSummary.Write();
    data->cd();
    for (int method = 0; method < nMethods; ++method)
        TNamed(TString::Format("method_%d", method).Data(), methodNames[method].c_str()).Write();
    TParameter<int>("method_count", nMethods).Write();
    TParameter<Long64_t>("count", referenceCount).Write();
    TParameter<double>("z_ref_mm", referenceZRef).Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存径迹单读出条方法比较输出：" << outputFile << '\n';
        return;
    }
    data->cd();
    TNamed("compare_status", "success").Write("", TObject::kOverwrite);
}
