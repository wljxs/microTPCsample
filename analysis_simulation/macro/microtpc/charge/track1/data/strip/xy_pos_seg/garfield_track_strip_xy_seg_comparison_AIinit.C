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

// 输入约定：resultFiles 为同一批 20° 斜入射径迹事例的 5 个独立方法结果，顺序固定为
// global_nnls、seg_truth_layer_nnls、seg_iter_layer_nnls、seg_truth_subz_nnls、
// seg_iter_subz_nnls（方法 0..4），均含 data/solve_status、data/method_name、
// data/prepared_file、data/template_file、data/count、data/has_layers、data/has_charge 与
// data/events（7 Branch：event、x/y_layer_mm[5]、x/y_charge_layer[5]、x/y_track_mm）。
// 本宏核对 solve_status、method_name 与顺序、关键指针、prepared_file 与 count 一致性、
// template_file 前 3 方法一致且后 2 方法一致，并读取 prepared events/count/tierCenter 后
// 生成 data/position_summary（90 行）、data/charge_summary（60 行）与比较元数据；
// 真值 track_mid_x/y（z=2.5 mm）、kx/ky、tier_avalanche_ne 从方法记录的 prepared_file 读取；
// z_ref_mm=2.5；无 fit_summary。
void garfield_track_strip_xy_seg_comparison_AIinit(const std::vector<std::string>& resultFiles,
                                                   const char* outputFile) {
    const int nLayers = 5;
    const int nMethods = static_cast<int>(resultFiles.size());
    const double zRef = 2.5;
    if (nMethods != 5) {
        std::cerr << "需要 5 个独立方法结果。\n";
        return;
    }
    const std::vector<std::string> expectedMethods = {
        "global_nnls", "seg_truth_layer_nnls", "seg_iter_layer_nnls",
        "seg_truth_subz_nnls", "seg_iter_subz_nnls"};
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
    std::string layerTemplateFile;
    std::string subzTemplateFile;
    Long64_t referenceCount = 0;
    double layerZ[nLayers]{};
    std::vector<double> preparedMidX, preparedMidY, preparedKx, preparedKy;
    std::vector<Long64_t> preparedTruth;
    auto fillStats = [](const std::vector<double>& values, double& mean,
                        double& standardDeviation, double& rms) {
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
    // ===== 1. 逐方法核对 solve_status、关键指针、prepared_file 与 count 一致性 =====
    for (int method = 0; method < nMethods; ++method) {
        TFile result(resultFiles[method].c_str(), "READ");
        const auto* status = result.Get<TNamed>("data/solve_status");
        const auto* methodKey = result.Get<TNamed>("data/method_name");
        const auto* preparedKey = result.Get<TNamed>("data/prepared_file");
        const auto* templateKey = result.Get<TNamed>("data/template_file");
        const auto* hasLayersParam = result.Get<TParameter<int>>("data/has_layers");
        const auto* hasChargeParam = result.Get<TParameter<int>>("data/has_charge");
        const auto* countParam = result.Get<TParameter<Long64_t>>("data/count");
        auto* events = result.Get<TTree>("data/events");
        if (result.IsZombie() || !status || !methodKey || !preparedKey || !templateKey ||
            !hasLayersParam || !hasChargeParam || !countParam || !events ||
            std::string(status->GetTitle()) != "success") {
            std::cerr << "无法读取方法结果：" << resultFiles[method] << '\n';
            return;
        }
        const std::string templateName = templateKey->GetTitle();
        if (templateName.empty()) {
            std::cerr << "方法结果缺少 template_file：" << resultFiles[method] << '\n';
            return;
        }
        methodNames[method] = methodKey->GetTitle();
        if (methodNames[method] != expectedMethods[method]) {
            std::cerr << "方法名称与方法顺序不匹配：" << resultFiles[method] << '\n';
            return;
        }
        if (method == 0) {
            preparedFile = preparedKey->GetTitle();
            if (preparedFile.empty()) {
                std::cerr << "方法结果缺少 prepared_file：" << resultFiles[method] << '\n';
                return;
            }
            referenceCount = countParam->GetVal();
            layerTemplateFile = templateName;
        } else if (preparedFile != preparedKey->GetTitle()) {
            std::cerr << "方法结果对应的 prepared_file 不一致：" << resultFiles[method] << '\n';
            return;
        } else if (referenceCount != countParam->GetVal()) {
            std::cerr << "方法结果对应的 count 不一致：" << resultFiles[method] << '\n';
            return;
        }
        if (method >= 1 && method <= 2 && templateName != layerTemplateFile) {
            std::cerr << "layer 模板文件在前 3 个方法中不一致：" << resultFiles[method] << '\n';
            return;
        }
        if (method == 3) {
            subzTemplateFile = templateName;
        } else if (method == 4 && templateName != subzTemplateFile) {
            std::cerr << "subz 模板文件在后 2 个方法中不一致：" << resultFiles[method] << '\n';
            return;
        }
        if (events->GetEntries() != countParam->GetVal()) {
            std::cerr << "方法结果的 count 与 events 条目不一致：" << resultFiles[method] << '\n';
            return;
        }
    }
    // ===== 2. 由 prepared_file 读取真值 z=2.5 处 track_mid、斜率、层电荷与层中心 =====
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
        preparedEvents->SetBranchStatus("*", 0);
        for (const char* name : {"track_mid_x", "track_mid_y", "kx", "ky",
                                 "tier_avalanche_ne"})
            preparedEvents->SetBranchStatus(name, 1);
        double midX = 0., midY = 0., slopeX = 0., slopeY = 0.;
        Long64_t truthNe[nLayers]{};
        preparedEvents->SetBranchAddress("track_mid_x", &midX);
        preparedEvents->SetBranchAddress("track_mid_y", &midY);
        preparedEvents->SetBranchAddress("kx", &slopeX);
        preparedEvents->SetBranchAddress("ky", &slopeY);
        preparedEvents->SetBranchAddress("tier_avalanche_ne", truthNe);
        preparedMidX.resize(preparedEntries);
        preparedMidY.resize(preparedEntries);
        preparedKx.resize(preparedEntries);
        preparedKy.resize(preparedEntries);
        preparedTruth.resize(static_cast<size_t>(preparedEntries) * nLayers);
        for (Long64_t entry = 0; entry < preparedEntries; ++entry) {
            if (preparedEvents->GetEntry(entry) <= 0) {
                std::cerr << "读取准备事例失败：" << preparedFile << '\n';
                return;
            }
            preparedMidX[entry] = midX;
            preparedMidY[entry] = midY;
            preparedKx[entry] = slopeX;
            preparedKy[entry] = slopeY;
            for (int layer = 0; layer < nLayers; ++layer)
                preparedTruth[static_cast<size_t>(entry) * nLayers + layer] = truthNe[layer];
        }
    }
    // ===== 3. 创建比较输出与汇总表 =====
    const std::filesystem::path destination(outputFile);
    if (!destination.parent_path().empty())
        std::filesystem::create_directories(destination.parent_path());
    TFile output(outputFile, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建 xy_pos_seg 方法比较输出：" << outputFile << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("compare_status", "failed").Write();
    TNamed("prepared_file", preparedFile.c_str()).Write();
    TNamed("layer_template_file", layerTemplateFile.c_str()).Write();
    TNamed("subz_template_file", subzTemplateFile.c_str()).Write();
    TNamed("definition",
           "核对 5 个方法（顺序 global_nnls、seg_truth_layer_nnls、seg_iter_layer_nnls、"
           "seg_truth_subz_nnls、seg_iter_subz_nnls）solve_status、method_name、prepared_file、"
           "template_file 与 count 一致后，按方法记录的 prepared_file 读取 z=2.5 mm 处 "
           "track_mid_x/y、kx/ky、tier_avalanche_ne 与 tierCenter；z_ref_mm=2.5。"
           "position_summary：direction 0=X、1=Y；observable 0=逐层 L0–L4（仅 tier_avalanche_ne>0 "
           "且位置有限；真值=k_true*tierCenter[l]+(track_mid-k_true*z_ref_mm)）、1=主 track "
           "（x/y_track_mm 对 track_mid）、2=track_fit（x/y_layer_mm 有限层等权 OLS 在 z_ref 处值"
           "对 track_mid）、3=slope（同一等权 OLS 斜率残差 mrad）、4=slope_q（层电荷 Q_l 加权斜率"
           "残差 mrad）；layer=-1 为非逐层行；unit 0=μm、1=mrad；residual=reco-truth；bias=均值、"
           "std=样本标准差(n-1)、rmse=sqrt(mean(res^2))；p50/p68 为 |residual| 分位；"
           "tail_gt200_frac 为 |residual|>200 占比；全范围 gaus_sigma 用 [min,max] 120 桶拟合、"
           "core ±2σ 再拟合，sigma=0 表示未拟合，gaus_status 0 成功/-1 未拟合/-2 失败；"
           "无 fit_summary。charge_summary：layer 0..4 与 -1=Total（Σ_l charge_layer[l]），"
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
                                                                 method, direction,
                                                                 observable, layer);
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
    // ===== 4. 逐方法计算位置、斜率、电荷统计量并写入汇总树 =====
    for (int method = 0; method < nMethods; ++method) {
        TFile result(resultFiles[method].c_str(), "READ");
        auto* events = result.Get<TTree>("data/events");
        if (!events) {
            std::cerr << "无法读取方法结果：" << resultFiles[method] << '\n';
            return;
        }
        const Long64_t entries = events->GetEntries();
        events->SetBranchStatus("*", 0);
        for (const char* name : {"x_track_mm", "y_track_mm", "x_layer_mm", "y_layer_mm",
                                 "x_charge_layer", "y_charge_layer"})
            events->SetBranchStatus(name, 1);
        double layerPos[2][nLayers]{}, chargeLayer[2][nLayers]{}, trackPos[2]{};
        events->SetBranchAddress("x_track_mm", &trackPos[0]);
        events->SetBranchAddress("y_track_mm", &trackPos[1]);
        events->SetBranchAddress("x_layer_mm", layerPos[0]);
        events->SetBranchAddress("y_layer_mm", layerPos[1]);
        events->SetBranchAddress("x_charge_layer", chargeLayer[0]);
        events->SetBranchAddress("y_charge_layer", chargeLayer[1]);
        std::vector<double> layerResidual[2][nLayers];
        std::vector<double> trackResidual[2], fitResidual[2], slopeResidual[2];
        std::vector<double> slopeQResidual[2];
        std::vector<double> chargeResidual[2][nLayers], chargeTotalResidual[2];
        Long64_t layerSampleCount[nLayers]{};
        for (Long64_t entry = 0; entry < entries; ++entry) {
            if (events->GetEntry(entry) <= 0) {
                std::cerr << "读取方法事例失败：" << resultFiles[method] << '\n';
                return;
            }
            const double truthMidX = preparedMidX[entry];
            const double truthMidY = preparedMidY[entry];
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
                const double truthMid = direction == 0 ? truthMidX : truthMidY;
                const double kTrue = direction == 0 ? kxTrue : kyTrue;
                const double truthIntercept = truthMid - kTrue * zRef;
                const double* layers = layerPos[direction];
                const double* charges = chargeLayer[direction];
                for (int layer = 0; layer < nLayers; ++layer) {
                    if (truth[layer] <= 0)
                        continue;
                    const double value = layers[layer];
                    if (!std::isfinite(value))
                        continue;
                    const double truthLayer = kTrue * layerZ[layer] + truthIntercept;
                    layerResidual[direction][layer].push_back((value - truthLayer) * 1000.);
                }
                int validLayerCount = 0;
                double sumZ = 0., sumU = 0., sumZZ = 0., sumZU = 0.;
                double sumW = 0., sumWz = 0., sumWu = 0., sumWzz = 0., sumWzu = 0.;
                int validWeightedCount = 0;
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
                    const double weight = charges[layer];
                    if (!(weight > 0.))
                        continue;
                    ++validWeightedCount;
                    sumW += weight;
                    sumWz += weight * z;
                    sumWu += weight * u;
                    sumWzz += weight * z * z;
                    sumWzu += weight * z * u;
                }
                const double szz = validLayerCount * sumZZ - sumZ * sumZ;
                if (validLayerCount >= 2 && szz > 0.) {
                    const double slope = (validLayerCount * sumZU - sumZ * sumU) / szz;
                    const double intercept = (sumU - slope * sumZ) / validLayerCount;
                    const double fitValue = slope * zRef + intercept;
                    fitResidual[direction].push_back((fitValue - truthMid) * 1000.);
                    slopeResidual[direction].push_back((slope - kTrue) * 1000.);
                }
                const double weightedDet = sumW * sumWzz - sumWz * sumWz;
                if (validWeightedCount >= 2 && weightedDet > 1e-12) {
                    const double slopeQ = (sumW * sumWzu - sumWz * sumWu) / weightedDet;
                    slopeQResidual[direction].push_back((slopeQ - kTrue) * 1000.);
                }
                const double trackValue = trackPos[direction];
                if (std::isfinite(trackValue))
                    trackResidual[direction].push_back((trackValue - truthMid) * 1000.);
                double chargeTotal = 0.;
                for (int layer = 0; layer < nLayers; ++layer) {
                    chargeTotal += charges[layer];
                    chargeResidual[direction][layer].push_back(charges[layer] -
                                                               static_cast<double>(truth[layer]));
                }
                chargeTotalResidual[direction].push_back(chargeTotal - truthTotal);
            }
        }
        for (int direction = 0; direction < 2; ++direction) {
            for (int layer = 0; layer < nLayers; ++layer) {
                addPositionRow(method, direction, 0, layer, 0,
                               static_cast<int>(layerSampleCount[layer]),
                               layerResidual[direction][layer]);
            }
            addPositionRow(method, direction, 1, -1, 0, static_cast<int>(entries),
                           trackResidual[direction]);
            addPositionRow(method, direction, 2, -1, 0, static_cast<int>(entries),
                           fitResidual[direction]);
            addPositionRow(method, direction, 3, -1, 1, static_cast<int>(entries),
                           slopeResidual[direction]);
            addPositionRow(method, direction, 4, -1, 1, static_cast<int>(entries),
                           slopeQResidual[direction]);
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
    data->cd();
    positionSummary.Write();
    data->cd();
    chargeSummary.Write();
    data->cd();
    for (int method = 0; method < nMethods; ++method)
        TNamed(TString::Format("method_%d", method).Data(), methodNames[method].c_str()).Write();
    TParameter<int>("method_count", nMethods).Write();
    TParameter<Long64_t>("count", referenceCount).Write();
    TParameter<double>("z_ref_mm", zRef).Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存 xy_pos_seg 方法比较输出：" << outputFile << '\n';
        return;
    }
    data->cd();
    TNamed("compare_status", "success").Write("", TObject::kOverwrite);
}
