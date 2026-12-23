#include "Script/DeconvPlotScript_AIinit.h"

#include <TCanvas.h>
#include <TDirectory.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TPad.h>
#include <TStyle.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "Algorithm/AnalysisPlotUtils.h"
#include "Algorithm/Deconvolution/DeconvInit_AIinit.h"
#include "Event/DataModel.h"
#include "Script/Base/ScriptFactory.h"

bool DeconvPlotScript_AIinit::Validate() const {
  const auto cfg = DeconvInit::LoadCommonConfig(GetConfig(), m_scriptConfig);
  if (cfg.merged.value("drawMaxEvents", 1000) < 0) {
    std::cerr << "DeconvPlotScript_AIinit: drawMaxEvents must be non-negative.\n";
    return false;
  }
  return true;
}

void DeconvPlotScript_AIinit::Print() const {
  const auto cfg = DeconvInit::LoadCommonConfig(GetConfig(), m_scriptConfig);
  std::cout << "  DeconvPlotScript_AIinit Configuration:\n"
            << "  Analysis input: " << DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.analysisFile) << '\n'
            << "  Deconv input: " << DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.deconvFile) << '\n'
            << "  Plot output: " << DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.plotFile) << '\n'
            << "  Maximum event displays: " << cfg.merged.value("drawMaxEvents", 1000) << '\n';
}

bool DeconvPlotScript_AIinit::Execute() {
  if (!Validate()) return false;
  const auto cfg = DeconvInit::LoadCommonConfig(GetConfig(), m_scriptConfig);
  const std::string analysisFile = DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.analysisFile);
  const std::string deconvFile = DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.deconvFile);
  const std::string plotFile = DeconvInit::ResolveOutputPath(GetOutputDir(), cfg.plotFile);
  return DrawDeconvAnalysisResults(analysisFile, deconvFile, plotFile, cfg.cuts.pitchwidth,
                                   cfg.merged.value("drawMaxEvents", 1000),
                                   cfg.merged.value("gaussianFitNoErrorBars", false));
}

REGISTER_SCRIPT("DeconvPlotScript_AIinit", DeconvPlotScript_AIinit);

// 输入为本流程生成的分析 ROOT、逐条电荷 ROOT；输出画布统一写入独立 plotFile。
// X/Y 条间距单位 mm，事件图数量非负。分析文件以只读方式打开，不修改原始数值与直方图。
bool DeconvPlotScript_AIinit::DrawDeconvAnalysisResults(const std::string& analysisFile, const std::string& deconvFile,
                                                        const std::string& plotFile, const double (&stripPitch)[2],
                                                        int drawMaxEvents, bool gaussianFitNoErrorBars) {
  // ===== 1. 读取已完成标定和验证的 ROOT 结果 =====
  TFile input(analysisFile.c_str(), "READ");
  if (input.IsZombie()) {
    std::cerr << "DrawDeconvAnalysisResults: cannot draw missing analysis file " << analysisFile << std::endl;
    return false;
  }

  const auto plotParent = std::filesystem::path(plotFile).parent_path();
  if (!plotParent.empty()) std::filesystem::create_directories(plotParent);
  TFile output(plotFile.c_str(), "RECREATE");
  if (output.IsZombie()) {
    std::cerr << "DrawDeconvAnalysisResults: cannot create plot file " << plotFile << std::endl;
    return false;
  }

  // 读取 X/Y 位置协方差、残差及全样本分层诊断。
  TH2D* positionCovariance[2]{};
  TH2D* positionCorrelation[2]{};
  TH2D* chargeCorrelation[2]{};
  TH1D* positionBias[2]{};
  TH1D* positionResidual[2]{};
  TH1D* angleResidual[2]{};
  TH1D* chargeCentroidResidual[2]{};
  std::vector<TH1D> tierPositionResidual[2];
  for (int type = 0; type < 2; ++type) {
    const char direction = type == 0 ? 'X' : 'Y';
    positionCovariance[type] = input.Get<TH2D>(Form("covariance%c", direction));
    positionCorrelation[type] = input.Get<TH2D>(Form("correlation%c", direction));
    chargeCorrelation[type] = input.Get<TH2D>(Form("chargeCorrelation%c", direction));
    positionBias[type] = input.Get<TH1D>(Form("positionBias%c", direction));
    positionResidual[type] = input.Get<TH1D>(Form("hres_%c", direction));
    angleResidual[type] = input.Get<TH1D>(Form("angleResidual%c", direction));
    chargeCentroidResidual[type] = input.Get<TH1D>(Form("hres_charge_%c", direction));
    if (!positionCovariance[type] || !positionCorrelation[type] || !chargeCorrelation[type] || !positionBias[type] ||
        !positionResidual[type] || !angleResidual[type] || !chargeCentroidResidual[type]) {
      std::cerr << "DrawDeconvAnalysisResults: missing " << direction << " histogram required for drawing.\n";
      return false;
    }
  }
  const int nTier = positionCovariance[0]->GetNbinsX();
  // 协方差来自全部入选事件的位置残差；去平移、去直线的投影矩阵仅作诊断，不参与径迹拟合。
  std::vector<double> diagnosticCovariance[2][2];
  auto* covarianceSummary = input.Get<TTree>("covarianceSummary");
  if (!covarianceSummary) {
    std::cerr << "DrawDeconvAnalysisResults: missing covarianceSummary tree.\n";
    return false;
  }
  int diagnosticType = 0;
  std::vector<double>* meanRemovedValues = nullptr;
  std::vector<double>* lineRemovedValues = nullptr;
  covarianceSummary->SetBranchAddress("type", &diagnosticType);
  covarianceSummary->SetBranchAddress("meanRemovedCovariance", &meanRemovedValues);
  covarianceSummary->SetBranchAddress("lineRemovedCovariance", &lineRemovedValues);
  for (Long64_t entry = 0; entry < covarianceSummary->GetEntries(); ++entry) {
    covarianceSummary->GetEntry(entry);
    if (diagnosticType < 0 || diagnosticType > 1 || !meanRemovedValues || !lineRemovedValues) continue;
    diagnosticCovariance[diagnosticType][0] = *meanRemovedValues;
    diagnosticCovariance[diagnosticType][1] = *lineRemovedValues;
  }
  covarianceSummary->ResetBranchAddresses();

  for (int type = 0; type < 2; ++type) {
    const char direction = type == 0 ? 'X' : 'Y';
    auto* savedMatrix = input.Get<TCanvas>(Form("tierResidualPairs%c", direction));
    tierPositionResidual[type].reserve(nTier);
    for (int tier = 0; tier < nTier; ++tier) {
      const std::string histogramName = Form("tierResidual%c%d", direction, tier);
      auto* histogram = input.Get<TH1D>(histogramName.c_str());
      if (!histogram && savedMatrix) {
        auto* pad = savedMatrix->GetPad(tier * nTier + tier + 1);
        if (pad) {
          histogram = dynamic_cast<TH1D*>(pad->GetPrimitive((histogramName + "_copy").c_str()));
        }
      }
      if (!histogram) {
        std::cerr << "DrawDeconvAnalysisResults: missing " << histogramName << std::endl;
        return false;
      }
      // 独立复制并脱离目录，替换旧总画布时保留一维层残差数据。
      tierPositionResidual[type].emplace_back(*histogram);
      tierPositionResidual[type].back().SetDirectory(nullptr);
      tierPositionResidual[type].back().SetName(histogramName.c_str());
    }
  }

  output.cd();
  gStyle->SetOptStat(0);
  gStyle->SetPaintTextFormat(".3f");

  // ===== 2. 比较原始、去共同平移及去最佳直线的位置协方差 =====
  // X/Y 各三种模式，协方差和相关系数各六张子图，仅随两张总画布保存。
  TH2D covarianceModes[2][3];
  TH2D correlationModes[2][3];
  const char* modeTitle[3] = {"Raw", "Common mean removed", "Best line removed"};
  for (int type = 0; type < 2; ++type) {
    const char direction = type == 0 ? 'X' : 'Y';
    for (int mode = 0; mode < 3; ++mode) {
      covarianceModes[type][mode].SetNameTitle(
          Form("diagnosticCovariance%c%d", direction, mode),
          Form("%c: %s;tier;tier;covariance [mm^{2}]", direction, modeTitle[mode]));
      covarianceModes[type][mode].SetBins(nTier, 0, nTier, nTier, 0, nTier);
      correlationModes[type][mode].SetNameTitle(Form("diagnosticCorrelation%c%d", direction, mode),
                                                Form("%c: %s;tier;tier;correlation", direction, modeTitle[mode]));
      correlationModes[type][mode].SetBins(nTier, 0, nTier, nTier, 0, nTier);
      covarianceModes[type][mode].SetDirectory(nullptr);
      correlationModes[type][mode].SetDirectory(nullptr);
      covarianceModes[type][mode].SetStats(false);
      correlationModes[type][mode].SetStats(false);
      for (int i = 0; i < nTier; ++i) {
        const std::string label = std::to_string(i);
        covarianceModes[type][mode].GetXaxis()->SetBinLabel(i + 1, label.c_str());
        covarianceModes[type][mode].GetYaxis()->SetBinLabel(i + 1, label.c_str());
        correlationModes[type][mode].GetXaxis()->SetBinLabel(i + 1, label.c_str());
        correlationModes[type][mode].GetYaxis()->SetBinLabel(i + 1, label.c_str());
        for (int j = 0; j < nTier; ++j) {
          const double value = mode == 0 ? positionCovariance[type]->GetBinContent(i + 1, j + 1)
                                         : diagnosticCovariance[type][mode - 1][i * nTier + j];
          covarianceModes[type][mode].SetBinContent(i + 1, j + 1, value);
        }
      }
      for (int i = 0; i < nTier; ++i) {
        for (int j = 0; j < nTier; ++j) {
          const double denominator =
              std::sqrt(std::max(0., covarianceModes[type][mode].GetBinContent(i + 1, i + 1) *
                                         covarianceModes[type][mode].GetBinContent(j + 1, j + 1)));
          correlationModes[type][mode].SetBinContent(
              i + 1, j + 1,
              denominator > 0. ? covarianceModes[type][mode].GetBinContent(i + 1, j + 1) / denominator : 0.);
        }
      }
      correlationModes[type][mode].SetMinimum(-1.);
      correlationModes[type][mode].SetMaximum(1.);
    }
    double maximum = 0.;
    for (int mode = 0; mode < 3; ++mode) {
      for (int i = 1; i <= nTier; ++i) {
        for (int j = 1; j <= nTier; ++j) {
          maximum = std::max(maximum, std::abs(covarianceModes[type][mode].GetBinContent(i, j)));
        }
      }
    }
    for (int mode = 0; mode < 3; ++mode) {
      covarianceModes[type][mode].SetMinimum(-maximum);
      covarianceModes[type][mode].SetMaximum(maximum);
    }
  }
  TCanvas covarianceModeCanvas("covarianceModeComparison", "Raw and reference-mode-removed covariance", 2100, 1300);
  TCanvas correlationModeCanvas("correlationModeComparison", "Raw and reference-mode-removed correlation", 2100, 1300);
  covarianceModeCanvas.Divide(3, 2);
  correlationModeCanvas.Divide(3, 2);
  for (int type = 0; type < 2; ++type) {
    for (int mode = 0; mode < 3; ++mode) {
      const int pad = 3 * type + mode + 1;
      covarianceModeCanvas.cd(pad);
      gPad->SetRightMargin(0.15);
      AnalysisPlotUtils::DrawMatrixWithValues(&covarianceModes[type][mode], "%.4f");
      correlationModeCanvas.cd(pad);
      gPad->SetRightMargin(0.15);
      AnalysisPlotUtils::DrawMatrixWithValues(&correlationModes[type][mode], "%.3f");
    }
  }
  covarianceModeCanvas.Write("", TObject::kOverwrite);
  correlationModeCanvas.Write("", TObject::kOverwrite);

  // ===== 3. 汇总位置协方差、相关系数和逐层位置偏差 =====
  TCanvas covarianceCanvas("covarianceOverview", "Tier covariance", 1400, 1500);
  covarianceCanvas.Divide(2, 3);
  for (int type = 0; type < 2; ++type) {
    covarianceCanvas.cd(type + 1);
    positionCovariance[type]->DrawCopy("COLZ TEXT");
    covarianceCanvas.cd(type + 3);
    positionCorrelation[type]->DrawCopy("COLZ TEXT");
    covarianceCanvas.cd(type + 5);
    positionBias[type]->DrawCopy("HIST");
  }
  covarianceCanvas.Write("", TObject::kOverwrite);

  // ===== 4. 绘制各层重建电荷的相关系数 =====
  TCanvas chargeCanvas("chargeCorrelation", "Tier charge correlation", 1400, 700);
  chargeCanvas.Divide(2, 1);
  for (int type = 0; type < 2; ++type) {
    chargeCanvas.cd(type + 1);
    chargeCorrelation[type]->DrawCopy("COLZ TEXT");
  }
  chargeCanvas.Write("", TObject::kOverwrite);

  // ===== 5. 按层号绘制全样本的残差三角矩阵 =====
  // 行、列均对应层号；对角线是一维层残差，下三角是两层残差分布，上三角留空。

  for (int type = 0; type < 2; ++type) {
    const char direction = type == 0 ? 'X' : 'Y';
    const std::string canvasName = Form("tierResidualPairs%c", direction);
    auto* previousCanvas = input.Get<TCanvas>(canvasName.c_str());

    // 首次绘图读取独立二维直方图；兼容旧分析文件时读取已保存总画布内的副本。
    std::vector<TH2D> pairHistograms;
    pairHistograms.reserve(nTier * (nTier - 1) / 2);
    for (int first = 0; first < nTier; ++first) {
      for (int second = first + 1; second < nTier; ++second) {
        const std::string histogramName = Form("tierResidualPair%c%d_%d", direction, first, second);
        auto* histogram = input.Get<TH2D>(histogramName.c_str());
        if (!histogram && previousCanvas) {
          for (auto* primitive : *previousCanvas->GetListOfPrimitives()) {
            auto* pad = dynamic_cast<TPad*>(primitive);
            if (!pad) continue;
            histogram = dynamic_cast<TH2D*>(pad->GetPrimitive((histogramName + "_copy").c_str()));
            if (histogram) break;
          }
        }
        if (!histogram) {
          std::cerr << "DrawDeconvAnalysisResults: missing residual-pair histogram " << histogramName << std::endl;
          return false;
        }
        pairHistograms.emplace_back(*histogram);
        pairHistograms.back().SetDirectory(nullptr);
        // 复制来源可能已有 _copy 后缀，恢复数据名，避免每次重画累加后缀。
        pairHistograms.back().SetName(histogramName.c_str());
      }
    }
    delete previousCanvas;

    TCanvas pairCanvas(canvasName.c_str(), Form("%c tier residual matrix (all events)", direction), 320 * nTier,
                       320 * nTier);
    pairCanvas.Divide(nTier, nTier, 0.002, 0.002);
    for (int tier = 0; tier < nTier; ++tier) {
      pairCanvas.cd(tier * nTier + tier + 1);
      auto* histogram = &tierPositionResidual[type][tier];
      histogram->SetTitle(Form("%c tier %d: mean=%.4f mm, RMS=%.4f mm;residual [mm];clusters", direction, tier,
                               histogram->GetMean(), histogram->GetRMS()));
      histogram->SetLineColor(kBlue + 1);
      histogram->DrawCopy("HIST");
    }
    int pairIndex = 0;
    for (int first = 0; first < nTier; ++first) {
      for (int second = first + 1; second < nTier; ++second, ++pairIndex) {
        // ROOT pad 从左上角按行编号；行 second、列 first 定位下三角。
        pairCanvas.cd(second * nTier + first + 1);
        gPad->SetRightMargin(0.15);
        gPad->SetLogz();
        auto& histogram = pairHistograms[pairIndex];
        histogram.DrawCopy("COLZ");
        TLatex label;
        label.SetNDC();
        label.SetTextSize(0.042);
        label.DrawLatex(0.14, 0.91,
                        Form("#rho = %.3f, N = %.0f", histogram.GetCorrelationFactor(), histogram.GetEntries()));
      }
    }
    pairCanvas.Write("", TObject::kOverwrite);
  }

  // ===== 6. 汇总全样本的位置、角度及电荷重心残差 =====
  TCanvas resolutionCanvas("resolutionOverview", "Experimental residual overview", 1500, 1200);
  resolutionCanvas.Divide(1, 3);
  resolutionCanvas.cd(1);
  AnalysisPlotUtils::DrawResidualPair(positionResidual[0], positionResidual[1]);
  resolutionCanvas.cd(2);
  AnalysisPlotUtils::DrawResidualPair(angleResidual[0], angleResidual[1]);
  resolutionCanvas.cd(3);
  AnalysisPlotUtils::DrawResidualPair(chargeCentroidResidual[0], chargeCentroidResidual[1]);
  resolutionCanvas.Write("", TObject::kOverwrite);

  // 四幅图分别展示 X/Y 位置和角度残差的高斯核心拟合。
  TCanvas fitCanvas("resolutionGaussianFits", "All-event position and angle Gaussian fits", 1500, 1000);
  fitCanvas.Divide(2, 2);
  for (int type = 0; type < 2; ++type) {
    const char direction = type == 0 ? 'X' : 'Y';
    for (int observable = 0; observable < 2; ++observable) {
      TH1D* histogram = observable == 0 ? positionResidual[type] : angleResidual[type];
      const char* functionName = observable == 0 ? Form("f_res_%c", direction) : Form("f_angle_res_%c", direction);
      auto* fit = histogram->GetFunction(functionName);
      if (!fit) {
        std::cerr << "DrawDeconvAnalysisResults: missing Gaussian fit for " << histogram->GetName() << '\n';
        return false;
      }
      fitCanvas.cd(observable * 2 + type + 1);
      gPad->SetLeftMargin(0.13);
      gPad->SetBottomMargin(0.12);
      histogram->SetLineColor(type == 0 ? kBlue + 1 : kRed + 1);
      histogram->SetMarkerColor(type == 0 ? kBlue + 1 : kRed + 1);
      histogram->SetMarkerStyle(20);
      histogram->SetMarkerSize(0.45);
      histogram->SetTitle(Form("%c %s residual;residual [%s];clusters", direction,
                               observable == 0 ? "position" : "angle", observable == 0 ? "mm" : "deg"));
      if (gaussianFitNoErrorBars) {
        histogram->SetLineWidth(2);
        histogram->Draw("HIST");
      } else {
        histogram->Draw("E");
      }
      fit->SetLineColor(kBlack);
      fit->SetLineWidth(2);
      fit->Draw("SAME");
      const char* unit = observable == 0 ? "mm" : "deg";
      TLatex label;
      label.SetNDC();
      label.SetTextSize(0.035);
      label.DrawLatex(0.55, 0.85, Form("N = %.0f", histogram->GetEntries()));
      label.DrawLatex(0.55, 0.79, Form("#mu = %.4f #pm %.4f %s", fit->GetParameter(1), fit->GetParError(1), unit));
      label.DrawLatex(0.55, 0.73,
                      Form("#sigma = %.4f #pm %.4f %s", std::abs(fit->GetParameter(2)), fit->GetParError(2), unit));
      if (fit->GetNDF() > 0) {
        label.DrawLatex(0.55, 0.67, Form("#chi^{2}/ndf = %.2f", fit->GetChisquare() / fit->GetNDF()));
      }
    }
  }
  output.cd();
  fitCanvas.Write("", TObject::kOverwrite);

  // ===== 7. 绘制逐条分层电荷和重建、参考径迹 =====
  // 为前 drawMaxEvents 个入选事例叠加逐层重建点、协方差拟合径迹和外部 Tracker 参考径迹。
  // selectedClusters 保存最终选择和精对齐后的局域参考直线；每根条的逐层
  // 电荷则从 DeConvInfo.root 的 Normal 树读取，避免在分析树中重复保存数据。
  if (drawMaxEvents > 0) {
    struct EventDisplayRecord {
      bool valid = false;
      ClusterDeconv cluster;
      ClusterResidual residual;
    };
    using EventKey = std::pair<int, int>;  // event, DUT ID
    std::map<EventKey, std::array<EventDisplayRecord, 2>> displayRecords;

    auto* selectedTree = input.Get<TTree>("selectedClusters");
    if (!selectedTree) {
      std::cerr << "DrawDeconvAnalysisResults: selectedClusters is missing; "
                   "event displays were not drawn.\n";
    } else {
      int selectedEvent = 0, selectedDutID = 0;
      ClusterDeconv* selectedCluster = nullptr;
      ClusterResidual* selectedResidual = nullptr;
      selectedTree->SetBranchAddress("event", &selectedEvent);
      selectedTree->SetBranchAddress("dutID", &selectedDutID);
      selectedTree->SetBranchAddress("cluster", &selectedCluster);
      selectedTree->SetBranchAddress("residual", &selectedResidual);
      for (Long64_t entry = 0; entry < selectedTree->GetEntries(); ++entry) {
        selectedTree->GetEntry(entry);
        if (!selectedCluster || !selectedResidual || selectedCluster->type < 0 || selectedCluster->type > 1) continue;
        const EventKey key{selectedEvent, selectedDutID};
        auto recordIt = displayRecords.find(key);
        if (recordIt == displayRecords.end()) {
          if (displayRecords.size() >= static_cast<size_t>(drawMaxEvents)) continue;
          recordIt = displayRecords.emplace(key, std::array<EventDisplayRecord, 2>{}).first;
        }
        auto& record = recordIt->second[selectedCluster->type];
        record.valid = true;
        record.cluster = *selectedCluster;
        record.residual = *selectedResidual;
      }
      selectedTree->ResetBranchAddresses();

      TFile deconvInput(deconvFile.c_str(), "READ");
      auto* deconvTree = deconvInput.Get<TTree>("DeconvTree_Normal");
      if (!deconvTree) {
        std::cerr << "DrawDeconvAnalysisResults: no DeconvTree_Normal in " << deconvFile
                  << "; event displays were not drawn.\n";
      } else {
        int eventID = 0, dutID = 0;
        std::vector<StripHitDeconv>* stripHitDeconvs = nullptr;
        deconvTree->SetBranchAddress("eventID", &eventID);
        deconvTree->SetBranchAddress("dutID", &dutID);
        deconvTree->SetBranchAddress("StripHitDeconvs", &stripHitDeconvs);

        output.cd();
        TDirectory* displayDirectory = output.mkdir("eventDisplays", "Selected-cluster charge and track displays");
        TDirectory* directionDirectory[2]{};
        for (int type = 0; type < 2; ++type) {
          const char* direction = type == 0 ? "X" : "Y";
          directionDirectory[type] = displayDirectory->GetDirectory(direction);
          if (!directionDirectory[type]) directionDirectory[type] = displayDirectory->mkdir(direction);
        }

        int displaysWritten = 0;
        for (Long64_t entry = 0; entry < deconvTree->GetEntries(); ++entry) {
          deconvTree->GetEntry(entry);
          const auto displayIt = displayRecords.find({eventID, dutID});
          if (displayIt == displayRecords.end() || !stripHitDeconvs) continue;
          for (int type = 0; type < 2; ++type) {
            const auto& record = displayIt->second[type];
            if (!record.valid || record.residual.z_vec.size() < 2 ||
                record.cluster.n_tier != static_cast<int>(record.residual.z_vec.size()))
              continue;
            const int displayNTier = record.cluster.n_tier;
            std::vector<double> zEdges(displayNTier + 1, 0.);
            for (int tier = 1; tier < displayNTier; ++tier)
              zEdges[tier] = 0.5 * (record.residual.z_vec[tier - 1] + record.residual.z_vec[tier]);
            zEdges.front() =
                record.residual.z_vec.front() - 0.5 * (record.residual.z_vec[1] - record.residual.z_vec.front());
            zEdges.back() = record.residual.z_vec.back() +
                            0.5 * (record.residual.z_vec.back() - record.residual.z_vec[displayNTier - 2]);

            const char direction = type == 0 ? 'X' : 'Y';
            const std::string objectName = Form("chargeTrackEvent%dDut%d%c", eventID, dutID, direction);
            TH2D charge2d(
                ("h_" + objectName).c_str(),
                Form("Event %d DUT %d %c strip charge;strip ID;local z [mm];charge", eventID, dutID, direction), 256,
                0.5, 256.5, displayNTier, zEdges.data());
            charge2d.SetDirectory(nullptr);
            charge2d.SetStats(false);
            charge2d.SetMinimum(0.);
            if (!record.cluster.stripIDs.empty()) {
              const auto [minStrip, maxStrip] =
                  std::minmax_element(record.cluster.stripIDs.begin(), record.cluster.stripIDs.end());
              charge2d.GetXaxis()->SetRangeUser(std::max(0.5, *minStrip - 4.5), std::min(256.5, *maxStrip + 4.5));
            }
            for (const auto& strip : *stripHitDeconvs) {
              if (strip.type != type || std::find(record.cluster.stripIDs.begin(), record.cluster.stripIDs.end(),
                                                  strip.ID) == record.cluster.stripIDs.end())
                continue;
              for (int tier = 0; tier < displayNTier && tier < static_cast<int>(strip.chargetier.size()); ++tier)
                charge2d.SetBinContent(strip.ID, tier + 1, strip.chargetier[tier]);
            }

            TGraph reconstructedPoints;
            reconstructedPoints.SetName(("points_" + objectName).c_str());
            reconstructedPoints.SetMarkerStyle(20);
            reconstructedPoints.SetMarkerSize(1.0);
            reconstructedPoints.SetMarkerColor(kBlack);
            TGraph correctedPoints;
            correctedPoints.SetName(("corrected_" + objectName).c_str());
            correctedPoints.SetMarkerStyle(24);
            correctedPoints.SetMarkerSize(1.15);
            correctedPoints.SetMarkerColor(kGreen + 2);
            for (int tier = 0; tier < displayNTier; ++tier) {
              if (tier >= static_cast<int>(record.residual.position.size()) ||
                  !std::isfinite(record.residual.position[tier]))
                continue;
              reconstructedPoints.SetPoint(reconstructedPoints.GetN(),
                                           record.residual.position[tier] / stripPitch[type],
                                           record.residual.z_vec[tier]);
              // 重建径迹使用减去全样本估计的层偏差的位置；同时画出原始重心与同坐标的校正重心。
              correctedPoints.SetPoint(
                  correctedPoints.GetN(),
                  (record.residual.position[tier] - positionBias[type]->GetBinContent(tier + 1)) / stripPitch[type],
                  record.residual.z_vec[tier]);
            }

            TGraph fittedTrack(2), referenceTrack(2);
            fittedTrack.SetName(("fit_" + objectName).c_str());
            fittedTrack.SetLineColor(kBlue + 1);
            fittedTrack.SetLineWidth(3);
            referenceTrack.SetName(("reference_" + objectName).c_str());
            referenceTrack.SetLineColor(kRed + 1);
            referenceTrack.SetLineStyle(2);
            referenceTrack.SetLineWidth(3);
            for (int endpoint = 0; endpoint < 2; ++endpoint) {
              const double z = endpoint == 0 ? zEdges.front() : zEdges.back();
              fittedTrack.SetPoint(endpoint, (record.cluster.track.b + record.cluster.track.k * z) / stripPitch[type],
                                   z);
              referenceTrack.SetPoint(endpoint, (record.residual.trueB + record.residual.trueK * z) / stripPitch[type],
                                      z);
            }

            TCanvas canvas(objectName.c_str(), charge2d.GetTitle(), 900, 700);
            canvas.SetRightMargin(0.15);
            charge2d.Draw("COLZ");
            reconstructedPoints.Draw("P SAME");
            correctedPoints.Draw("P SAME");
            if (record.cluster.track.isValid) fittedTrack.Draw("L SAME");
            referenceTrack.Draw("L SAME");
            TLegend legend(0.12, 0.68, 0.50, 0.89);
            legend.SetBorderSize(0);
            legend.SetFillStyle(0);
            legend.AddEntry(&reconstructedPoints, "raw tier centroid", "p");
            legend.AddEntry(&correctedPoints, "bias-corrected centroid", "p");
            if (record.cluster.track.isValid) legend.AddEntry(&fittedTrack, "covariance track", "l");
            legend.AddEntry(&referenceTrack, "external reference track", "l");
            legend.Draw();
            directionDirectory[type]->WriteTObject(&canvas, objectName.c_str(), "Overwrite");
            ++displaysWritten;
          }
        }
        deconvTree->ResetBranchAddresses();
        std::cout << "反卷积事件画布已保存： " << displaysWritten << " canvases for " << displayRecords.size()
                  << " events.\n";
      }
      deconvInput.Close();
    }
  }

  // output 和 input 最后析构，保证引用文件内直方图的画布先释放。
  std::cout << "反卷积诊断画布已保存： " << plotFile << std::endl;
  return true;
}
