// 迁移 ExpIterativeTrack 的方案 B。输入为同一 run 已保存的普通 NNLS、
// 延迟表和原始波形。波形空间用未白化的逐条 MAP-NNLS。
#include "Algorithm/AnalysisUtils.h"
#include "Algorithm/Deconvolution/DeconvCuts.h"
#include "Algorithm/Deconvolution/DeconvInit_AIinit.h"
#include "Event/DataModel.h"
#include "Script/Base/IScript.h"
#include "Script/Base/RawDataParser.h"
#include "Script/Base/ScriptFactory.h"

#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TTree.h>

#include <Eigen/Cholesky>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
constexpr int kDirections = 2;
constexpr int kStrips = 256;
constexpr int kHalfWindow[kDirections] = {2, 4};
constexpr double kTiny = 1e-12;

// 通用 N 变量非负二次规划精确求解（Lawson-Hanson 活动集）：min_{q>=0} (q^T G q - 2 c^T q)
bool SolveQuadNNLS(const Eigen::MatrixXd& G, const Eigen::VectorXd& c, Eigen::VectorXd& qOut) {
    const int n = static_cast<int>(c.size());
    qOut.setZero(n);
    std::vector<bool> passive(n, false);
    const int maxIter = 5 * n;

    for (int outer = 0; outer < maxIter; ++outer) {
        const Eigen::VectorXd w = c - G * qOut;
        int bestIdx = -1;
        double bestVal = 1e-12;
        for (int k = 0; k < n; ++k) {
            if (!passive[k] && w(k) > bestVal) {
                bestVal = w(k);
                bestIdx = k;
            }
        }
        if (bestIdx < 0)
            return qOut.allFinite();
        passive[bestIdx] = true;

        for (int inner = 0; inner < maxIter; ++inner) {
            std::vector<int> idx;
            idx.reserve(n);
            for (int k = 0; k < n; ++k)
                if (passive[k]) idx.push_back(k);
            const int np = static_cast<int>(idx.size());
            if (np == 0)
                break;

            Eigen::MatrixXd Gp(np, np);
            Eigen::VectorXd cp(np);
            for (int r = 0; r < np; ++r) {
                cp(r) = c(idx[r]);
                for (int col = 0; col < np; ++col)
                    Gp(r, col) = G(idx[r], idx[col]);
            }
            Eigen::LDLT<Eigen::MatrixXd> factor(Gp);
            if (factor.info() != Eigen::Success || !factor.isPositive()) return false;
            const Eigen::VectorXd sp = factor.solve(cp);
            if (!sp.allFinite()) return false;
            Eigen::VectorXd s = Eigen::VectorXd::Zero(n);
            bool allPos = true;
            for (int r = 0; r < np; ++r) {
                s(idx[r]) = sp(r);
                if (sp(r) <= 0.) allPos = false;
            }
            if (allPos) {
                qOut = s;
                break;
            }
            double alpha = std::numeric_limits<double>::infinity();
            for (int r = 0; r < np; ++r) {
                const int k = idx[r];
                if (s(k) <= 0.) {
                    const double den = qOut(k) - s(k);
                    if (den > kTiny)
                        alpha = std::min(alpha, qOut(k) / den);
                }
            }
            if (!std::isfinite(alpha))
                break;
            qOut += alpha * (s - qOut);
            for (int k = 0; k < n; ++k) {
                if (passive[k] && qOut(k) <= 1e-12) {
                    qOut(k) = 0.;
                    passive[k] = false;
                }
            }
        }
    }
    return false;
}

bool FitWeightedLine(const std::vector<double>& xTier,
                     const std::vector<double>& wTier,
                     const std::vector<double>& dz,
                     double& uOut, double& kOut) {
    const int nT = static_cast<int>(dz.size());
    double sw = 0., sz = 0., sx = 0., szz = 0., szx = 0.;
    int nValid = 0;
    for (int t = 0; t < nT; ++t) {
        if (wTier[t] <= kTiny || !std::isfinite(xTier[t]))
            continue;
        const double w = wTier[t];
        sw += w;
        sz += w * dz[t];
        sx += w * xTier[t];
        szz += w * dz[t] * dz[t];
        szx += w * dz[t] * xTier[t];
        ++nValid;
    }
    if (nValid < 2 || sw <= kTiny)
        return false;
    const double det = sw * szz - sz * sz;
    if (det <= kTiny) {
        uOut = sx / sw;
        kOut = 0.;
        return true;
    }
    uOut = (szz * sx - sz * szx) / det;
    kOut = (sw * szx - sz * sx) / det;
    return true;
}

struct InputTrack {
    int event = 0;
    int dutID = 0;
    double referencePosition = 0.;
    double referenceSlope = 0.;
    ClusterTrack baseline;
    std::vector<std::pair<double, Eigen::VectorXd>> stripPositionAndAtWave;
};

struct MapTrack {
    double position = std::numeric_limits<double>::quiet_NaN();
    double slope = std::numeric_limits<double>::quiet_NaN();
    bool valid = false;
    int iterationsUpdated = 0;
    std::vector<double> layerPositions;
    std::vector<double> layerCharge;
};

MapTrack Reconstruct(const InputTrack& input, const Eigen::MatrixXd& gram,
                     const std::vector<double>& dz, double lambda,
                     double priorWidthMm, int iterations) {
    MapTrack result;
    result.position = input.baseline.microTPCposition;
    result.slope = input.baseline.k;
    result.layerPositions.resize(dz.size());
    result.layerCharge.resize(dz.size());
    if (input.stripPositionAndAtWave.empty()) return result;

    const int nLayers = static_cast<int>(dz.size());
    Eigen::VectorXd charge;
    std::vector<double> layerCharge(nLayers);
    for (int iteration = 0; iteration < iterations; ++iteration) {
        std::fill(layerCharge.begin(), layerCharge.end(), 0.);
        std::vector<double> sumChargePosition(nLayers, 0.);
        for (const auto& [stripMm, atWave] : input.stripPositionAndAtWave) {
            // 对远离当前径迹的层电荷加二次惩罚。保留旧版归一化模板下的 lambda。
            Eigen::MatrixXd penalizedGram = gram;
            for (int tier = 0; tier < nLayers; ++tier) {
                const double dx = stripMm - (result.position + result.slope * dz[tier]);
                penalizedGram(tier, tier) += lambda * (dx * dx) / (priorWidthMm * priorWidthMm);
            }
            if (!SolveQuadNNLS(penalizedGram, atWave, charge)) return result;
            for (int tier = 0; tier < nLayers; ++tier) {
                layerCharge[tier] += charge(tier);
                sumChargePosition[tier] += charge(tier) * stripMm;
            }
        }
        for (int tier = 0; tier < nLayers; ++tier) {
            result.layerPositions[tier] = layerCharge[tier] > kTiny
                ? sumChargePosition[tier] / layerCharge[tier]
                : std::numeric_limits<double>::quiet_NaN();
        }
        result.layerCharge = layerCharge;
        double position = result.position;
        double slope = result.slope;
        if (FitWeightedLine(result.layerPositions, layerCharge, dz, position, slope) &&
            std::isfinite(position) && std::isfinite(slope)) {
            result.position = position;
            result.slope = slope;
            ++result.iterationsUpdated;
        }
    }
    // 旧版在直线更新失败时保留上一条线。无有效更新的事例保留状态供汇总使用。
    result.valid = result.iterationsUpdated > 0;
    return result;
}

bool ReadResponse(const std::string& matrixPath, const int (&fitPoints)[kDirections],
                  double sampleIntervalNs, Eigen::MatrixXd (&matrix)[kDirections],
                  std::vector<double>& z) {
    TFile f(matrixPath.c_str(), "READ");
    auto* tree = f.Get<TTree>("matrix_tree");
    if (!tree || tree->GetEntries() < 2) return false;
    const int tiers = tree->GetEntries();
    std::vector<double>* time = nullptr;
    std::vector<double>* signal[kDirections]{};
    double zMm = 0.;
    if (tree->SetBranchAddress("t", &time) < 0 ||
        tree->SetBranchAddress("sigx_conv", &signal[0]) < 0 ||
        tree->SetBranchAddress("sigy_conv", &signal[1]) < 0 ||
        tree->SetBranchAddress("templateZ", &zMm) < 0) return false;
    for (int d = 0; d < kDirections; ++d) matrix[d].resize(fitPoints[d], tiers);
    for (int tier = 0; tier < tiers; ++tier) {
        if (tree->GetEntry(tier) <= 0 || !time || time->empty() ||
            !std::isfinite(zMm)) return false;
        z.push_back(zMm);
        for (int d = 0; d < kDirections; ++d) {
            if (!signal[d] || signal[d]->size() != time->size() ||
                time->back() < (fitPoints[d] - 1) * sampleIntervalNs) return false;
            for (int k = 0; k < fitPoints[d]; ++k) {
                const double value = AnalysisUtils::InterpolateSignal(*time, *signal[d], k * sampleIntervalNs);
                matrix[d](k, tier) = d == 0 ? value : -value;
            }
            const double norm = matrix[d].col(tier).norm();
            if (!std::isfinite(norm) || !(norm > kTiny)) return false;
            matrix[d].col(tier) /= norm;
        }
    }
    return true;
}

class TrackGuidedMAPNNLS_AIinit : public IScript {
public:
    std::string GetName() const override { return "TrackGuidedMAPNNLS_AIinit"; }

    void LoadConfig(const json& config) override {
        m_options = config;
        m_weights = config.at("lambda").get<std::vector<double>>();
        m_priorWidthMm = config.at("priorWidthMm").get<double>();
        m_iterations = config.at("iterations").get<int>();
        m_maxTracksPerDirection = config.at("maxTracksPerDirection").get<int>();
        if (m_weights.empty() || !(m_priorWidthMm > 0.) || !std::isfinite(m_priorWidthMm) ||
            m_iterations < 1 || m_maxTracksPerDirection < 0 ||
            std::any_of(m_weights.begin(), m_weights.end(), [](double x) { return !std::isfinite(x) || x < 0.; }))
            throw std::invalid_argument("invalid MAP-NNLS conditions");
    }

    void Print() const override {
        std::cout << "  MAP-NNLS: " << m_options.dump() << std::endl;
    }

    bool Execute() override;

private:
    json m_options;
    std::vector<double> m_weights;
    double m_priorWidthMm = 0.;
    int m_iterations = 0;
    int m_maxTracksPerDirection = 0;
};

bool TrackGuidedMAPNNLS_AIinit::Execute() {
    // 沿用公共 deconvCommon 的层位置、定时和参考平面，MAP 可单独指定采样窗口。
    json nnls = DeconvInit::MergeDeconvConfig(GetConfig(), json::object());
    if (nnls.empty()) {
        for (const auto& script : GetConfig().at("scripts")) {
            if (script.value("type", "") == "DeconvAnalysisScript_t0") {
                nnls = script.at("config");
            }
        }
    }
    if (nnls.is_null() || nnls.empty() || !GetParser()) return false;
    DeconvCuts cuts;
    cuts.LoadFromJson(nnls);
    DeconvCuts mapCuts = cuts;
    if (m_options.contains("fit_point"))
        mapCuts.LoadFromJson(json{{"cuts", {{"fit_point", m_options.at("fit_point")}}}});
    const double sampleInterval = nnls.at("electronicsSampleInterval").get<double>();
    if (!(sampleInterval > 0.) || cuts.fit_point[0] <= 0 || cuts.fit_point[1] <= 0) return false;
    if (mapCuts.fit_point[0] <= 0 || mapCuts.fit_point[1] <= 0) {
        std::cerr << "MAP-NNLS 采样点数必须为正整数\n";
        return false;
    }
    const std::filesystem::path directory(GetOutputDir());
    const auto analysisFile = directory / nnls.value(
        "analysisFile", nnls.value("outputFile", std::string("DeconvAnalysis_t0.root")));
    const auto deconvFile = directory / nnls.value(
        "deconvFile", nnls.value("inputFile", std::string("DeConvInfo.root")));
    const auto delayFile = directory / nnls.value(
        "delayMapFile", std::string("DeconvDelay_t0.root"));
    const auto matrixFile = nnls.at("matrixFile").get<std::string>();

    Eigen::MatrixXd response[kDirections];
    std::vector<double> z;
    if (!ReadResponse(matrixFile, mapCuts.fit_point, sampleInterval, response, z)) {
        std::cerr << "MAP-NNLS 无法读取响应矩阵 " << matrixFile << '\n';
        return false;
    }
    const int nTiers = z.size();
    std::vector<double> dz(z);
    for (double& layer : dz) layer -= cuts.z_ref_position;

    TFile savedWaves(deconvFile.c_str(), "READ");
    TFile savedDelay(delayFile.c_str(), "READ");
    TH1D* channelDelay[kDirections]{};
    for (int d = 0; d < kDirections; ++d) {
        const char* direction = d == 0 ? "X" : "Y";
        const auto* waveform = savedWaves.Get<TGraph>(Form("meanWaveform%s", direction));
        channelDelay[d] = savedDelay.Get<TH1D>(Form("delayMap%s", direction));
        if (!waveform || waveform->GetN() != cuts.fit_point[d] ||
            !channelDelay[d] || channelDelay[d]->GetNbinsX() != kStrips) {
            std::cerr << "MAP-NNLS 缺少普通 NNLS 波形或延迟表，或窗口与已保存结果不一致\n";
            return false;
        }
    }

    std::vector<double> eventShift;
    if (nnls.value("useScintillatorT1", false)) {
        DeconvInit::ScintillatorShiftData shiftData;
        const bool loadedFromDelay =
            savedDelay.Get<TTree>("scopeFileTiming") != nullptr &&
            DeconvInit::LoadScintillatorTimeShifts(*GetParser(), savedDelay, shiftData);
        if (!loadedFromDelay &&
            !DeconvInit::LoadScintillatorTimeShifts(*GetParser(), savedWaves, shiftData)) {
            return false;
        }
        eventShift = std::move(shiftData.eventTimeShift);
    }

    TFile savedTracks(analysisFile.c_str(), "READ");
    auto* selected = savedTracks.Get<TTree>("selectedClusters");
    int event = 0, dutID = 0;
    ClusterDeconv* cluster = nullptr;
    ClusterResidual* reference = nullptr;
    if (!selected || selected->SetBranchAddress("event", &event) < 0 ||
        selected->SetBranchAddress("dutID", &dutID) < 0 ||
        selected->SetBranchAddress("cluster", &cluster) < 0 ||
        selected->SetBranchAddress("residual", &reference) < 0) return false;

    std::vector<InputTrack> inputs[kDirections];
    std::unordered_map<int, std::vector<RawData>> raw;
    int cachedEvent = -1;
    for (Long64_t i = 0; i < selected->GetEntries(); ++i) {
        if (selected->GetEntry(i) <= 0 || !cluster || !reference) return false;
        if (!cluster->track.isValid || cluster->isBad) continue;
        const int d = cluster->type;
        if (d < 0 || d >= kDirections || event < 0 || event >= GetParser()->GetTotalEvents() ||
            cluster->z_vec != z) return false;
        if (m_maxTracksPerDirection > 0 &&
            static_cast<int>(inputs[d].size()) == m_maxTracksPerDirection) continue;
        const double shift = eventShift.empty() ? 0. : eventShift[event];
        if (!std::isfinite(shift) || !std::isfinite(reference->trueK) ||
            !std::isfinite(reference->trueB) || !std::isfinite(cluster->chargeposition)) return false;

        InputTrack input;
        input.event = event;
        input.dutID = dutID;
        input.referenceSlope = reference->trueK;
        input.referencePosition = reference->trueB + reference->trueK * cuts.z_ref_position;
        input.baseline = cluster->track;
        if (cachedEvent != event) {
            raw = GetParser()->LoadEvent(event);
            cachedEvent = event;
        }
        const auto detector = raw.find(dutID);
        if (detector != raw.end()) {
            // 旧方案在电荷重心旁取 X ±2、Y ±4 条，按条号顺序求和。
            const int center = std::llround(cluster->chargeposition);
            std::map<int, Eigen::VectorXd> stripWaves;
            for (const auto& strip : detector->second) {
                if (strip.type != d || strip.stripID < 1 || strip.stripID > kStrips ||
                    std::abs(strip.stripID - center) > kHalfWindow[d]) continue;
                const double delay = (channelDelay[d]->GetBinContent(strip.stripID) + shift) / sampleInterval;
                if (!std::isfinite(delay) || delay < 0. || delay + mapCuts.fit_point[d] > strip.adc.size()) continue;
                const auto wave = AnalysisUtils::DelaySignal(strip.adc, delay);
                stripWaves[strip.stripID] =
                    response[d].transpose() * Eigen::Map<const Eigen::VectorXd>(wave.data(), mapCuts.fit_point[d]);
            }
            for (auto& [strip, atWave] : stripWaves)
                input.stripPositionAndAtWave.emplace_back(strip * cuts.pitchwidth[d], std::move(atWave));
        }
        inputs[d].push_back(std::move(input));
        if (m_maxTracksPerDirection > 0 &&
            static_cast<int>(inputs[0].size()) == m_maxTracksPerDirection &&
            static_cast<int>(inputs[1].size()) == m_maxTracksPerDirection) break;
    }
    if (inputs[0].empty() || inputs[1].empty()) return false;

    const auto outputFile = (directory / m_options.value(
        "outputFile", std::string("TrackGuidedMAPNNLS_AIinit.root"))).lexically_normal();
    std::filesystem::create_directories(outputFile.parent_path());
    TFile output(outputFile.c_str(), "CREATE");
    if (output.IsZombie()) return false;
    int direction = 0, outEvent = 0, outDut = 0, updates = 0;
    int covarianceCount = 0;
    double lambda = 0., baselinePosition = 0., baselineSlope = 0.;
    double position = 0., slope = 0., referencePosition = 0., referenceSlope = 0.;
    bool valid = false;
    std::string fit;
    std::vector<double> layerPositions, layerCharge;
    TTree results("reconstruction", "MAP-NNLS per-event results, positions [mm]");
    results.Branch("event", &outEvent);
    results.Branch("dutID", &outDut);
    results.Branch("type", &direction);
    results.Branch("lambda", &lambda);
    results.Branch("fit", &fit);
    results.Branch("isValid", &valid);
    results.Branch("iterationsUpdated", &updates);
    results.Branch("positionMm", &position);
    results.Branch("slope", &slope);
    results.Branch("baselinePositionMm", &baselinePosition);
    results.Branch("baselineSlope", &baselineSlope);
    results.Branch("referencePositionMm", &referencePosition);
    results.Branch("referenceSlope", &referenceSlope);
    results.Branch("layerPositionsMm", &layerPositions);
    results.Branch("layerCharge", &layerCharge);
    results.Branch("covarianceCount", &covarianceCount);

    for (direction = 0; direction < kDirections; ++direction) {
        const auto& sample = inputs[direction];
        const Eigen::MatrixXd gram = response[direction].transpose() * response[direction] +
                                     1e-9 * Eigen::MatrixXd::Identity(nTiers, nTiers);
        for (const double weight : m_weights) {
            lambda = weight;
            std::vector<MapTrack> reconstructed;
            reconstructed.reserve(sample.size());
            for (const auto& input : sample)
                reconstructed.push_back(Reconstruct(input, gram, dz, lambda, m_priorWidthMm,
                                                    lambda == 0. ? 1 : m_iterations));

            // 旧版两套径迹口径：层电荷加权直线，以及前半标定、后半拟合的层位置协方差。
            for (const std::string method : {"wls", "valcov"}) {
                fit = method;
                covarianceCount = 0;
                size_t first = 0;
                Eigen::VectorXd bias = Eigen::VectorXd::Zero(nTiers);
                Eigen::MatrixXd covariance = Eigen::MatrixXd::Zero(nTiers, nTiers);
                if (fit == "valcov") {
                    first = sample.size() / 2;
                    std::vector<Eigen::VectorXd> calibration;
                    for (size_t i = 0; i < first; ++i) {
                        if (!reconstructed[i].valid) continue;
                        Eigen::VectorXd residual(nTiers);
                        for (int t = 0; t < nTiers; ++t)
                            residual(t) = reconstructed[i].layerPositions[t] -
                                (sample[i].referencePosition + sample[i].referenceSlope * dz[t]);
                        if (residual.allFinite() && residual.cwiseAbs().maxCoeff() < 1.) {
                            bias += residual;
                            calibration.push_back(std::move(residual));
                        }
                    }
                    covarianceCount = calibration.size();
                    if (covarianceCount > nTiers + 10) {
                        bias /= covarianceCount;
                        for (const auto& residual : calibration) {
                            const Eigen::VectorXd centered = residual - bias;
                            covariance.noalias() += centered * centered.transpose();
                        }
                        covariance /= covarianceCount - 1.;
                        covariance = (0.5 * (covariance + covariance.transpose())).eval();
                        covariance.diagonal().array() += 1e-6;
                    } else {
                        std::cerr << "MAP-NNLS 缺少完整层协方差样本，方向=" << direction
                                  << " lambda=" << lambda << " count=" << covarianceCount << '\n';
                    }
                }

                for (size_t i = first; i < sample.size(); ++i) {
                    const auto& input = sample[i];
                    const auto& track = reconstructed[i];
                    outEvent = input.event;
                    outDut = input.dutID;
                    referencePosition = input.referencePosition;
                    referenceSlope = input.referenceSlope;
                    baselinePosition = input.baseline.microTPCposition;
                    baselineSlope = input.baseline.k;
                    position = track.position;
                    slope = track.slope;
                    updates = track.iterationsUpdated;
                    layerPositions = track.layerPositions;
                    layerCharge = track.layerCharge;
                    valid = track.valid;
                    if (fit == "valcov") {
                        valid = valid && covarianceCount > nTiers + 10;
                        if (valid) {
                            ClusterResidual points;
                            points.n_tier = nTiers;
                            points.z_vec = z;
                            points.position = layerPositions;
                            const auto refit = AnalysisUtils::FitClusterTrack(points, covariance, bias, cuts.z_ref_position);
                            valid = refit.isValid;
                            position = refit.microTPCposition;
                            slope = refit.k;
                        }
                    }
                    results.Fill();
                }

            }
        }
    }

    const json metadata{{"map", m_options}, {"mapFitPoints", {mapCuts.fit_point[0], mapCuts.fit_point[1]}},
                        {"layerZMm", z}, {"referenceZMm", cuts.z_ref_position},
                        {"ordinaryNNLS", nnls}, {"analysisFile", analysisFile.string()},
                        {"sample", m_maxTracksPerDirection == 0
                            ? "all valid non-bad saved selectedClusters per direction"
                            : "first valid non-bad saved selectedClusters per direction"},
                        {"valcov", "first half calibrates, second half evaluates"}};
    output.cd();
    TNamed("analysisConditions", metadata.dump().c_str()).Write();
    const bool saved = results.Write() > 0;
    results.SetDirectory(nullptr);
    return saved;
}
}  // namespace

REGISTER_SCRIPT("TrackGuidedMAPNNLS_AIinit", TrackGuidedMAPNNLS_AIinit);
