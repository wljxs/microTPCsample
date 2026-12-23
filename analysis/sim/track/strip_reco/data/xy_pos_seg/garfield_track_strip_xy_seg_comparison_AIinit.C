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
#include <iostream>
#include <string>
#include <vector>
#include <TSystem.h>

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
void garfield_track_strip_xy_seg_comparison_AIinit(const std::vector<std::string>& result_files,
                                                   const char* output_file) {
    const int nLayers = 5;
    const int n_methods = static_cast<int>(result_files.size());
    const double z_ref = 2.5;
    if (n_methods != 5) {
        std::cerr << "需要 5 个独立方法结果。\n";
        return;
    }
    const std::vector<std::string> expected_methods = {
        "global_nnls", "seg_truth_layer_nnls", "seg_iter_layer_nnls",
        "seg_truth_subz_nnls", "seg_iter_subz_nnls"};
    struct PositionRow {
        int i_method, i_dir, observable, i_layer, unit, count, valid_count;
        double bias, stddev, rmse, gaus_sigma, gaus_core_sigma, p50, p68, p95, tail_fraction;
        int gaus_status, gaus_core_status;
    };
    struct ChargeRow {
        int i_method, i_dir, i_layer, count;
        double bias, stddev, rmse;
    };
    std::vector<std::string> method_names(n_methods);
    std::string prepared_file;
    std::string layer_template_file;
    std::string subz_template_file;
    Long64_t reference_count = 0;
    double layer_z[nLayers]{};
    std::vector<double> prepared_mid_x, prepared_mid_y, prepared_kx, prepared_ky;
    std::vector<Long64_t> prepared_truth;
    auto fill_stats = [](const std::vector<double>& values, double& mean,
                        double& standard_deviation, double& rms) {
        mean = 0.;
        standard_deviation = 0.;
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
        standard_deviation = n > 1 ? std::sqrt(centered / (n - 1)) : 0.;
        rms = std::sqrt(squared / n);
    };
    auto fit_gaussian = [](const std::vector<double>& values, double low, double high,
                          double mean_init, double sigma_init, const char* name, int& status,
                          double& mean_out, double& sigma_out) {
        status = -1;
        mean_out = sigma_out = 0.;
        if (values.size() < 2 || !(high > low) || !(sigma_init > 0.) ||
            !std::isfinite(sigma_init) || !std::isfinite(mean_init))
            return;
        TH1D h_histogram(name, "", 120, low, high);
        h_histogram.SetDirectory(nullptr);
        for (double value : values)
            h_histogram.Fill(value);
        if (h_histogram.GetMaximum() <= 0.)
            return;
        TF1 f_gaussian(TString::Format("%s_func", name).Data(), "gaus", low, high);
        f_gaussian.SetParameters(h_histogram.GetMaximum(), mean_init, sigma_init);
        TFitResultPtr fit = h_histogram.Fit(&f_gaussian, "Q0RS");
        status = static_cast<int>(fit);
        if (status != 0) {
            status = -2;
            return;
        }
        const double mean = f_gaussian.GetParameter(1), sigma = f_gaussian.GetParameter(2);
        if (!std::isfinite(mean) || !std::isfinite(sigma) || !(sigma > 0.)) {
            status = -2;
            return;
        }
        mean_out = mean;
        sigma_out = sigma;
    };
    // ===== 1. 逐方法核对 solve_status、关键指针、prepared_file 与 count 一致性 =====
    std::vector<int> has_iter(n_methods, 0);
    std::vector<Long64_t> iter_unconverged(n_methods, -1);
    for (int i_method = 0; i_method < n_methods; ++i_method) {
        TFile result(result_files[i_method].c_str(), "READ");
        const auto* status = result.Get<TNamed>("data/solve_status");
        const auto* method_key = result.Get<TNamed>("data/method_name");
        const auto* prepared_key = result.Get<TNamed>("data/prepared_file");
        const auto* template_key = result.Get<TNamed>("data/template_file");
        const auto* iter_param = result.Get<TParameter<Long64_t>>("data/iter_unconverged_count");
        const auto* has_layers_param = result.Get<TParameter<int>>("data/has_layers");
        const auto* has_charge_param = result.Get<TParameter<int>>("data/has_charge");
        const auto* count_param = result.Get<TParameter<Long64_t>>("data/count");
        auto* events = result.Get<TTree>("data/events");
        if (result.IsZombie() || !status || !method_key || !prepared_key || !template_key ||
            !has_layers_param || !has_charge_param || !count_param || !events ||
            std::string(status->GetTitle()) != "success") {
            std::cerr << "无法读取方法结果：" << result_files[i_method] << '\n';
            return;
        }
        const std::string template_name = template_key->GetTitle();
        if (template_name.empty()) {
            std::cerr << "方法结果缺少 template_file：" << result_files[i_method] << '\n';
            return;
        }
        method_names[i_method] = method_key->GetTitle();
        if (method_names[i_method] != expected_methods[i_method]) {
            std::cerr << "方法名称与方法顺序不匹配：" << result_files[i_method] << '\n';
            return;
        }
        if (iter_param) {
            has_iter[i_method] = 1;
            iter_unconverged[i_method] = iter_param->GetVal();
        }
        if (i_method == 0) {
            prepared_file = prepared_key->GetTitle();
            if (prepared_file.empty()) {
                std::cerr << "方法结果缺少 prepared_file：" << result_files[i_method] << '\n';
                return;
            }
            reference_count = count_param->GetVal();
            layer_template_file = template_name;
        } else if (prepared_file != prepared_key->GetTitle()) {
            std::cerr << "方法结果对应的 prepared_file 不一致：" << result_files[i_method] << '\n';
            return;
        } else if (reference_count != count_param->GetVal()) {
            std::cerr << "方法结果对应的 count 不一致：" << result_files[i_method] << '\n';
            return;
        }
        if (i_method >= 1 && i_method <= 2 && template_name != layer_template_file) {
            std::cerr << "layer 模板文件在前 3 个方法中不一致：" << result_files[i_method] << '\n';
            return;
        }
        if (i_method == 3) {
            subz_template_file = template_name;
        } else if (i_method == 4 && template_name != subz_template_file) {
            std::cerr << "subz 模板文件在后 2 个方法中不一致：" << result_files[i_method] << '\n';
            return;
        }
        if (events->GetEntries() != count_param->GetVal()) {
            std::cerr << "方法结果的 count 与 events 条目不一致：" << result_files[i_method] << '\n';
            return;
        }
    }
    // ===== 2. 由 prepared_file 读取真值 z=2.5 处 track_mid、斜率、层电荷与层中心 =====
    {
        TFile prepared(prepared_file.c_str(), "READ");
        const auto* prepare_status = prepared.Get<TNamed>("data/prepare_status");
        auto* prepared_events = prepared.Get<TTree>("data/events");
        const auto* prepared_count_param = prepared.Get<TParameter<Long64_t>>("data/count");
        const auto* center_vec = prepared.Get<TVectorD>("data/tierCenter");
        if (prepared.IsZombie() || !prepare_status || !prepared_events || !prepared_count_param ||
            !center_vec || std::string(prepare_status->GetTitle()) != "success") {
            std::cerr << "无法读取准备事例：" << prepared_file << '\n';
            return;
        }
        const Long64_t prepared_entries = prepared_events->GetEntries();
        if (prepared_count_param->GetVal() != prepared_entries ||
            prepared_entries != reference_count) {
            std::cerr << "准备事例的 count 与 events 条目或方法 count 不一致："
                      << prepared_file << '\n';
            return;
        }
        for (int i_layer = 0; i_layer < nLayers; ++i_layer)
            layer_z[i_layer] = (*center_vec)(i_layer);
        prepared_events->SetBranchStatus("*", 0);
        for (const char* name : {"track_mid_x", "track_mid_y", "kx", "ky",
                                 "tier_avalanche_ne"})
            prepared_events->SetBranchStatus(name, 1);
        double mid_x = 0., mid_y = 0., slope_x = 0., slope_y = 0.;
        Long64_t truth_ne[nLayers]{};
        prepared_events->SetBranchAddress("track_mid_x", &mid_x);
        prepared_events->SetBranchAddress("track_mid_y", &mid_y);
        prepared_events->SetBranchAddress("kx", &slope_x);
        prepared_events->SetBranchAddress("ky", &slope_y);
        prepared_events->SetBranchAddress("tier_avalanche_ne", truth_ne);
        prepared_mid_x.resize(prepared_entries);
        prepared_mid_y.resize(prepared_entries);
        prepared_kx.resize(prepared_entries);
        prepared_ky.resize(prepared_entries);
        prepared_truth.resize(static_cast<size_t>(prepared_entries) * nLayers);
        for (Long64_t entry = 0; entry < prepared_entries; ++entry) {
            if (prepared_events->GetEntry(entry) <= 0) {
                std::cerr << "读取准备事例失败：" << prepared_file << '\n';
                return;
            }
            prepared_mid_x[entry] = mid_x;
            prepared_mid_y[entry] = mid_y;
            prepared_kx[entry] = slope_x;
            prepared_ky[entry] = slope_y;
            for (int i_layer = 0; i_layer < nLayers; ++i_layer)
                prepared_truth[static_cast<size_t>(entry) * nLayers + i_layer] = truth_ne[i_layer];
        }
    }
    // ===== 3. 创建比较输出与汇总表 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建 xy_pos_seg 方法比较输出：" << output_file << '\n';
        return;
    }
    auto* data = output.mkdir("data");
    data->cd();
    TNamed("compare_status", "failed").Write();
    TNamed("prepared_file", prepared_file.c_str()).Write();
    TNamed("layer_template_file", layer_template_file.c_str()).Write();
    TNamed("subz_template_file", subz_template_file.c_str()).Write();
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
           "std=样本标准差(n-1)、rmse=sqrt(mean(res^2))；p50/p68/p95 为 |residual| 分位；"
           "tail_gt200_frac 为 |residual|>200 占比；全范围 gaus_sigma 用 [min,max] 120 桶拟合、"
           "core ±2σ 再拟合，sigma=0 表示未拟合，gaus_status 0 成功/-1 未拟合/-2 失败；"
           "iter_summary 按方法保存 has_iter 与 iter_unconverged_count（无该分支的方法 "
           "has_iter=0、值=-1）；无 fit_summary。charge_summary：layer 0..4 与 -1=Total"
           "（Σ_l charge_layer[l]），residual=reco-truth（e），全事例 count。")
        .Write();
    PositionRow out_pos{};
    TTree position_summary("position_summary", "方法位置汇总；单位见 unit（0=μm，1=mrad）");
    position_summary.Branch("method", &out_pos.i_method, "method/I");
    position_summary.Branch("direction", &out_pos.i_dir, "direction/I");
    position_summary.Branch("observable", &out_pos.observable, "observable/I");
    position_summary.Branch("layer", &out_pos.i_layer, "layer/I");
    position_summary.Branch("unit", &out_pos.unit, "unit/I");
    position_summary.Branch("count", &out_pos.count, "count/I");
    position_summary.Branch("valid_count", &out_pos.valid_count, "valid_count/I");
    position_summary.Branch("bias", &out_pos.bias, "bias/D");
    position_summary.Branch("std", &out_pos.stddev, "std/D");
    position_summary.Branch("rmse", &out_pos.rmse, "rmse/D");
    position_summary.Branch("gaus_sigma", &out_pos.gaus_sigma, "gaus_sigma/D");
    position_summary.Branch("gaus_core_sigma", &out_pos.gaus_core_sigma, "gaus_core_sigma/D");
    position_summary.Branch("p50", &out_pos.p50, "p50/D");
    position_summary.Branch("p68", &out_pos.p68, "p68/D");
    position_summary.Branch("p95", &out_pos.p95, "p95/D");
    position_summary.Branch("tail_gt200_frac", &out_pos.tail_fraction, "tail_gt200_frac/D");
    position_summary.Branch("gaus_status", &out_pos.gaus_status, "gaus_status/I");
    position_summary.Branch("gaus_core_status", &out_pos.gaus_core_status, "gaus_core_status/I");
    ChargeRow out_charge{};
    TTree charge_summary("charge_summary", "方法五层与总电荷汇总；单位 e");
    charge_summary.Branch("method", &out_charge.i_method, "method/I");
    charge_summary.Branch("direction", &out_charge.i_dir, "direction/I");
    charge_summary.Branch("layer", &out_charge.i_layer, "layer/I");
    charge_summary.Branch("count", &out_charge.count, "count/I");
    charge_summary.Branch("bias_e", &out_charge.bias, "bias_e/D");
    charge_summary.Branch("std_e", &out_charge.stddev, "std_e/D");
    charge_summary.Branch("rmse_e", &out_charge.rmse, "rmse_e/D");
    auto add_position_row = [&](int i_method, int i_dir, int observable, int i_layer, int unit,
                              int sample_count, const std::vector<double>& residuals) {
        PositionRow row{};
        row.i_method = i_method;
        row.i_dir = i_dir;
        row.observable = observable;
        row.i_layer = i_layer;
        row.unit = unit;
        row.count = sample_count;
        row.valid_count = static_cast<int>(residuals.size());
        fill_stats(residuals, row.bias, row.stddev, row.rmse);
        row.gaus_status = -1;
        row.gaus_core_status = -1;
        if (!residuals.empty()) {
            std::vector<double> absolute_values = residuals;
            for (double& value : absolute_values)
                value = std::abs(value);
            double probabilities[2] = {0.5, 0.68};
            double quantiles[2] = {0., 0.};
            TMath::Quantiles(absolute_values.size(), 2, absolute_values.data(), quantiles,
                             probabilities, false);
            row.p50 = quantiles[0];
            row.p68 = quantiles[1];
            double prob95 = 0.95;
            double p95 = 0.;
            TMath::Quantiles(absolute_values.size(), 1, absolute_values.data(), &p95, &prob95,
                             false);
            row.p95 = p95;
            int tail_count = 0;
            for (double value : residuals) {
                if (std::abs(value) > 200.)
                    ++tail_count;
            }
            row.tail_fraction = static_cast<double>(tail_count) / residuals.size();
        }
        if (residuals.size() >= 2 && row.stddev > 0.) {
            const auto limits = std::minmax_element(residuals.begin(), residuals.end());
            const double low = *limits.first, high = *limits.second;
            double fit_mean = 0., fit_sigma = 0.;
            const TString full_name =
                TString::Format("pos_m%d_d%d_o%d_l%d", i_method, i_dir, observable, i_layer);
            fit_gaussian(residuals, low, high, row.bias, row.stddev, full_name.Data(),
                        row.gaus_status, fit_mean, fit_sigma);
            if (row.gaus_status == 0) {
                row.gaus_sigma = fit_sigma;
                const double core_low = fit_mean - 2. * fit_sigma;
                const double core_high = fit_mean + 2. * fit_sigma;
                std::vector<double> core;
                for (double value : residuals) {
                    if (value >= core_low && value <= core_high)
                        core.push_back(value);
                }
                if (core.size() >= 2) {
                    double core_mean = 0., core_std = 0., core_rmse = 0.;
                    fill_stats(core, core_mean, core_std, core_rmse);
                    if (core_std > 0.) {
                        const TString core_name = TString::Format("pos_m%d_d%d_o%d_l%d_core",
                                                                 i_method, i_dir,
                                                                 observable, i_layer);
                        double core_fit_mean = 0., core_fit_sigma = 0.;
                        fit_gaussian(core, core_low, core_high, core_mean, core_std, core_name.Data(),
                                    row.gaus_core_status, core_fit_mean, core_fit_sigma);
                        if (row.gaus_core_status == 0)
                            row.gaus_core_sigma = core_fit_sigma;
                    }
                }
            }
        }
        out_pos = row;
        position_summary.Fill();
    };
    // ===== 4. 逐方法计算位置、斜率、电荷统计量并写入汇总树 =====
    for (int i_method = 0; i_method < n_methods; ++i_method) {
        TFile result(result_files[i_method].c_str(), "READ");
        auto* events = result.Get<TTree>("data/events");
        if (!events) {
            std::cerr << "无法读取方法结果：" << result_files[i_method] << '\n';
            return;
        }
        const Long64_t entries = events->GetEntries();
        events->SetBranchStatus("*", 0);
        for (const char* name : {"x_track_mm", "y_track_mm", "x_layer_mm", "y_layer_mm",
                                 "x_charge_layer", "y_charge_layer"})
            events->SetBranchStatus(name, 1);
        double layer_pos[2][nLayers]{}, charge_layer[2][nLayers]{}, track_pos[2]{};
        events->SetBranchAddress("x_track_mm", &track_pos[0]);
        events->SetBranchAddress("y_track_mm", &track_pos[1]);
        events->SetBranchAddress("x_layer_mm", layer_pos[0]);
        events->SetBranchAddress("y_layer_mm", layer_pos[1]);
        events->SetBranchAddress("x_charge_layer", charge_layer[0]);
        events->SetBranchAddress("y_charge_layer", charge_layer[1]);
        std::vector<double> layer_residual[2][nLayers];
        std::vector<double> track_residual[2], fit_residual[2], slope_residual[2];
        std::vector<double> slope_q_residual[2];
        std::vector<double> charge_residual[2][nLayers], charge_total_residual[2];
        Long64_t layer_sample_count[nLayers]{};
        for (Long64_t entry = 0; entry < entries; ++entry) {
            if (events->GetEntry(entry) <= 0) {
                std::cerr << "读取方法事例失败：" << result_files[i_method] << '\n';
                return;
            }
            const double truth_mid_x = prepared_mid_x[entry];
            const double truth_mid_y = prepared_mid_y[entry];
            const double kx_true = prepared_kx[entry];
            const double ky_true = prepared_ky[entry];
            const Long64_t* truth = &prepared_truth[static_cast<size_t>(entry) * nLayers];
            double truth_total = 0.;
            for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                if (truth[i_layer] > 0)
                    ++layer_sample_count[i_layer];
                truth_total += static_cast<double>(truth[i_layer]);
            }
            for (int i_dir = 0; i_dir < 2; ++i_dir) {
                const double truth_mid = i_dir == 0 ? truth_mid_x : truth_mid_y;
                const double kTrue = i_dir == 0 ? kx_true : ky_true;
                const double truth_intercept = truth_mid - kTrue * z_ref;
                const double* layers = layer_pos[i_dir];
                const double* charges = charge_layer[i_dir];
                for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                    if (truth[i_layer] <= 0)
                        continue;
                    const double value = layers[i_layer];
                    if (!std::isfinite(value))
                        continue;
                    const double truth_layer = kTrue * layer_z[i_layer] + truth_intercept;
                    layer_residual[i_dir][i_layer].push_back((value - truth_layer) * 1000.);
                }
                int valid_layer_count = 0;
                double sum_z = 0., sum_u = 0., sum_zz = 0., sum_zu = 0.;
                double sum_w = 0., sum_wz = 0., sum_wu = 0., sum_wzz = 0., sum_wzu = 0.;
                int valid_weighted_count = 0;
                for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                    const double u = layers[i_layer];
                    if (!std::isfinite(u))
                        continue;
                    const double z = layer_z[i_layer];
                    ++valid_layer_count;
                    sum_z += z;
                    sum_u += u;
                    sum_zz += z * z;
                    sum_zu += z * u;
                    const double weight = charges[i_layer];
                    if (!(weight > 0.))
                        continue;
                    ++valid_weighted_count;
                    sum_w += weight;
                    sum_wz += weight * z;
                    sum_wu += weight * u;
                    sum_wzz += weight * z * z;
                    sum_wzu += weight * z * u;
                }
                const double szz = valid_layer_count * sum_zz - sum_z * sum_z;
                if (valid_layer_count >= 2 && szz > 0.) {
                    const double slope = (valid_layer_count * sum_zu - sum_z * sum_u) / szz;
                    const double intercept = (sum_u - slope * sum_z) / valid_layer_count;
                    const double fit_value = slope * z_ref + intercept;
                    fit_residual[i_dir].push_back((fit_value - truth_mid) * 1000.);
                    slope_residual[i_dir].push_back((slope - kTrue) * 1000.);
                }
                const double weighted_det = sum_w * sum_wzz - sum_wz * sum_wz;
                if (valid_weighted_count >= 2 && weighted_det > 1e-12) {
                    const double slope_q = (sum_w * sum_wzu - sum_wz * sum_wu) / weighted_det;
                    slope_q_residual[i_dir].push_back((slope_q - kTrue) * 1000.);
                }
                const double track_value = track_pos[i_dir];
                if (std::isfinite(track_value))
                    track_residual[i_dir].push_back((track_value - truth_mid) * 1000.);
                double charge_total = 0.;
                for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                    charge_total += charges[i_layer];
                    charge_residual[i_dir][i_layer].push_back(charges[i_layer] -
                                                               static_cast<double>(truth[i_layer]));
                }
                charge_total_residual[i_dir].push_back(charge_total - truth_total);
            }
        }
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                add_position_row(i_method, i_dir, 0, i_layer, 0,
                               static_cast<int>(layer_sample_count[i_layer]),
                               layer_residual[i_dir][i_layer]);
            }
            add_position_row(i_method, i_dir, 1, -1, 0, static_cast<int>(entries),
                           track_residual[i_dir]);
            add_position_row(i_method, i_dir, 2, -1, 0, static_cast<int>(entries),
                           fit_residual[i_dir]);
            add_position_row(i_method, i_dir, 3, -1, 1, static_cast<int>(entries),
                           slope_residual[i_dir]);
            add_position_row(i_method, i_dir, 4, -1, 1, static_cast<int>(entries),
                           slope_q_residual[i_dir]);
            for (int i_layer = 0; i_layer < nLayers; ++i_layer) {
                ChargeRow row{};
                row.i_method = i_method;
                row.i_dir = i_dir;
                row.i_layer = i_layer;
                row.count = static_cast<int>(entries);
                fill_stats(charge_residual[i_dir][i_layer], row.bias, row.stddev, row.rmse);
                out_charge = row;
                charge_summary.Fill();
            }
            ChargeRow total_row{};
            total_row.i_method = i_method;
            total_row.i_dir = i_dir;
            total_row.i_layer = -1;
            total_row.count = static_cast<int>(entries);
            fill_stats(charge_total_residual[i_dir], total_row.bias, total_row.stddev,
                      total_row.rmse);
            out_charge = total_row;
            charge_summary.Fill();
        }
    }
    data->cd();
    position_summary.Write();
    data->cd();
    charge_summary.Write();
    data->cd();
    TTree iter_summary("iter_summary", "按方法保存盲迭代未收敛事例数");
    int out_iter_method = 0, out_iter_has = 0;
    Long64_t out_iter_unconverged = -1, out_iter_count = 0;
    iter_summary.Branch("method", &out_iter_method, "method/I");
    iter_summary.Branch("has_iter", &out_iter_has, "has_iter/I");
    iter_summary.Branch("unconverged_count", &out_iter_unconverged, "unconverged_count/L");
    iter_summary.Branch("count", &out_iter_count, "count/L");
    for (int i_method = 0; i_method < n_methods; ++i_method) {
        out_iter_method = i_method;
        out_iter_has = has_iter[i_method];
        out_iter_unconverged = iter_unconverged[i_method];
        out_iter_count = reference_count;
        iter_summary.Fill();
    }
    data->cd();
    iter_summary.Write();
    data->cd();
    for (int i_method = 0; i_method < n_methods; ++i_method)
        TNamed(TString::Format("method_%d", i_method).Data(), method_names[i_method].c_str()).Write();
    TParameter<int>("method_count", n_methods).Write();
    TParameter<Long64_t>("count", reference_count).Write();
    TParameter<double>("z_ref_mm", z_ref).Write();
    if (output.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存 xy_pos_seg 方法比较输出：" << output_file << '\n';
        return;
    }
    data->cd();
    TNamed("compare_status", "success").Write("", TObject::kOverwrite);
}
