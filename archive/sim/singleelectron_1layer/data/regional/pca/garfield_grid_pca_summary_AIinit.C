#include "../RegionFileSearch_AIinit.h"

#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <iostream>
#include <string>
#include <vector>

// 读取 regions/<格号>/total/pca/<method>/variance.root 的 data/X_center/variance_summary。
// method 为 covariance 或 correlation。每格用本格训练基底，输入由剩余方差宏生成。
// 只汇总验证行。K=0 的 waveform_rmse 是 25–675 ns 的扣除前波形 RMSE。
void garfield_grid_pca_summary_AIinit(const char* regions_directory, const char* output_file,
                                     const char* method = "covariance") {
    // ===== 1. 找出已有 PCA 方差结果的格子 =====
    const TString variance_suffix = TString::Format("/total/pca/%s/variance.root", method);
    std::vector<TString> vec_variance_directories;
    RegionFiles::find_directories(regions_directory, "variance.root", vec_variance_directories);
    std::vector<std::string> vec_cells;
    for (const auto& variance_directory : vec_variance_directories) {
        const TString path = TString::Format("%s/variance.root", variance_directory.Data());
        if (!path.EndsWith(variance_suffix))
            continue;
        TString cell = path;
        cell.Remove(cell.Length() - variance_suffix.Length(), variance_suffix.Length());
        vec_cells.push_back(RegionFiles::relative_path(regions_directory, cell).Data());
    }
    if (vec_cells.empty()) {
        std::cerr << "没有找到分格 PCA 方差结果：" << regions_directory << "，" << method << '\n';
        return;
    }
    std::sort(vec_cells.begin(), vec_cells.end());

    // ===== 2. 逐格收集已保存的各阶验证方差统计 =====
    std::string cell;
    int sample_kind = 0, removed_components = 0; // sample_kind 为 0 是训练，1 是验证。
    Long64_t count = 0;
    double total_variance = 0., remaining_fraction = 0., waveform_rmse = 0.;
    TTree t_summary("summary", "各格验证波形扣除前 K 个本格训练主成分后的统计");
    t_summary.SetDirectory(nullptr);
    t_summary.Branch("cell", &cell);
    t_summary.Branch("removed_components", &removed_components);
    t_summary.Branch("count", &count);
    t_summary.Branch("total_variance", &total_variance);
    t_summary.Branch("remaining_variance_fraction", &remaining_fraction);
    t_summary.Branch("waveform_rmse", &waveform_rmse);
    for (const auto& cell_path : vec_cells) {
        cell = cell_path;
        const TString input_file = TString::Format("%s/%s/total/pca/%s/variance.root",
                                                  regions_directory, cell.c_str(), method);
        TFile input(input_file, "READ");
        auto* variance_tree = input.Get<TTree>("data/X_center/variance_summary");
        if (!variance_tree) {
            std::cerr << "无法读取验证方差统计：" << input_file.Data() << '\n';
            return;
        }
        variance_tree->SetBranchAddress("sample_kind", &sample_kind);
        variance_tree->SetBranchAddress("removed_components", &removed_components);
        variance_tree->SetBranchAddress("count", &count);
        variance_tree->SetBranchAddress("total_variance", &total_variance);
        variance_tree->SetBranchAddress("remaining_variance_fraction", &remaining_fraction);
        variance_tree->SetBranchAddress("waveform_rmse", &waveform_rmse);
        for (Long64_t i_evt = 0; i_evt < variance_tree->GetEntries(); ++i_evt) {
            if (variance_tree->GetEntry(i_evt) <= 0) {
                std::cerr << "无法读取方差统计，格 " << cell << "，条目 " << i_evt << '\n';
                return;
            }
            if (sample_kind == 1 && t_summary.Fill() < 0) {
                std::cerr << "无法写入方差统计，格 " << cell << "，K=" << removed_components << '\n';
                return;
            }
        }
    }

    // ===== 3. 保存分格数值表 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile output(output_file, "CREATE");
    if (output.IsZombie()) {
        std::cerr << "无法创建分格 PCA 汇总：" << output_file << '\n';
        return;
    }
    output.mkdir("data")->cd();
    TNamed("regions_directory", regions_directory).Write();
    TNamed("pca_method", method).Write();
    TNamed("definition", "逐格汇总 X_center 25–675 ns 的独立验证统计。K=0 是扣除前，"
                         "总方差为残差协方差的迹，单位为模拟幅度的平方。"
                         "剩余比例以本格 K=0 的总方差为基准，RMSE 使用原波形单位。").Write();
    if (t_summary.Write() <= 0 || output.TestBit(TFile::kWriteError))
        std::cerr << "无法写入分格 PCA 汇总：" << output_file << '\n';
}
