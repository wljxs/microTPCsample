#include "garfield_region_samples_AIinit.h"

#include <cstdio>
#include <sstream>

// prepared_directory 为 x050_070_tier0_grid 的 pooled 目录。
// training.root 的 grid_sources 依合并顺序每行保存一个 zN/xN_yN.root 路径。
// 原合并事例号为 5000×格顺序号加格内事例号，从 0 开始。输出目录尚不存在。
void garfield_prepare_sampled_regions_AIinit(const char* prepared_directory, const char* output_directory) {
    TFile training(TString::Format("%s/training.root", prepared_directory), "READ");
    if (training.IsZombie()) {
        std::cerr << "无法打开训练文件：" << prepared_directory << '\n';
        return;
    }

    // 按原合并顺序，把每格的事例编号区间指向同一个输出格。
    const auto* grid_sources = training.Get<TNamed>("grid_sources");
    std::istringstream sources(grid_sources->GetTitle());
    std::vector<TString> vec_cell_paths;
    std::vector<std::size_t> vec_cell_index_by_event;
    constexpr int kEventsPerCell = 5000;
    std::string source_path;
    while (std::getline(sources, source_path)) {
        const TString plane = gSystem->BaseName(gSystem->DirName(source_path.c_str()));
        const char* file = gSystem->BaseName(source_path.c_str());
        int z = 0, x = 0, y = 0;
        if (std::sscanf(plane.Data(), "z%d", &z) != 1 || std::sscanf(file, "x%d_y%d.root", &x, &y) != 2) {
            std::cerr << "无法读取发射格路径：" << source_path << '\n';
            return;
        }
        const std::size_t cell_index = vec_cell_paths.size();
        vec_cell_paths.emplace_back(Form("z%d/y%d/x%d", z, y, x));
        vec_cell_index_by_event.insert(vec_cell_index_by_event.end(), kEventsPerCell, cell_index);
    }
    training.Close();
    write_region_samples(prepared_directory, vec_cell_paths, vec_cell_index_by_event, output_directory);
}
