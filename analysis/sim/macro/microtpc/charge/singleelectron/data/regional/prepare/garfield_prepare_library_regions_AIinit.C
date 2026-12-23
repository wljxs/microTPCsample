#include "garfield_region_samples_AIinit.h"

#include <algorithm>

// prepared_directory 为 10×10 雪崩库的 pooled 目录，library_file 为生成该样本的库文件。
// 库的 source_file 指向原波形文件。各 region_x_y 的 source_entry 指向其中 tree_after_conv 的条目。
// 原波形的 event 从 0 起编号，可用作数组下标。正 ne 前处理事例均有库格。输出目录尚不存在。
void garfield_prepare_library_regions_AIinit(const char* prepared_directory, const char* library_file,
                                             const char* output_directory) {
    TFile library(library_file, "READ");
    if (library.IsZombie()) {
        std::cerr << "无法打开雪崩库：" << library_file << '\n';
        return;
    }
    const auto* source_path = library.Get<TNamed>("source_file");
    TFile source(source_path->GetTitle(), "READ");
    if (source.IsZombie()) {
        std::cerr << "无法打开源波形文件：" << source_path->GetTitle() << '\n';
        return;
    }

    // 先用源波形条目找到事例号，再用库格把事例号映射到输出格。
    auto* events = source.Get<TTree>("tree_after_conv");
    int event_id = 0;
    events->SetBranchStatus("*", 0);
    events->SetBranchStatus("event", 1);
    events->SetBranchAddress("event", &event_id);
    std::vector<int> vec_event_id_by_source_entry(events->GetEntries());
    int max_event_id = 0;
    for (Long64_t i_evt = 0; i_evt < events->GetEntries(); ++i_evt) {
        if (events->GetEntry(i_evt) <= 0) {
            std::cerr << "无法读取源波形条目：" << i_evt << '\n';
            return;
        }
        vec_event_id_by_source_entry[i_evt] = event_id;
        max_event_id = std::max(max_event_id, event_id);
    }

    constexpr int kCellsX = 10;
    constexpr int kCellsY = 10;
    std::vector<TString> vec_cell_paths;
    std::vector<std::size_t> vec_cell_index_by_event(static_cast<std::size_t>(max_event_id) + 1);
    Long64_t source_entry = 0;
    for (int i_y = 0; i_y < kCellsY; ++i_y) {
        for (int i_x = 0; i_x < kCellsX; ++i_x) {
            const std::size_t cell_index = vec_cell_paths.size();
            vec_cell_paths.emplace_back(Form("y%d/x%d", i_y, i_x));
            auto* region = library.Get<TTree>(Form("region_%d_%d", i_x, i_y));
            region->SetBranchStatus("*", 0);
            region->SetBranchStatus("source_entry", 1);
            region->SetBranchAddress("source_entry", &source_entry);
            for (Long64_t i_evt = 0; i_evt < region->GetEntries(); ++i_evt) {
                if (region->GetEntry(i_evt) <= 0) {
                    std::cerr << "无法读取库格条目：" << vec_cell_paths.back() << '\n';
                    return;
                }
                vec_cell_index_by_event[vec_event_id_by_source_entry[source_entry]] = cell_index;
            }
            region->ResetBranchAddresses();
        }
    }
    events->ResetBranchAddresses();
    source.Close();
    library.Close();
    write_region_samples(prepared_directory, vec_cell_paths, vec_cell_index_by_event, output_directory);
}
