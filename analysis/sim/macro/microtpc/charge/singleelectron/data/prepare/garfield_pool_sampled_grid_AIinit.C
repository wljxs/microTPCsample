#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>

#include <iostream>
#include <string>

// 输入 x050_070_tier0_grid 的 regions 目录。按 z、x、y 顺序读取 zN/xN_yN.root。
// 各格有 5000 次生成尝试，使用同一抽样库。tree 和 tree2 按事例对齐，event 为格内编号。
// 合并只保留后续前处理需要的编号、ne、库条目及漂移时间。maxCells 取 1–100。
// 输出路径的父目录已存在。
void garfield_pool_sampled_grid_AIinit(const char* regions_directory, const char* output_file, int max_cells = 100) {
    // ===== 1. 建立合并树 =====
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建合并输入文件：" << output_file << '\n';
        return;
    }
    int event = 0, ne = 0;
    Long64_t source_entry = -1;
    double arrival = 0.; // 漂移时间，ns。
    TTree t_events("tree", "合并抽样事例");
    t_events.Branch("event", &event);
    t_events.Branch("ne", &ne);
    t_events.Branch("source_entry", &source_entry);
    TTree t_endpoints("tree2", "与 tree 同序的漂移时间");
    t_endpoints.Branch("event", &event);
    t_endpoints.Branch("te1", &arrival);

    // ===== 2. 按原顺序合并成功事例 =====
    constexpr int kAttemptsPerCell = 5000;
    std::string library_file;
    std::string grid_sources;
    int i_cell = 0;
    for (int i_z = 0; i_z < 4 && i_cell < max_cells; ++i_z) {
        for (int i_x = 0; i_x < 5 && i_cell < max_cells; ++i_x) {
            for (int i_y = 0; i_y < 5 && i_cell < max_cells; ++i_y, ++i_cell) {
                const TString path = TString::Format("%s/z%d/x%d_y%d.root", regions_directory, i_z, i_x, i_y);
                TFile file_in(path, "READ");
                auto* t_in_events = file_in.Get<TTree>("tree");
                auto* t_in_endpoints = file_in.Get<TTree>("tree2");
                const auto* named_library = file_in.Get<TNamed>("library_file");
                const auto* p_attempts = file_in.Get<TParameter<Long64_t>>("generated_events");
                if (file_in.IsZombie() || !t_in_events || !t_in_endpoints || !named_library || !p_attempts ||
                    t_in_events->GetEntries() != t_in_endpoints->GetEntries() ||
                    p_attempts->GetVal() != kAttemptsPerCell || (i_cell > 0 && library_file != named_library->GetTitle())) {
                    std::cerr << "无法读取同库的发射格事例：" << path << '\n';
                    return;
                }
                library_file = named_library->GetTitle();
                if (i_cell > 0)
                    grid_sources += '\n';
                grid_sources += path.Data();

                int cell_event = 0, endpoint_event = 0;
                t_in_events->SetBranchStatus("*", 0);
                for (const char* branch : {"event", "ne", "source_entry"})
                    t_in_events->SetBranchStatus(branch, 1);
                t_in_events->SetBranchAddress("event", &cell_event);
                t_in_events->SetBranchAddress("ne", &ne);
                t_in_events->SetBranchAddress("source_entry", &source_entry);
                t_in_endpoints->SetBranchStatus("*", 0);
                t_in_endpoints->SetBranchStatus("event", 1);
                t_in_endpoints->SetBranchStatus("te1", 1);
                t_in_endpoints->SetBranchAddress("event", &endpoint_event);
                t_in_endpoints->SetBranchAddress("te1", &arrival);
                for (Long64_t i_entry = 0; i_entry < t_in_events->GetEntries(); ++i_entry) {
                    if (t_in_events->GetEntry(i_entry) <= 0 || t_in_endpoints->GetEntry(i_entry) <= 0 ||
                        cell_event != endpoint_event || cell_event < 0 || cell_event >= kAttemptsPerCell) {
                        std::cerr << "发射格的波形和漂移时间无法对齐：" << path << "，条目 " << i_entry << '\n';
                        return;
                    }
                    event = kAttemptsPerCell * i_cell + cell_event;
                    if (t_events.Fill() < 0 || t_endpoints.Fill() < 0) {
                        std::cerr << "合并事例写入失败：" << event << '\n';
                        return;
                    }
                }
                t_in_events->ResetBranchAddresses();
                t_in_endpoints->ResetBranchAddresses();
            }
        }
    }

    // ===== 3. 保存来源和格顺序 =====
    file_out.cd();
    t_events.Write();
    t_endpoints.Write();
    TNamed("signalCoordinates", "physical_strip").Write();
    TNamed("library_file", library_file.c_str()).Write();
    TNamed("grid_sources", grid_sources.c_str()).Write();
    TNamed("raw_input_directory", regions_directory).Write();
    TNamed("grid_pooling_definition", "按 z、x、y 合并，事例号为 5000×格顺序号加格内事例号。").Write();
    TParameter<Long64_t>("generated_events", Long64_t(kAttemptsPerCell) * i_cell).Write();
    TParameter<Long64_t>("sampled_events", t_events.GetEntries()).Write();
    t_events.SetDirectory(nullptr);
    t_endpoints.SetDirectory(nullptr);
    file_out.Close();
    if (file_out.TestBit(TFile::kWriteError))
        std::cerr << "合并输入写入失败：" << output_file << '\n';
}
