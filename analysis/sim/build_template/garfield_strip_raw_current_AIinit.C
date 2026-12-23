// 从模板分片中的六路已漂移电流建表。两轴均按物理 [ix][iy]，保留输入极性。
#include <TFile.h>
#include <TMemFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TString.h>
#include <TTree.h>
#include <TVectorD.h>
#include <nlohmann/json.hpp>
#include <openssl/sha.h>
#include <array>
#include <cmath>
#include <cstdlib>
#include <sys/stat.h>
#include <fstream>
#include <iostream>
#include <limits.h>
#include <set>
#include "../../common/TemplateLayerEdges_AIinit.C"
#include <stdexcept>
#include <vector>
#ifdef __CLING__
R__LOAD_LIBRARY(libcrypto)
#pragma cling optimize(2)
#endif

namespace {

struct TemplateShard {
    std::string path;
    int runid = 0;
    unsigned seed = 0;
    uintmax_t n_bytes = 0;
};

void check_input(bool ok, const std::string& where) {
    if (!ok)
        throw std::runtime_error(where);
}

template <class T> T* read_object(TFile& file, const char* name) {
    auto obj = file.Get<T>(name);
    check_input(obj, std::string(file.GetName()) + " " + name);
    return obj;
}

template <class T> void bind_branch(TTree* tree, const char* name, T* address) {
    tree->SetBranchStatus(name, 1);
    check_input(tree->SetBranchAddress(name, address) >= 0, std::string(tree->GetName()) + "." + name);
}

// 与原调用点一致：返回满足 edges[index] <= value 的最大格号，边界归右格。
int right_edge_index(const double* edges, int n_edges, double value) {
    int index = -1;
    for (int i_edge = 0; i_edge < n_edges; ++i_edge) {
        if (edges[i_edge] <= value)
            index = i_edge;
        else
            break;
    }
    return index;
}

struct CurrentCell {
    double count = 0, sum_f = 0, sum_f_ne = 0, shared_count = 0, sum_ne = 0;
    double vec_current[1400] = {};
};

void accumulate_shard(const TemplateShard& shard, const double* z_edges,
                      const double* pos_edges, std::vector<CurrentCell>& vec_fine_cells,
                      std::set<std::array<unsigned char, 32>>& set_seen_digests) {
    const auto& path = shard.path;
    std::cout << path << std::endl;
    // 顺序读入整片，避免按 basket 跨文件系统随机访问。
    std::vector<char> vec_data(shard.n_bytes);
    std::ifstream file_in(path, std::ios::binary);
    check_input(bool(file_in.read(vec_data.data(), vec_data.size())), "read shard");
    TMemFile mem_file(path.c_str(), TMemFile::ZeroCopyView_t(vec_data.data(), vec_data.size()));
    check_input(!mem_file.IsZombie() && !mem_file.TestBit(TFile::kRecovered), path);
    auto t_meta = read_object<TTree>(mem_file, "simulation_metadata");
    unsigned seed, n_events;
    int runid;
    Long64_t n_saved;
    t_meta->SetBranchStatus("*", 0);
    bind_branch(t_meta, "seed", &seed);
    bind_branch(t_meta, "runid", &runid);
    bind_branch(t_meta, "nEvents", &n_events);
    bind_branch(t_meta, "sampledElectrons", &n_saved);
    check_input(t_meta->GetEntries() == 1 && t_meta->GetEntry(0) > 0 && seed == shard.seed &&
                    runid == shard.runid && n_events == 10000 && n_saved > 0 && n_saved <= n_events,
                "Inconsistent shard metadata: " + path);
    t_meta->ResetBranchAddresses();
    const double z_lo = read_object<TParameter<double>>(mem_file, "z0_lower_mm")->GetVal();
    const double z_hi = read_object<TParameter<double>>(mem_file, "z0_upper_mm")->GetVal();
    double z_edges_mm[6];
    for (int i_edge = 0; i_edge <= 5; ++i_edge) {
        z_edges_mm[i_edge] = i_edge == 5 ? z_hi : z_lo + i_edge * ((z_hi - z_lo) / 5.);
        check_input(std::abs(z_edges_mm[i_edge] - z_edges[i_edge]) <= 1e-14, "z edges");
    }
    auto t_wave = read_object<TTree>(mem_file, "tree");
    auto t_end = read_object<TTree>(mem_file, "tree2");
    auto t_init = read_object<TTree>(mem_file, "tree3");
    auto t_attempts = read_object<TTree>(mem_file, "attempts");
    for (auto t_tree : {t_wave, t_end, t_init, t_attempts}) {
        t_tree->SetBranchStatus("*", 0);
        check_input(t_tree->GetEntries() == (t_tree == t_attempts ? 10000 : n_saved), t_tree->GetName());
    }
    int event, ne, phase, strip[2], init_event, end_event, attempt_event, sample_status;
    double init_pos[3], end_point[2], query_pos[2];
    std::vector<double> vec_times;
    auto time_ptr = &vec_times;
    std::vector<float> vec_signals[2][3];
    std::vector<float>* branch_ptrs[2][3];
    bind_branch(t_wave, "event", &event);
    bind_branch(t_wave, "ne", &ne);
    bind_branch(t_wave, "phase", &phase);
    bind_branch(t_wave, "t", &time_ptr);
    bind_branch(t_init, "event", &init_event);
    bind_branch(t_init, "z0", &init_pos[2]);
    bind_branch(t_end, "event", &end_event);
    bind_branch(t_attempts, "event", &attempt_event);
    bind_branch(t_attempts, "sample_status", &sample_status);
    for (int i_axis = 0; i_axis < 2; ++i_axis) {
        const char axis = "xy"[i_axis];
        bind_branch(t_wave, Form("%c_strip", axis), &strip[i_axis]);
        bind_branch(t_init, Form("%c0", axis), &init_pos[i_axis]);
        bind_branch(t_end, Form("%ce1", axis), &end_point[i_axis]);
        bind_branch(t_attempts, Form("query_%c_mm", axis), &query_pos[i_axis]);
        for (int i_local = 0; i_local < 3; ++i_local) {
            branch_ptrs[i_axis][i_local] = &vec_signals[i_axis][i_local];
            bind_branch(t_wave, Form("sig%c%d", axis, i_local + 1),
                        &branch_ptrs[i_axis][i_local]);
        }
    }
    std::vector<double> vec_positions;
    std::set<int> set_events;
    int row = 0;
    for (int i_attempt = 0; i_attempt < 10000; ++i_attempt) {
        check_input(t_attempts->GetEntry(i_attempt) > 0 &&
                        attempt_event == runid * 10000 + i_attempt, "attempts");
        if (sample_status != 5)
            continue;
        check_input(t_wave->GetEntry(row) > 0 && t_end->GetEntry(row) > 0 && t_init->GetEntry(row) > 0,
                    "entry " + std::to_string(row));
        ++row;
        check_input(event == init_event && event == end_event && event == attempt_event &&
                        set_events.insert(event).second && ne >= 0,
                    "event " + std::to_string(event));
        vec_positions.insert(vec_positions.end(), init_pos, init_pos + 3);
        check_input(vec_times.size() == 1400, "time length");
        for (int i_t = 0; i_t < 1400; ++i_t)
            check_input(vec_times[i_t] == .5 * i_t, "time axis");
        const int i_subz = right_edge_index(z_edges_mm, 6, init_pos[2]);
        check_input(i_subz >= 0 && i_subz < 5 &&
                        phase == (static_cast<int>(std::floor(end_point[0] / .1)) % 4 + 4) % 4,
                    "z or phase at event " + std::to_string(event));

        // 按相位去掉 X 不存在的局部通道。条心先用整数 μm 表示，再转为 mm。
        int bin_idx[2][3], n_valid[2] = {};
        double frac[2][3];
        for (int i_axis = 0; i_axis < 2; ++i_axis) {
            for (int i_local = 0; i_local < 3; ++i_local) {
                check_input(vec_signals[i_axis][i_local].size() == 1400, "signal length");
                bin_idx[i_axis][i_local] = -1;
                if (!i_axis && ((phase == 0 && i_local == 2) || (phase == 3 && i_local == 0)))
                    continue;
                const int strip_physical = strip[i_axis] + i_local - 1;
                const double strip_center = (400 * strip_physical + 200) / 1000.;
                const double local =
                    !i_axis && (phase == 0 || phase == 3) ? (i_local + (phase == 0)) * .4 : (2 * i_local + 1) / 5.;
                check_input(std::abs((end_point[i_axis] - query_pos[i_axis]) + local -
                                     (strip_physical + .5) * .4) <= 1e-14,
                            "strip at event " + std::to_string(event));
                const double delta = init_pos[i_axis] - strip_center;
                check_input(std::isfinite(delta), "position");
                if (std::abs(delta) >= .4)
                    continue;
                bin_idx[i_axis][i_local] = right_edge_index(pos_edges, 41, delta);
                frac[i_axis][i_local] = 1. - std::abs(delta) / .4;
                ++n_valid[i_axis];
            }
        }
        for (int ix_local = 0; ix_local < 3; ++ix_local) {
            if (bin_idx[0][ix_local] < 0)
                continue;
            for (int iy_local = 0; iy_local < 3; ++iy_local) {
                if (bin_idx[1][iy_local] < 0)
                    continue;
                for (int i_axis = 0; i_axis < 2; ++i_axis) {
                    const int i_local = i_axis ? iy_local : ix_local;
                    auto& cell = vec_fine_cells[((i_axis * 5 + i_subz) * 40 + bin_idx[0][ix_local]) * 40 +
                                                 bin_idx[1][iy_local]];
                    ++cell.count;
                    cell.sum_f += frac[i_axis][i_local];
                    cell.sum_f_ne += frac[i_axis][i_local] * ne;
                    cell.shared_count += n_valid[1 - i_axis] > 1;
                    cell.sum_ne += ne;
                    const float* raw_signal = vec_signals[i_axis][i_local].data();
                    for (int i_t = 0; i_t < 1400; ++i_t)
                        cell.vec_current[i_t] += raw_signal[i_t];
                }
            }
        }
    }
    check_input(row == n_saved, "valid entries");
    std::array<unsigned char, 32> digest;
    SHA256(reinterpret_cast<const unsigned char*>(vec_positions.data()),
           vec_positions.size() * sizeof(double), digest.data());
    check_input(set_seen_digests.insert(digest).second, "duplicate XYZ shard");
    for (auto t_tree : {t_wave, t_end, t_init, t_attempts})
        t_tree->ResetBranchAddresses();
}
} // namespace

// 每层原 5 片加补 15 片。X、Y 共同确定空间格，各轴按自己的三角权重归一化。
// 输出为原极性电流，0.5 ns 一点，共 1400 点。核验部分层时必须指定新的输出文件。
void garfield_strip_raw_current_AIinit(
    int width_um = 40, const char* output_path = "", int n_layers = 5,
    const char* original_dir = "", const char* supplement_dir = "",
    bool is_original_only = false) {
    // ===== 1. 逐层核对必需分片和配置 =====
    check_input(width_um == 20 || width_um == 40 || width_um == 80 || width_um == 800, "grid width");
    check_input(n_layers >= 1 && n_layers <= 5, "layers");
    TString repo_path(__FILE__);
    char resolved_path[PATH_MAX];
    if (realpath(__FILE__, resolved_path))
        repo_path = resolved_path;
    else if (!repo_path.BeginsWith("/"))
        repo_path = TString::Format("%s/%s", gSystem->WorkingDirectory(), repo_path.Data());
    for (int i = 0; i < 4; ++i)
        repo_path = gSystem->DirName(repo_path.Data());
    const TString dir_roots[2] = {
        *original_dir ? TString(original_dir) : TString::Format("%s/data/sim/raw_adc_full_AIinit", repo_path.Data()),
        *supplement_dir ? TString(supplement_dir) : TString::Format("%s/data/sim/raw_adc_supplement_AIinit", repo_path.Data())};
    TemplateShard mat_shards[5][20];
    std::set<unsigned> set_seeds;
    for (int i_layer = 0; i_layer < n_layers; ++i_layer) {
        for (int i_part = 0; i_part < (is_original_only ? 5 : 20); ++i_part) {
            const int part_group = i_part >= 5, runid = i_part - 5 * part_group;
            const TString path =
                TString::Format("%s/tier%d/part%02d/tier%d.root", dir_roots[part_group].Data(),
                                i_layer, runid, i_layer);
            FileStat_t input_stat;
            check_input(gSystem->GetPathInfo(path.Data(), input_stat) == 0 && S_ISREG(input_stat.fMode) &&
                            input_stat.fSize > 0,
                        path.Data());
            const TString cfg_path = TString::Format("%s/config.json", gSystem->DirName(path.Data()));
            std::ifstream stream_cfg(cfg_path.Data());
            check_input(stream_cfg.good(), cfg_path.Data());
            const auto json_sim = nlohmann::json::parse(stream_cfg).at("simulation");
            const unsigned seed = json_sim.at("seed").get<unsigned>() + 1009u * i_layer;
            check_input(json_sim.at("runid") == runid && json_sim.at("nEvents") == 10000 &&
                            set_seeds.insert(seed).second,
                        "Invalid run or duplicate seed: " + std::string(cfg_path.Data()));
            mat_shards[i_layer][i_part] = {std::string(path.Data()), runid, seed,
                                           static_cast<uintmax_t>(input_stat.fSize)};
        }
    }
    // ===== 2. 按原表格式定义 ROOT 分支 =====
    const int n_bins = 800 / width_um, bins_per_cell = 40 / n_bins, n_cells = 10 * n_bins * n_bins;
    TString dest(output_path);
    if (dest.Length() == 0) {
        check_input(n_layers == 5, "specify test output");
        dest = TString::Format("%s/data/template/raw_current_%dum%s_AIinit.root", repo_path.Data(), width_um,
                               is_original_only ? "_25" : "");
    }
    TFile file_out(dest.Data(), "CREATE", "DLC560 raw currents", 505);
    check_input(!file_out.IsZombie(), dest.Data());
    double z_edges[6], pos_edges[41], time_axis[1400];
    for (int i_edge = 0; i_edge <= 40; ++i_edge)
        pos_edges[i_edge] = (20 * i_edge - 400) / 1000.;
    for (int i_t = 0; i_t < 1400; ++i_t)
        time_axis[i_t] = .5 * i_t;
    TVectorD vec_xy_edges(n_bins + 1);
    for (int i_edge = 0; i_edge <= n_bins; ++i_edge)
        vec_xy_edges[i_edge] = pos_edges[i_edge * bins_per_cell];
    vec_xy_edges.Write("xy_edges_mm");
    TVectorD(1400, time_axis).Write("time_ns");
    TParameter<int>("width_um", width_um).Write();
    TParameter<int>("shards", is_original_only ? 25 : 100).Write();
    TNamed("definition",
           "5 original per layer, plus 15 if shards=100, status=5, |dx|,|dy|<0.4 mm, [lo,hi), z in mm; "
           "[X/Y][zbin][ix][iy][t], original signs, shifted; current_sum (fC/ns), "
           "current=current_sum/sum_f_ne (fC/ns/e), f=1-|du|/0.4 mm; require positive denominator")
        .Write();
    int i_layer = 0;
    std::vector<double> vec_count(n_cells), vec_sum_f(n_cells), vec_sum_f_ne(n_cells);
    std::vector<double> vec_shared_count(n_cells), vec_sum_ne(n_cells);
    std::vector<double> vec_current_sum(n_cells * 1400), vec_current(n_cells * 1400);
    TTree t_templates("templates", "One entry per layer");
    t_templates.Branch("layer", &i_layer, "layer/I");
    t_templates.Branch("z", z_edges, "z[6]/D");
    const std::string shape = Form("[2][5][%d][%d]", n_bins, n_bins);
    auto add_branch = [&](const std::string& branch_name, std::vector<double>& vec_values) {
        const std::string leaf =
            branch_name + shape + (vec_values.size() == static_cast<size_t>(n_cells) ? "/D" : "[1400]/D");
        t_templates.Branch(branch_name.c_str(), vec_values.data(), leaf.c_str());
    };
    add_branch("count", vec_count);
    add_branch("sum_f", vec_sum_f);
    add_branch("sum_f_ne", vec_sum_f_ne);
    add_branch("shared_count", vec_shared_count);
    add_branch("sum_ne", vec_sum_ne);
    add_branch("current_sum", vec_current_sum);
    add_branch("current", vec_current);
    // ===== 3. 每层先累计到 20 μm 格，再按指定格宽合并 =====
    std::set<std::array<unsigned char, 32>> set_seen_digests;
    for (i_layer = 0; i_layer < n_layers; ++i_layer) {
        const double* edges_layer = TemplateLayerEdges_AIinit(i_layer);
        for (int i_z_edge = 0; i_z_edge < 6; ++i_z_edge)
            z_edges[i_z_edge] = edges_layer[i_z_edge];
        std::vector<CurrentCell> vec_fine_cells(16000);
        for (int i_part = 0; i_part < (is_original_only ? 5 : 20); ++i_part)
            accumulate_shard(mat_shards[i_layer][i_part], z_edges, pos_edges, vec_fine_cells,
                             set_seen_digests);
        // 只合并未归一化的量，电流分子不再乘 f。
        for (int i_cell = 0; i_cell < n_cells; ++i_cell) {
            CurrentCell cell_merged;
            const int ix = i_cell / n_bins % n_bins, iy = i_cell % n_bins;
            for (int i_dx = 0; i_dx < bins_per_cell; ++i_dx) {
                for (int i_dy = 0; i_dy < bins_per_cell; ++i_dy) {
                    const auto& source_cell =
                        vec_fine_cells[((i_cell / (n_bins * n_bins) * 40 + ix * bins_per_cell + i_dx) * 40 +
                                        iy * bins_per_cell + i_dy)];
                    cell_merged.count += source_cell.count;
                    cell_merged.sum_f += source_cell.sum_f;
                    cell_merged.sum_f_ne += source_cell.sum_f_ne;
                    cell_merged.shared_count += source_cell.shared_count;
                    cell_merged.sum_ne += source_cell.sum_ne;
                    for (int i_t = 0; i_t < 1400; ++i_t)
                        cell_merged.vec_current[i_t] += source_cell.vec_current[i_t];
                }
            }
            vec_count[i_cell] = cell_merged.count;
            vec_sum_f[i_cell] = cell_merged.sum_f;
            vec_sum_f_ne[i_cell] = cell_merged.sum_f_ne;
            vec_shared_count[i_cell] = cell_merged.shared_count;
            vec_sum_ne[i_cell] = cell_merged.sum_ne;
            check_input(vec_count[i_cell] > 0 && vec_sum_f_ne[i_cell] > 0,
                        "empty or zero denominator at cell " + std::to_string(i_cell));
            for (int i_t = 0; i_t < 1400; ++i_t) {
                vec_current_sum[i_cell * 1400 + i_t] = cell_merged.vec_current[i_t];
                vec_current[i_cell * 1400 + i_t] =
                    cell_merged.vec_current[i_t] / vec_sum_f_ne[i_cell];
                check_input(std::isfinite(vec_current[i_cell * 1400 + i_t]),
                            "current at cell " + std::to_string(i_cell));
            }
        }
        check_input(t_templates.Fill() > 0, "fill");
    }
    file_out.cd();
    check_input(t_templates.Write() > 0 && !file_out.TestBit(TFile::kWriteError), "write");
    file_out.Close();
    check_input(!file_out.TestBit(TFile::kWriteError), dest.Data());
    std::cout << dest.Data() << " layers=" << n_layers << std::endl;
}
