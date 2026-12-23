// 原 25 片单电子。输入位置 mm、电流 fC/ns，输出每电子响应，X 保持、Y 反号。
#include <TBranch.h>
#include <TFile.h>
#include <TSystem.h>
#include <TString.h>
#include <TTree.h>
#include <cmath>
#include <cstdlib>
#include <limits.h>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../common/TemplateLayerEdges_AIinit.C"

namespace {

std::string repo_root_path() {
    TString path = __FILE__;
    char resolved[PATH_MAX];
    if (realpath(__FILE__, resolved)) {
        path = resolved;
    } else if (!path.BeginsWith("/")) {
        path = TString::Format("%s/%s", gSystem->WorkingDirectory(), path.Data());
    }
    for (int i = 0; i < 4; ++i) {
        path = gSystem->DirName(path.Data());
    }
    return std::string(path.Data());
}

template <typename T>
void bind_branch(TTree* tree, const char* name, T* address, const char* path) {
    tree->SetBranchStatus(name, 1);
    if (tree->SetBranchAddress(name, address) < 0) {
        throw std::runtime_error(std::string(path) + " " + name);
    }
}

// 返回满足 value < edges[index+1] 的格号，边界归右格。
int edge_index(const double* edges, int n_edges, double value) {
    int index = n_edges - 1;
    for (int i_edge = 0; i_edge < n_edges; ++i_edge) {
        if (value < edges[i_edge]) {
            index = i_edge - 1;
            break;
        }
    }
    return index;
}

}  // namespace

void garfield_strip_a5_AIinit(const char* source_dir = "", const char* output_path = "") {
    const std::string repo_root = repo_root_path();
    const TString input = *source_dir
                              ? TString(source_dir)
                              : TString::Format("%s/data/sim/raw_adc_full_AIinit", repo_root.c_str());
    const TString dest = *output_path
                             ? TString(output_path)
                             : TString::Format("%s/data/template/a5_AIinit.root", repo_root.c_str());
    if (!gSystem->AccessPathName(dest.Data())) {
        throw std::runtime_error(std::string("Output exists: ") + dest.Data());
    }

    // 逐层保留原 calibration 的维序。Y 只有四个正交格，最后一格保留零值。
    struct Response {
        double z[6], global[2][1400], a5[2][5][8][5][1400];
    };
    std::vector<Response> vec_rows(5);
    // 与原 np.linspace 一致，边界归右格。
    double delta_edges[9];
    for (int i_edge = 0; i_edge <= 8; ++i_edge) delta_edges[i_edge] = -.4 + i_edge * .1;
    const double mat_ortho[2][6] = {{.8, .88, .96, 1.04, 1.12, 1.2}, {.8, .9, 1., 1.1, 1.2}};
    for (int i_layer = 0; i_layer < 5; ++i_layer) {
        Response& response = vec_rows[i_layer];
        const double* edges_layer = TemplateLayerEdges_AIinit(i_layer);
        for (int i_z_edge = 0; i_z_edge < 6; ++i_z_edge) response.z[i_z_edge] = edges_layer[i_z_edge];
        double sum_ne = 0., mat_den[2][5][8][5] = {};
        for (int i_part = 0; i_part < 5; ++i_part) {
            const TString path = TString::Format("%s/tier%d/part%02d/tier%d.root",
                                                 input.Data(), i_layer, i_part, i_layer);
            TFile file_in(path.Data(), "READ");
            TTree* t_wave = file_in.Get<TTree>("tree");
            TTree* t_init = file_in.Get<TTree>("tree3");
            if (file_in.IsZombie() || file_in.TestBit(TFile::kRecovered) || !t_wave || !t_init ||
                t_wave->GetEntries() == 0 || t_wave->GetEntries() != t_init->GetEntries())
                throw std::runtime_error(std::string("Invalid input: ") + path.Data());
            int event, init_event, ne, strip_id[2];
            double xy[2], z0;
            std::vector<float> vec_signals[2][3];
            std::vector<float>* branch_ptrs[2][3];
            t_wave->SetBranchStatus("*", 0);
            t_init->SetBranchStatus("*", 0);
            bind_branch(t_wave, "event", &event, path.Data());
            bind_branch(t_wave, "ne", &ne, path.Data());
            bind_branch(t_init, "event", &init_event, path.Data());
            bind_branch(t_init, "z0", &z0, path.Data());
            for (int i_axis = 0; i_axis < 2; ++i_axis) {
                bind_branch(t_init, Form("%c0", "xy"[i_axis]), &xy[i_axis], path.Data());
                bind_branch(t_wave, Form("%c_strip", "xy"[i_axis]), &strip_id[i_axis], path.Data());
                for (int i_local = 0; i_local < 3; ++i_local) {
                    branch_ptrs[i_axis][i_local] = &vec_signals[i_axis][i_local];
                    bind_branch(t_wave, Form("sig%c%d", "xy"[i_axis], i_local + 1),
                                &branch_ptrs[i_axis][i_local], path.Data());
                }
            }
            for (Long64_t i_evt = 0; i_evt < t_wave->GetEntries(); ++i_evt) {
                if (t_wave->GetEntry(i_evt) <= 0 || t_init->GetEntry(i_evt) <= 0 ||
                    event != init_event || ne <= 0 || !(z0 >= response.z[0] && z0 < response.z[5]))
                    throw std::runtime_error(
                        TString::Format("%s entry %lld", path.Data(), static_cast<long long>(i_evt)).Data());
                const int i_subz = edge_index(response.z, 6, z0);
                sum_ne += ne;
                for (int i_axis = 0; i_axis < 2; ++i_axis) {
                    const int i_ortho = edge_index(mat_ortho[i_axis], 6 - i_axis, xy[1 - i_axis]);
                    if (i_ortho < 0 || i_ortho >= 5 - i_axis)
                        throw std::runtime_error("Invalid transverse position");
                    // 分母按物理条 1…3 积累，缺失局部通道仍计入分母。
                    for (int i_strip = 1; i_strip <= 3; ++i_strip) {
                        const double du = xy[i_axis] - .4 * (i_strip + .5);
                        if (std::abs(du) >= .4) continue;
                        const int i_pos = edge_index(delta_edges, 9, du);
                        mat_den[i_axis][i_subz][i_pos][i_ortho] += ne * (1. - std::abs(du) / .4);
                    }
                    for (int i_local = 0; i_local < 3; ++i_local) {
                        const int physical = strip_id[i_axis] + i_local - 1;
                        const double du = xy[i_axis] - .4 * (physical + .5);
                        const int i_pos = edge_index(delta_edges, 9, du);
                        const std::vector<float>& vec_signal = vec_signals[i_axis][i_local];
                        if (vec_signal.size() != 1400)
                            throw std::runtime_error("Expected 1400 current samples");
                        for (int i_t = 0; i_t < 1400; ++i_t) {
                            const double value = i_axis ? -vec_signal[i_t] : vec_signal[i_t];
                            if (!std::isfinite(value)) throw std::runtime_error("Nonfinite current");
                            if (physical == 2) response.global[i_axis][i_t] += value;
                            if (std::abs(du) < .4)
                                response.a5[i_axis][i_subz][i_pos][i_ortho][i_t] += value;
                        }
                    }
                }
            }
            t_wave->ResetBranchAddresses();
            t_init->ResetBranchAddresses();
        }
        if (sum_ne <= 0) throw std::runtime_error("Empty layer");
        for (int i_axis = 0; i_axis < 2; ++i_axis) {
            for (int i_t = 0; i_t < 1400; ++i_t) response.global[i_axis][i_t] /= sum_ne;
            for (int i_subz = 0; i_subz < 5; ++i_subz)
                for (int i_pos = 0; i_pos < 8; ++i_pos)
                    for (int i_ortho = 0; i_ortho < 5 - i_axis; ++i_ortho) {
                        if (mat_den[i_axis][i_subz][i_pos][i_ortho] <= 0)
                            throw std::runtime_error("Empty A5 cell");
                        for (int i_t = 0; i_t < 1400; ++i_t) {
                            response.a5[i_axis][i_subz][i_pos][i_ortho][i_t] /=
                                mat_den[i_axis][i_subz][i_pos][i_ortho];
                        }
                    }
        }
    }
    TFile file_out(dest.Data(), "CREATE", "Single-electron calibration", 505);
    if (file_out.IsZombie()) throw std::runtime_error(dest.Data());
    TTree t_calibration("calibration", "Central strip and A5 (fC/ns/e)");
    TBranch* branch_z = t_calibration.Branch("z", vec_rows[0].z, "z[6]/D");
    TBranch* branch_global = t_calibration.Branch("global", vec_rows[0].global, "global[2][1400]/D");
    TBranch* branch_a5 = t_calibration.Branch("a5", vec_rows[0].a5, "a5[2][5][8][5][1400]/D");
    for (int i_layer = 0; i_layer < 5; ++i_layer) {
        Response& response = vec_rows[i_layer];
        branch_z->SetAddress(response.z);
        branch_global->SetAddress(response.global);
        branch_a5->SetAddress(response.a5);
        if (t_calibration.Fill() < 0) throw std::runtime_error("Cannot fill calibration");
    }
    if (t_calibration.Write() <= 0 || file_out.TestBit(TFile::kWriteError))
        throw std::runtime_error(dest.Data());
}
