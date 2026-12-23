// 纯 ROOT C++ 版逐条电流模板与 A5 标定读取/整形公共宏（实验与模拟共用）。
// 读取 data/template/raw_current_*um_AIinit.root 与 a5_AIinit.root，
// 直接调用同目录 StripCurrentShape_AIinit.C::ShapeStripCurrent 整形并取 25..675 ns 共 27 点。
//
// 运行（从仓库根目录，纯 Cling 直接执行）：
//   root -l -b -q 'analysis/common/StripResponse_AIinit.C(100, 20)'

#ifndef STRIP_RESPONSE_AIINIT_C
#define STRIP_RESPONSE_AIINIT_C

#include <TFile.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TString.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits.h>
#include <stdexcept>
#include <string>
#include <vector>

#include "StripCurrentShape_AIinit.C"

namespace StripResponse {

constexpr int kAxes = 2;
constexpr int kLayers = 5;
constexpr int kSubZ = 5;
constexpr int kRawPts = 1400;
constexpr int kAdcPts = 27;  // 25..675 ns (j = 1..27, stride = 50)

struct LayerTables {
    int shards = 0;
    int bins = 0;  // 每轴格数 (40, 20, 10, 1)
    double z[kLayers][6]{};
    // 展平索引：[axis][layer][subz][ix][iy]
    std::vector<double> count;
    std::vector<double> sumNe;
    std::vector<double> sumFNe;
    // 展平索引：[axis][layer][subz][ix][iy][27]
    std::vector<double> adcSum;

    size_t cell_index(int i_axis, int i_layer, int i_subz, int ix, int iy) const {
        return (((static_cast<size_t>(i_axis) * kLayers + i_layer) * kSubZ + i_subz) * bins + ix) * bins + iy;
    }
};

struct CalibrationTables {
    double z[kLayers][6]{};
    double globalAdc[kAxes][kLayers][kAdcPts]{};
    double a5Adc[kAxes][kLayers][kSubZ][8][5][kAdcPts]{};
};

inline TString repo_root() {
    TString path = __FILE__;
    char resolved[PATH_MAX];
    if (realpath(__FILE__, resolved)) {
        path = resolved;
    } else if (!path.BeginsWith("/")) {
        path = TString::Format("%s/%s", gSystem->WorkingDirectory(), path.Data());
    }
    path = gSystem->DirName(path.Data());
    path = gSystem->DirName(path.Data());
    path = gSystem->DirName(path.Data());
    return path;
}

inline TString sim_dir() {
    const char* env = std::getenv("SIM_ROOT");
    if (env && *env) {
        return TString(env);
    }
    return TString::Format("%s/data/sim", repo_root().Data());
}

inline TString tracks_dir() {
    const char* env = std::getenv("TRACK_ROOT");
    if (env && *env) {
        return TString(env);
    }
    return TString::Format("%s/raw_adc_full_AIinit", sim_dir().Data());
}

inline TString template_dir() {
    const char* env = std::getenv("TEMPLATE_ROOT");
    if (env && *env) {
        return TString(env);
    }
    return TString::Format("%s/data/template", repo_root().Data());
}

inline void shape_row_27(const double* raw1400, double* out27, double sign = 1.0) {
    const auto vec_shaped = ShapeStripCurrent(raw1400, kRawPts, 0.5, 50.0);
    for (int i_pt = 1; i_pt <= kAdcPts; ++i_pt) {
        out27[i_pt - 1] = sign * vec_shaped[i_pt * 50];
    }
}

inline LayerTables LoadLayerTables(int shards = 100, int size = 20) {
    if (shards != 100 && shards != 25) {
        throw std::invalid_argument("shards must be 100 or 25");
    }
    const int grid_bins[4] = {1, 10, 20, 40};
    int bins = 0;
    TString path;
    for (int i_grid = 0; i_grid < 4; ++i_grid) {
        const int n_bins = grid_bins[i_grid];
        if (n_bins < size) continue;
        const int width_um = 800 / n_bins;
        const TString env_key = TString::Format("STRIP_ROOT_%d_%d", shards, width_um);
        const char* env_val = std::getenv(env_key.Data());
        TString candidate_path;
        if (env_val && *env_val) {
            candidate_path = env_val;
        } else {
            candidate_path = TString::Format("%s/raw_current_%dum%s_AIinit.root", template_dir().Data(),
                                             width_um, shards == 25 ? "_25" : "");
        }
        FileStat_t file_info;
        if (gSystem->GetPathInfo(candidate_path.Data(), file_info) == 0 && R_ISREG(file_info.fMode)) {
            bins = n_bins;
            path = candidate_path;
            break;
        }
        if (env_val && *env_val) {
            throw std::runtime_error(std::string("Missing template file: ") + candidate_path.Data());
        }
    }
    if (bins == 0) {
        throw std::runtime_error(std::string("No matching ROOT current matrix found in ") +
                                 template_dir().Data());
    }
    if (bins % size != 0) {
        throw std::invalid_argument("Incompatible grid size");
    }

    TFile file_in(path.Data(), "READ");
    if (file_in.IsZombie()) throw std::runtime_error(std::string("Cannot open ") + path.Data());

    auto* time_ns = file_in.Get<TVectorD>("time_ns");
    auto* xy_edges = file_in.Get<TVectorD>("xy_edges_mm");
    auto* width_um_param = file_in.Get<TParameter<int>>("width_um");
    auto* shards_param = file_in.Get<TParameter<int>>("shards");
    auto* t_templates = file_in.Get<TTree>("templates");
    if (!time_ns || !xy_edges || !width_um_param || !t_templates || time_ns->GetNrows() != kRawPts ||
        xy_edges->GetNrows() != bins + 1 || width_um_param->GetVal() != 800 / bins ||
        (shards_param && shards_param->GetVal() != shards) || t_templates->GetEntries() != kLayers) {
        throw std::runtime_error(std::string("Invalid template metadata in ") + path.Data());
    }
    for (int i_t = 0; i_t < kRawPts; ++i_t) {
        if ((*time_ns)[i_t] != 0.5 * i_t) {
            throw std::runtime_error(std::string("Invalid time_ns in ") + path.Data());
        }
    }
    for (int i_edge = 0; i_edge <= bins; ++i_edge) {
        const double expected = -0.4 + 0.8 * i_edge / bins;
        if (std::fabs((*xy_edges)[i_edge] - expected) > 1e-14) {
            throw std::runtime_error(std::string("Invalid xy_edges_mm in ") + path.Data());
        }
    }

    const size_t n_raw_layer_cells = static_cast<size_t>(kAxes) * kSubZ * bins * bins;
    int layer = -1;
    double z_row[6]{};
    std::vector<double> vec_count_row(n_raw_layer_cells), vec_ne_row(n_raw_layer_cells), vec_fne_row(n_raw_layer_cells);
    std::vector<double> vec_curr_row(n_raw_layer_cells * kRawPts);
    t_templates->SetBranchAddress("layer", &layer);
    t_templates->SetBranchAddress("z", z_row);
    t_templates->SetBranchAddress("count", vec_count_row.data());
    t_templates->SetBranchAddress("sum_ne", vec_ne_row.data());
    t_templates->SetBranchAddress("sum_f_ne", vec_fne_row.data());
    t_templates->SetBranchAddress("current_sum", vec_curr_row.data());

    LayerTables tables;
    tables.shards = shards;
    tables.bins = size;
    const size_t n_out_cells = static_cast<size_t>(kAxes) * kLayers * kSubZ * size * size;
    tables.count.assign(n_out_cells, 0.0);
    tables.sumNe.assign(n_out_cells, 0.0);
    tables.sumFNe.assign(n_out_cells, 0.0);
    tables.adcSum.assign(n_out_cells * kAdcPts, 0.0);

    const int bin_step = bins / size;
    double total_count_axis0 = 0.0;

    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        if (t_templates->GetEntry(i_layer) <= 0 || layer != i_layer) {
            throw std::runtime_error(std::string("Layer mismatch in ") + path.Data());
        }
        for (int i_edge = 0; i_edge < 6; ++i_edge) {
            tables.z[i_layer][i_edge] = z_row[i_edge];
            if (!std::isfinite(z_row[i_edge]) || (i_edge > 0 && !(z_row[i_edge] > z_row[i_edge - 1]))) {
                throw std::runtime_error(std::string("Invalid z edges in ") + path.Data());
            }
        }
        if (i_layer > 0 && std::fabs(tables.z[i_layer - 1][5] - tables.z[i_layer][0]) > 1e-14) {
            throw std::runtime_error(std::string("Discontinuous z edges in ") + path.Data());
        }

        for (int i_axis = 0; i_axis < kAxes; ++i_axis) {
            const double sign = (i_axis == 1) ? -1.0 : 1.0;
            for (int i_subz = 0; i_subz < kSubZ; ++i_subz) {
                for (int ix = 0; ix < bins; ++ix) {
                    for (int iy = 0; iy < bins; ++iy) {
                        const size_t in_idx = ((static_cast<size_t>(i_axis) * kSubZ + i_subz) * bins + ix) * bins + iy;
                        const double count_cell = vec_count_row[in_idx];
                        const double ne_cell = vec_ne_row[in_idx];
                        const double fne_cell = vec_fne_row[in_idx];
                        if (!std::isfinite(count_cell + ne_cell + fne_cell) || !(count_cell > 0.0) ||
                            !(fne_cell > 0.0) || !(ne_cell >= fne_cell)) {
                            throw std::runtime_error(std::string("Invalid cell counts/denominators in ") +
                                                     path.Data());
                        }
                        if (i_axis == 0) total_count_axis0 += count_cell;

                        double adc_row[kAdcPts];
                        shape_row_27(vec_curr_row.data() + in_idx * kRawPts, adc_row, sign);

                        const size_t out_idx = tables.cell_index(i_axis, i_layer, i_subz, ix / bin_step, iy / bin_step);
                        tables.count[out_idx] += count_cell;
                        tables.sumNe[out_idx] += ne_cell;
                        tables.sumFNe[out_idx] += fne_cell;
                        for (int i_pt = 0; i_pt < kAdcPts; ++i_pt) {
                            tables.adcSum[out_idx * kAdcPts + i_pt] += adc_row[i_pt];
                        }
                    }
                }
            }
        }
    }

    const long long expected_total = (shards == 100) ? 3978626LL : 994648LL;
    if (std::llround(total_count_axis0) != expected_total) {
        throw std::runtime_error(std::string("Shard count mismatch in ") + path.Data());
    }
    return tables;
}

// 将 Y 轴（axis=1）的物理格 (ix, iy) 转置为 (iy, ix)，与原 Python orient_strips 一致。
inline void OrientStrips(std::vector<double>& vec_table, int bins, int inner_dim = kAdcPts) {
    const size_t n_bins = static_cast<size_t>(bins);
    const size_t stride = static_cast<size_t>(inner_dim);
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        for (int i_subz = 0; i_subz < kSubZ; ++i_subz) {
            for (int ix = 0; ix < bins; ++ix) {
                for (int iy = ix + 1; iy < bins; ++iy) {
                    const size_t idx_1 = ((((static_cast<size_t>(1) * kLayers + i_layer) * kSubZ + i_subz) * n_bins + ix) * n_bins + iy) * stride;
                    const size_t idx_2 = ((((static_cast<size_t>(1) * kLayers + i_layer) * kSubZ + i_subz) * n_bins + iy) * n_bins + ix) * stride;
                    for (size_t i_inner = 0; i_inner < stride; ++i_inner) {
                        std::swap(vec_table[idx_1 + i_inner], vec_table[idx_2 + i_inner]);
                    }
                }
            }
        }
    }
}

inline CalibrationTables LoadCalibration(const double expected_z[kLayers][6]) {
    const char* env_val = std::getenv("A5_ROOT");
    const TString path = (env_val && *env_val)
                             ? TString(env_val)
                             : TString::Format("%s/a5_AIinit.root", template_dir().Data());

    TFile file_in(path.Data(), "READ");
    auto* t_cal = file_in.Get<TTree>("calibration");
    if (file_in.IsZombie() || !t_cal || t_cal->GetEntries() != kLayers) {
        throw std::runtime_error(std::string("Invalid calibration file: ") + path.Data());
    }

    double z_row[6]{};
    double mat_global_row[kAxes][kRawPts]{};
    double mat_a5_row[kAxes][kSubZ][8][5][kRawPts]{};
    t_cal->SetBranchAddress("z", z_row);
    t_cal->SetBranchAddress("global", mat_global_row);
    t_cal->SetBranchAddress("a5", mat_a5_row);

    CalibrationTables cal;
    for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
        if (t_cal->GetEntry(i_layer) <= 0) throw std::runtime_error("Failed reading calibration entry");
        for (int i_edge = 0; i_edge < 6; ++i_edge) {
            cal.z[i_layer][i_edge] = z_row[i_edge];
            if (expected_z && std::fabs(z_row[i_edge] - expected_z[i_layer][i_edge]) > 1e-14) {
                throw std::runtime_error("Calibration z mismatch with template z");
            }
        }
        for (int i_axis = 0; i_axis < kAxes; ++i_axis) {
            shape_row_27(mat_global_row[i_axis], cal.globalAdc[i_axis][i_layer], 1.0);
            for (int i_subz = 0; i_subz < kSubZ; ++i_subz) {
                for (int i_m = 0; i_m < 8; ++i_m) {
                    for (int i_o = 0; i_o < 5; ++i_o) {
                        shape_row_27(mat_a5_row[i_axis][i_subz][i_m][i_o], cal.a5Adc[i_axis][i_layer][i_subz][i_m][i_o], 1.0);
                    }
                }
            }
        }
    }
    return cal;
}

}  // namespace StripResponse

void StripResponse_AIinit(int shards = 100, int size = 20) {
    const auto tables = StripResponse::LoadLayerTables(shards, size);
    const auto cal = StripResponse::LoadCalibration(tables.z);
    const size_t cell_idx0 = tables.cell_index(0, 0, 0, 0, 0);
    std::cout << "[strip_response_AIinit] OK: shards=" << tables.shards << ", bins=" << tables.bins
              << ", cell(0,0,0,0,0) weighted_adc[0]=" << (tables.adcSum[cell_idx0 * 27] / tables.sumFNe[cell_idx0])
              << ", global_adc[0][0][0]=" << cal.globalAdc[0][0][0]
              << ", a5_adc[0][0][0][0][0][0]=" << cal.a5Adc[0][0][0][0][0][0] << std::endl;
}

#endif
