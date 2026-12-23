#include <TDirectory.h>
#include <TFile.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>
#include <TVectorD.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <vector>

namespace {
constexpr int kSamples5ns = 140;
constexpr int kLayers = 5;
constexpr int kStrips = 5;
constexpr int kUs = 8;
constexpr int kRefs = 3;
constexpr int kZSub = 10;
constexpr double kPitch = 0.40;
constexpr double kUHalf = 0.40;
constexpr double kVMin = 0.80;
constexpr double kVMax = 1.20;
constexpr double kTierLower[kLayers] = {0.1, 1.04518196, 2.09036393, 3.13554589, 4.18072785};
constexpr double kTierUpper[kLayers] = {1.04518196, 2.09036393, 3.13554589, 4.18072785, 5.0};
}  // namespace

// 输入：preparedFile 的 data/training（24,896 条）含 layer、ne、x0、y0、z0、
// x_wave_5ns/y_wave_5ns[5][140]（5 ns 采样，单位电子）。
// 输出：data/global_X(global_Y)/wave5ns 为参考条 s=2 的 140×5 平均波形；
// data/strip_subz_X(strip_subz_Y) 含 du_edges(9)/duCenters(8)/v_edges(6 或 5)/tier_lower/upper(5，
// 旧 zbin 8 位圆整界)/nz_sub=10、逐格 cell_<iu>_<iv>/wave5ns(140×50，列 layer*10+iz) 与
// cell_zbin_count(50)，父目录 cell_zbin_count(nCells×50，行 iv*8+iu 与旧 response zbin 一致)。
// 层表取物理条 s=1..3，仅 |Δu|<0.40、f=1-|Δu|/0.40；
// iz=clamp(floor((z0-lower)/(upper-lower)*10),0,9)，wave5ns(m,col)=Σ_s w_s(m)/Σ(f*ne)。
void garfield_se_strip_subz_template_5ns_AIinit(const char* prepared_file, const char* output_file) {
    const int arr_n_vs[2] = {5, 4};
    TFile file_in(prepared_file, "READ");
    const auto* p_prepare_status = file_in.Get<TNamed>("data/prepare_status");
    auto* t_training = file_in.Get<TTree>("data/training");
    if (file_in.IsZombie() || !p_prepare_status || !t_training ||
        TString(p_prepare_status->GetTitle()) != "success") {
        std::cerr << "无法读取单电子单读出条训练事例：" << prepared_file << '\n';
        return;
    }
    t_training->SetBranchStatus("*", 0);
    for (const char* branch_name : {"layer", "ne", "x0", "y0", "z0", "x_wave_5ns", "y_wave_5ns"})
        t_training->SetBranchStatus(branch_name, 1);
    int layer = 0;
    int ne = 0;
    double x0 = 0.;
    double y0 = 0.;
    double z0 = 0.;
    double arr_x_wave_5ns[kStrips][kSamples5ns]{};
    double arr_y_wave_5ns[kStrips][kSamples5ns]{};
    t_training->SetBranchAddress("layer", &layer);
    t_training->SetBranchAddress("ne", &ne);
    t_training->SetBranchAddress("x0", &x0);
    t_training->SetBranchAddress("y0", &y0);
    t_training->SetBranchAddress("z0", &z0);
    t_training->SetBranchAddress("x_wave_5ns", &arr_x_wave_5ns[0][0]);
    t_training->SetBranchAddress("y_wave_5ns", &arr_y_wave_5ns[0][0]);
    const Long64_t training_count = t_training->GetEntries();
    // 全局参考条 s=2 的波形和与 Σne 分母
    TMatrixD arr_global_numerator[2] = {TMatrixD(kSamples5ns, kLayers),
                                   TMatrixD(kSamples5ns, kLayers)};
    arr_global_numerator[0].Zero();
    arr_global_numerator[1].Zero();
    std::array<std::array<double, kLayers>, 2> arr_global_denominator{};
    // 每格 140×50 分子矩阵、[layer][iz] 分母与命中计数
    struct CellAccumulator {
        TMatrixD numerator;
        double denominator[kLayers][kZSub]{};
        Long64_t sample_count[kLayers][kZSub]{};
        CellAccumulator() : numerator(kSamples5ns, kLayers * kZSub) {
            numerator.Zero();
        }
    };
    std::array<std::vector<std::vector<CellAccumulator>>, 2> arr_tables;
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        arr_tables[i_dir].resize(kUs);
        for (auto& row : arr_tables[i_dir])
            row.resize(arr_n_vs[i_dir]);
    }
    for (Long64_t i_entry = 0; i_entry < training_count; ++i_entry) {
        t_training->GetEntry(i_entry);
        for (int i_dir = 0; i_dir < 2; ++i_dir) {
            const double (*wave)[kSamples5ns] = i_dir == 0 ? arr_x_wave_5ns : arr_y_wave_5ns;
            const double u0 = i_dir == 0 ? x0 : y0;
            const double v0 = i_dir == 0 ? y0 : x0;
            arr_global_denominator[i_dir][layer] += ne;
            for (int i_sample = 0; i_sample < kSamples5ns; ++i_sample)
                arr_global_numerator[i_dir](i_sample, layer) += wave[2][i_sample];
            const int nv = arr_n_vs[i_dir];
            const int iv = std::clamp(
                static_cast<int>(std::floor((v0 - kVMin) / (kVMax - kVMin) * nv)), 0, nv - 1);
            const int iz = std::clamp(
                static_cast<int>(std::floor(
                    (z0 - kTierLower[layer]) / (kTierUpper[layer] - kTierLower[layer]) * kZSub)),
                0, kZSub - 1);
            for (int i_strip = 1; i_strip <= kRefs; ++i_strip) {
                const double strip_center = (i_strip + 0.5) * kPitch;
                const double delta_u = u0 - strip_center;
                if (!(std::abs(delta_u) < kUHalf))
                    continue;
                const double fraction = 1. - std::abs(delta_u) / kUHalf;
                const int iu = std::clamp(
                    static_cast<int>(std::floor((delta_u + kUHalf) / (2. * kUHalf) * kUs)),
                    0, kUs - 1);
                CellAccumulator& cell_acc = arr_tables[i_dir][iu][iv];
                const int column = layer * kZSub + iz;
                cell_acc.denominator[layer][iz] += fraction * ne;
                cell_acc.sample_count[layer][iz] += 1;
                for (int i_sample = 0; i_sample < kSamples5ns; ++i_sample)
                    cell_acc.numerator(i_sample, column) += wave[i_strip][i_sample];
            }
        }
    }
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie()) {
        std::cerr << "无法创建单电子单读出条 z 子桶模板文件：" << output_file << '\n';
        return;
    }
    auto* dir_data = file_out.mkdir("data");
    dir_data->cd();
    TNamed("template_status", "failed").Write();
    TNamed("prepared_file", prepared_file).Write();
    TNamed("definition",
           "训练集逐事例取物理条 s=1..3（中心 0.60/1.00/1.40 mm）：仅 |Δu|<0.40、"
           "f=1-|Δu|/0.40、nu=8；X 正交 v=y0 分 5 格，Y 正交 v=x0 分 4 格；"
           "z0 落层内 10 个等宽子桶 iz=clamp(floor((z0-lower)/(upper-lower)*10),0,9)，"
           "每格每列 wave5ns(m,col)=Σ_s w_s(m)/Σ(f*ne)（140 点 5 ns 波形，列 layer*10+iz）；"
           "全局表取参考条 s=2 的 Σ w_2(m)/Σ ne；tier_lower/upper 采用旧 zbin 8 位圆整界。")
        .Write();
    for (int i_dir = 0; i_dir < 2; ++i_dir) {
        const char* axis = i_dir == 0 ? "X" : "Y";
        const int nv = arr_n_vs[i_dir];
        const int n_cells = kUs * nv;
        auto* dir_global = dir_data->mkdir(TString::Format("global_%s", axis));
        dir_global->cd();
        TMatrixD mat_global_wave(kSamples5ns, kLayers);
        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
            const double denominator = arr_global_denominator[i_dir][i_layer];
            for (int i_sample = 0; i_sample < kSamples5ns; ++i_sample) {
                mat_global_wave(i_sample, i_layer) = denominator > 0.
                                       ? arr_global_numerator[i_dir](i_sample, i_layer) / denominator
                                       : 0.;
            }
        }
        mat_global_wave.Write("wave5ns");
        auto* dir_table = dir_data->mkdir(TString::Format("strip_subz_%s", axis));
        dir_table->cd();
        TVectorD vec_du_edges(kUs + 1);
        TVectorD vec_v_edges(nv + 1);
        for (int iu = 0; iu <= kUs; ++iu)
            vec_du_edges(iu) = -kUHalf + 2. * kUHalf * iu / kUs;
        for (int iv = 0; iv <= nv; ++iv)
            vec_v_edges(iv) = kVMin + (kVMax - kVMin) * iv / nv;
        vec_du_edges.Write("du_edges");
        vec_v_edges.Write("v_edges");
        TVectorD vec_du_centers(kUs);
        for (int iu = 0; iu < kUs; ++iu)
            vec_du_centers(iu) = 0.5 * (vec_du_edges(iu) + vec_du_edges(iu + 1));
        vec_du_centers.Write("duCenters");
        TVectorD vec_tier_lower(kLayers);
        TVectorD vec_tier_upper(kLayers);
        for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
            vec_tier_lower(i_layer) = kTierLower[i_layer];
            vec_tier_upper(i_layer) = kTierUpper[i_layer];
        }
        vec_tier_lower.Write("tier_lower");
        vec_tier_upper.Write("tier_upper");
        TParameter<int>("nz_sub", kZSub).Write();
        TMatrixD mat_cell_zbin_count(n_cells, kLayers * kZSub);
        for (int iv = 0; iv < nv; ++iv) {
            for (int iu = 0; iu < kUs; ++iu) {
                const int cell_index = iv * kUs + iu;
                const CellAccumulator& cell_acc = arr_tables[i_dir][iu][iv];
                TMatrixD wave(kSamples5ns, kLayers * kZSub);
                TVectorD vec_cell_count(kLayers * kZSub);
                for (int i_layer = 0; i_layer < kLayers; ++i_layer) {
                    for (int iz = 0; iz < kZSub; ++iz) {
                        const int column = i_layer * kZSub + iz;
                        const double denominator = cell_acc.denominator[i_layer][iz];
                        vec_cell_count(column) = static_cast<double>(cell_acc.sample_count[i_layer][iz]);
                        mat_cell_zbin_count(cell_index, column) =
                            static_cast<double>(cell_acc.sample_count[i_layer][iz]);
                        for (int i_sample = 0; i_sample < kSamples5ns; ++i_sample) {
                            wave(i_sample, column) = denominator > 0.
                                                  ? cell_acc.numerator(i_sample, column) / denominator
                                                  : 0.;
                        }
                    }
                }
                auto* dir_cell = dir_table->mkdir(TString::Format("cell_%d_%d", iu, iv));
                dir_cell->cd();
                wave.Write("wave5ns");
                vec_cell_count.Write("cell_zbin_count");
            }
        }
        dir_table->cd();
        mat_cell_zbin_count.Write("cell_zbin_count");
    }
    dir_data->cd();
    TParameter<Long64_t>("training_count", training_count).Write();
    if (file_out.TestBit(TFile::kWriteError)) {
        std::cerr << "无法完整保存单电子单读出条 z 子桶模板文件：" << output_file << '\n';
        return;
    }
    dir_data->cd();
    TNamed("template_status", "success").Write("", TObject::kOverwrite);
}
