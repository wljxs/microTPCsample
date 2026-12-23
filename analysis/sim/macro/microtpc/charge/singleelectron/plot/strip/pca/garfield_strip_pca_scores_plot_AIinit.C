// 读取各条已有协方差PCA验证得分，只画PC1–3的q与整次雪崩ne关系。
// 输入：同组27点训练PC、28点单位电子响应及27个验证score；使用25..675 ns，不重新训练或筛选。
// 【定义】q=score/(u^T*a)，a=sum_train(signal)/sum_train(ne)，不除事件ne，不减分母的残差均值。
// 显示ne为0..2000、q为-2000..2000；全部事件填入直方图，范围外进入上下溢出bin，不额外筛选。
// 三个PC共用坐标、分箱及事件数色标；在输出ROOT的scores目录保存画布、三个分母、样本数及来源。
#include "../../../../../../../pubilc/RootPlotUtils.h"
#include "../../../data/strip/garfield_strip_channels_AIinit.h"

#include <TH2D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include <array>
#include <iostream>


void garfield_strip_pca_scores_plot_AIinit(const char* pca_file, const char* output_file) {
    // ===== 1. 建立输出文件 =====
    gSystem->mkdir(gSystem->DirName(output_file), true);
    TFile file_out(output_file, "CREATE");
    if (file_out.IsZombie())
        return;
    auto* dir_data = file_out.mkdir("data", "", true)->mkdir("scores");
    auto* dir_plots = file_out.mkdir("plots", "", true)->mkdir("scores");
    // ===== 2. 读取已有得分、训练方向和单位电子响应 =====
    TFile file_in(pca_file, "READ");
    auto* t_events = file_in.Get<TTree>("data/validation_scores");
    auto* named_cal_path = file_in.Get<TNamed>("data/calibration_file");
    if (file_in.IsZombie() || !t_events || !named_cal_path) {
        std::cerr << "无法读取已有PCA得分或标定来源。\n";
        return;
    }
    TFile file_cal(named_cal_path->GetTitle(), "READ");
    if (file_cal.IsZombie())
        return;
    int channel_in = 0;
    int ne = 0;
    double vec_score[27]{};
    t_events->SetBranchStatus("*", 0);
    t_events->SetBranchStatus("channel", 1);
    t_events->SetBranchStatus("ne", 1);
    t_events->SetBranchStatus("score", 1);
    t_events->SetBranchAddress("channel", &channel_in);
    t_events->SetBranchAddress("ne", &ne);
    t_events->SetBranchAddress("score", vec_score);
    for (int i_chan = 0; i_chan < 8; ++i_chan) {
        const TString object_name = Form("channel%d", i_chan);
        const auto* mat_components = file_in.Get<TMatrixD>(Form("data/%s/training_components", object_name.Data()));
        const auto* vec_unit_response = file_cal.Get<TVectorD>(Form("data/channel%d/unit_ne_response", i_chan));
        if (!mat_components || !vec_unit_response)
            return;
        const TVectorD vec_response = vec_unit_response->GetSub(1, 27);
        // ===== 3. 计算三个分母，并逐事例相除 =====
        TVectorD vec_ref_score(3);
        for (int i_pc = 0; i_pc < 3; ++i_pc) {
            const TVectorD vec_direction(TMatrixDColumn_const(*mat_components, i_pc));
            vec_ref_score[i_pc] = vec_direction * vec_response;
            if (!std::isfinite(vec_ref_score[i_pc]) || vec_ref_score[i_pc] == 0.) {
                std::cerr << "单位电子响应投影为零或无效：" << object_name << " PC" << i_pc + 1 << '\n';
                return;
            }
        }
        std::vector<int> vec_ne;
        std::array<std::vector<double>, 3> arr_scores;
        for (Long64_t i_entry = 0; i_entry < t_events->GetEntries(); ++i_entry) {
            if (t_events->GetEntry(i_entry) <= 0) {
                std::cerr << "验证得分读取失败。\n";
                return;
            }
            if (channel_in != i_chan)
                continue;
            vec_ne.push_back(ne);
            for (int i_pc = 0; i_pc < 3; ++i_pc) {
                const double q = vec_score[i_pc] / vec_ref_score[i_pc];
                arr_scores[i_pc].push_back(q);
            }
        }
        if (vec_ne.empty()) {
            std::cerr << "没有验证事例：" << object_name << '\n';
            return;
        }
        // ===== 4. 前三个PC共用范围及色标，保存一张三联图 =====
        TH2D h2_density[3];
        double max_count = 1.;
        for (int i_pc = 0; i_pc < 3; ++i_pc) {
            h2_density[i_pc].SetName(Form("score_density_PC%d", i_pc + 1));
            h2_density[i_pc].SetTitle(Form("%s | PC%d response-normalized score;Avalanche electron count;q = score / (u^{T}a) [electron equivalent];Events per bin", GarfieldStrip::kLabels[i_chan], i_pc + 1));
            h2_density[i_pc].SetBins(60, 0., 2000., 101, -2000., 2000.);
            h2_density[i_pc].SetDirectory(nullptr);
            for (size_t i_evt = 0; i_evt < vec_ne.size(); ++i_evt)
                h2_density[i_pc].Fill(vec_ne[i_evt], arr_scores[i_pc][i_evt]);
            max_count = std::max(max_count, h2_density[i_pc].GetMaximum());
        }
        TCanvas c_scores("scoreVsNe_PC01_03", object_name, 2040, 650);
        c_scores.Divide(3, 1);
        for (int i_pc = 0; i_pc < 3; ++i_pc) {
            c_scores.cd(i_pc + 1)->SetLogz();
            h2_density[i_pc].SetMinimum(.5);
            h2_density[i_pc].SetMaximum(max_count);
            h2_density[i_pc].DrawCopy("COLZ");
        }
        c_scores.Modified();
        c_scores.Update();
        auto* dir_obj = dir_plots->mkdir(object_name);
        dir_obj->cd();
        c_scores.Write();
        dir_data->cd();
        vec_ref_score.Write(Form("unit_response_score_%s", object_name.Data()));
        TParameter<Long64_t>(Form("validation_count_%s", object_name.Data()), vec_ne.size()).Write();
    }
    t_events->ResetBranchAddresses();
    // ===== 5. 保存来源与定义 =====
    dir_data->cd();
    TNamed("strip_pca_file", pca_file).Write();
    TNamed("plot_range", "得分图横轴ne=0..2000，纵轴q=-2000..2000；60×101分箱。所有事例照常填入，范围外保留在上下溢出bin，验证计数及得分定义不变。").Write();
    TNamed("definition", "仅PC1–3；q=alpha/(u^T*a)，alpha为已有中心化残差score，a为同对象训练信号之和除以训练ne之和。分母不减残差均值，不再除事例ne；各对象独立，PC方向沿用训练约定。q为电子等效幅度，不是电子数重建；分母很小时比值放大，须结合原PCA方差贡献解读。").Write();
    file_out.Close();
    std::cout << "Saved PCA response-normalized scores: " << output_file << '\n';
}
