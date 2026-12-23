#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TList.h>
#include <TNamed.h>
#include <TPad.h>
#include <TString.h>
#include <TSystem.h>

#include <iostream>

// 输入为已有的Q—残差投影幅度画布；只重新排版，不重新拟合或改变统计量。
void garfield_charge_correlation_comparison_AIinit(const char* electronics_directory = "tau50ns/dt25ns")
{
    // ===== 1. 指定各条件的原始分析结果 =====
    const TString base_path = "result/sim/microtpc/charge/track/";
    struct Comparison {
        const char* name;
        const char* files[2];
        const char* labels[2];
    };
    const Comparison comparison_cases[] = {
        {"total_correlation_comparison",
         {"total/study/residual_integral/normal/tau50ns/dt25ns/total_waveform_residual_shape_quadratic.root",
          "total/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/total_waveform_residual_shape_quadratic.root"},
         {"Normal total, quadratic, Q >= 0", "Inclined X20 Y20 total, quadratic, Q >= 0"}},
        {"strip_correlation_comparison",
         {"strip/study/residual_integral/normal/tau50ns/dt25ns/individual_strip_shape.root",
          "strip/study/residual_integral/inclined_x20_y20/tau50ns/dt25ns/individual_strip_shape_quadratic_qmin200ne.root"},
         {"Normal individual strip, degree 5, Q >= 0", "Inclined X20 Y20 individual strip, quadratic, Q >= 200"}},
        {"normal_strip_qmin_comparison",
         {"strip/study/residual_integral/normal/tau50ns/dt25ns/individual_strip_shape_qmin200ne.root",
          "strip/study/residual_integral/normal/tau50ns/dt25ns/individual_strip_shape_qmin700ne.root"},
         {"Normal individual strip, degree 5, Q >= 200", "Normal individual strip, degree 5, Q >= 700"}}
    };

    // ===== 2. 在独立子pad中重画对象，避免嵌套同名pad在重读时重叠 =====
    TString directory_output = base_path + "study/residual_integral_comparison";
    if (TString(electronics_directory) != "tau50ns/dt25ns") directory_output += TString("/") + electronics_directory;
    gSystem->mkdir(directory_output, true);
    TFile file_output(directory_output + "/correlation_comparison.root", "RECREATE");
    if (file_output.IsZombie()) { std::cerr << "Cannot create comparison output\n"; return; }
    for (const auto& comparison_case : comparison_cases) {
        TCanvas c_comparison(comparison_case.name, comparison_case.name, 1600, 1000);
        c_comparison.Divide(2, 2);
        for (int i_row = 0; i_row < 2; ++i_row) {
            TString source_file = base_path + comparison_case.files[i_row];
            source_file.ReplaceAll("tau50ns/dt25ns", electronics_directory);
            TFile file_input(source_file, "READ");
            if (file_input.IsZombie()) { std::cerr << "Cannot open " << comparison_case.files[i_row] << '\n'; return; }
            auto* c_source = file_input.Get<TCanvas>("amplitude_vs_integral_charge");
            if (!c_source) { std::cerr << "Missing amplitude canvas\n"; return; }
            for (int i_dir = 0; i_dir < 2; ++i_dir) {
                const int i_panel = i_row * 2 + i_dir + 1;
                auto* pad_target = c_comparison.cd(i_panel);
                auto* pad_source = c_source->GetPad(i_dir + 1);
                pad_target->SetLeftMargin(pad_source->GetLeftMargin());
                pad_target->SetRightMargin(pad_source->GetRightMargin());
                pad_target->SetTopMargin(pad_source->GetTopMargin());
                pad_target->SetBottomMargin(pad_source->GetBottomMargin());
                // 直接复制图、拟合线、图例及参数框；坐标框和标题由目标pad重新生成。
                for (auto* link_item = pad_source->GetListOfPrimitives()->FirstLink(); link_item; link_item = link_item->Next()) {
                    auto* object_primitive = link_item->GetObject();
                    if (object_primitive->InheritsFrom("TFrame") || TString(object_primitive->GetName()) == "title") continue;
                    auto* copy_object = object_primitive->Clone();
                    if (auto* named_copy = dynamic_cast<TNamed*>(copy_object))
                        named_copy->SetName(Form("%s_panel%d_%s", comparison_case.name, i_panel, object_primitive->GetName()));
                    if (auto* g_copy = dynamic_cast<TGraph*>(copy_object))
                        g_copy->SetTitle(Form("%c | %s", 'X' + i_dir, comparison_case.labels[i_row]));
                    copy_object->SetBit(kCanDelete);
                    copy_object->Draw(link_item->GetOption());
                }
            }
        }
        // ===== 3. 只保存包含四个独立子图的总画布 =====
        c_comparison.Modified(); c_comparison.Update();
        file_output.cd(); c_comparison.Write();
    }
    TNamed("electronics_directory", electronics_directory).Write();
    TNamed("definition", "Four independent pads per canvas: top normal, bottom inclined or higher Qmin; left X, right Y. Objects copied from original descriptive fits with unique names; no nested pads, no refitting or charge correction.").Write();
}
