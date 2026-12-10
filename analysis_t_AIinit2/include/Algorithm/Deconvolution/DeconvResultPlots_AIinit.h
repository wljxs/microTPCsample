#pragma once

#include <string>

// 读取主分析生成的 ROOT 结果并把诊断画布写入独立 plotFile，不修改分析结果文件。
// stripPitch 为 X/Y 条间距 [mm]；drawMaxEvents 为最大事件图数量，0 表示只绘制汇总画布。
bool DrawDeconvAnalysisResults(const std::string& analysisFile,
                               const std::string& deconvFile,
                               const std::string& plotFile,
                               const double (&stripPitch)[2],
                               int drawMaxEvents);
