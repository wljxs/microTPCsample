#include "Script/Base/ScriptManager.h"
#include <filesystem>
#include <iostream>
#include <string>

void printUsage(const char* prog) {
    std::cout << "Usage: " << prog << " <run_id> <config_file> [script_type]" << std::endl;
    std::cout << "默认按配置顺序执行启用的脚本，也可以指定单个脚本类型。" << std::endl;
}

int main(int argc, char* argv[]) {
    if (argc != 3 && argc != 4) {
        printUsage(argv[0]);
        return 1;
    }

    std::string runID = argv[1];
    const std::string scriptType = argc == 4 ? argv[3] : "";
    std::filesystem::path configFile = argv[2];
    configFile = std::filesystem::absolute(configFile).lexically_normal();

    // 配置、原始数据和结果目录位于分析目录下；支持 config/ 下任意层级子目录。
    std::filesystem::path analysisDir = configFile.parent_path().parent_path();
    for (auto dir = configFile.parent_path(); !dir.empty() && dir != dir.root_path(); dir = dir.parent_path()) {
        if (dir.filename() == "config") {
            analysisDir = dir.parent_path();
            break;
        }
    }
    const std::string rawDir = (analysisDir.parent_path().parent_path() / "data" / "exp_raw").string();
    const std::string resultDir = (analysisDir / "result").string();

    try {
        // 创建ScriptManager，传入配置参数
        ScriptManager scriptManager(configFile.string(), rawDir, resultDir, runID);

        // 初始化资源
        if (!scriptManager.Initialize(scriptType)) {
            std::cerr << "Failed to initialize ScriptManager" << std::endl;
            return 1;
        }

        // 按配置顺序执行启用的分析。
        const auto enabledScripts = scriptManager.GetEnabledScripts();
        if (enabledScripts.empty()) {
            std::cerr << "No enabled scripts found." << std::endl;
            return 1;
        }
        for (const auto& script : enabledScripts) {
            if (!scriptManager.ExecuteScript(script.name)) {
                return 1;
            }
        }
    } catch (const std::exception& e) {
        std::cerr << "\nError: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}
