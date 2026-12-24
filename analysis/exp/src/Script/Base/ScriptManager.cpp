#include "Script/Base/ScriptManager.h"
#include "Detector/DetectorFactory.h"
#include "Script/Base/RawDataParser.h"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace {
// 统一解析配置中的相对路径：优先相对配置文件所在目录，若不存在则回退到当前工作目录（兼容旧配置）。
std::string ResolveConfigPath(const std::filesystem::path& configDir, const std::string& rawPath) {
    if (rawPath.empty()) return rawPath;
    std::filesystem::path src(rawPath);
    if (src.is_absolute()) return src.lexically_normal().string();
    std::filesystem::path fromConfig = (configDir / src).lexically_normal();
    if (std::filesystem::exists(fromConfig)) return fromConfig.string();
    if (std::filesystem::exists(src)) return src.lexically_normal().string();
    return fromConfig.string();
}
}  // namespace

ScriptManager::ScriptManager(const std::string& configFile, const std::string& rawDir,
                             const std::string& resultDir, const std::string& runID)
    : m_configFile(configFile), m_rawDir(rawDir), m_resultDir(resultDir), m_runID(runID) {
    // 构造输出目录
    m_outputDir = m_resultDir + "/" + m_runID + "/";
}

bool ScriptManager::Initialize(const std::string& scriptType) {
    std::cout << "\n========================================" << std::endl;
    std::cout << "Initializing BeamAnalysis" << std::endl;
    std::cout << "========================================" << std::endl;

    // 读取配置
    std::ifstream in(m_configFile);
    if (!in.is_open()) {
        std::cerr << "Cannot open config: " << m_configFile << std::endl;
        return false;
    }
    in >> m_config;

    // 统一将 deconvCommon、scripts[*].config 与 detectors[*].badStripsFile 中的外部输入路径解析为规范路径（优先相对配置文件目录）
    // 空值保持不变，以保留 trackFile 缺省回退 outputDir/TrackInfo.root 等原有语义；运行产物文件名不做改写。
    const std::filesystem::path configDir = std::filesystem::path(m_configFile).parent_path();
    auto resolveJsonPathKey = [&](json& obj, const char* key) {
        if (obj.is_object() && obj.contains(key) && obj[key].is_string()) {
            const std::string val = obj[key].get<std::string>();
            if (!val.empty()) obj[key] = ResolveConfigPath(configDir, val);
        }
    };
    if (m_config.contains("deconvCommon")) {
        auto& dc = m_config["deconvCommon"];
        resolveJsonPathKey(dc, "matrixFile");
        resolveJsonPathKey(dc, "crossingTemplateFile");
        resolveJsonPathKey(dc, "trackFile");
        resolveJsonPathKey(dc, "waveformCovFileX");
        resolveJsonPathKey(dc, "waveformCovFileY");
        resolveJsonPathKey(dc, "covMatrixFile");
    }
    if (m_config.contains("scripts") && m_config["scripts"].is_array()) {
        for (auto& scriptCfg : m_config["scripts"]) {
            if (scriptCfg.is_object() && scriptCfg.contains("config")) {
                auto& sc = scriptCfg["config"];
                resolveJsonPathKey(sc, "matrixFile");
                resolveJsonPathKey(sc, "crossingTemplateFile");
                resolveJsonPathKey(sc, "trackFile");
                resolveJsonPathKey(sc, "waveformCovFileX");
                resolveJsonPathKey(sc, "waveformCovFileY");
                resolveJsonPathKey(sc, "covMatrixFile");
            }
        }
    }
    if (m_config.contains("detectors") && m_config["detectors"].is_array()) {
        for (auto& detCfg : m_config["detectors"]) {
            resolveJsonPathKey(detCfg, "badStripsFile");
        }
    }

    if (!m_config.contains("detectors")) {
        std::cerr << "No detectors in config" << std::endl;
        return false;
    }

    // Auto-wire bad strip mask file if it already exists in this run output directory.
    // This avoids having to hardcode badStripsFile in every detector entry.
    try {
        const std::string defaultBadStripsFile = m_outputDir + "bad_strips.json";
        if (std::filesystem::exists(defaultBadStripsFile)) {
            bool injected = false;
            for (auto& detCfg : m_config["detectors"]) {
                if (!detCfg.is_object()) continue;
                if (!detCfg.contains("badStripsFile")) {
                    detCfg["badStripsFile"] = defaultBadStripsFile;
                    injected = true;
                }
            }
            if (injected) {
                std::cout << "[ScriptManager] Found bad strips JSON, injecting badStripsFile='"
                          << defaultBadStripsFile << "' into detector configs." << std::endl;
            }
        }
    } catch (...) {
        // keep initialization robust; missing mask is non-fatal
    }

    // 使用DetectorFactory创建探测器
    auto& factory = DetectorFactory::GetInstance();
    if (!factory.Initialize(m_config)) {
        std::cerr << "Failed to initialize DetectorFactory" << std::endl;
        return false;
    }

    // 构造原始数据文件路径
    std::string rawFile = m_rawDir + "/run" + m_runID + ".root";
    if (m_config.contains("rawFile")) {
        rawFile = ResolveConfigPath(configDir, m_config.at("rawFile").get<std::string>());
    }

    std::cout << "Config file: " << m_configFile << std::endl;
    std::cout << "Raw file   : " << rawFile << std::endl;
    std::cout << "Output dir : " << m_outputDir << std::endl;
    std::cout << "Run ID     : " << m_runID << std::endl;

    // 创建输出目录
    std::filesystem::create_directories(m_outputDir);

    // 初始化parser
    const bool useRawStripMapping = m_config.value("useRawStripMapping", false);
    std::cout << "Strip mapping: "
              << (useRawStripMapping ? "raw mm_strip" : "legacy DUT correction")
              << std::endl;
    std::string geometryMapFile;
    if (m_config.contains("geometryMapFile")) {
        geometryMapFile = ResolveConfigPath(configDir, m_config.at("geometryMapFile").get<std::string>());
    }
    m_parser = std::make_shared<RawDataParser>(rawFile, useRawStripMapping, geometryMapFile);
    if (!m_parser->Initialize()) {
        std::cerr << "Failed to initialize parser" << std::endl;
        return false;
    }

    if (m_config.contains("scripts")) {
        std::cout << "Loading custom scripts..." << std::endl;
        LoadScripts(m_config["scripts"], scriptType);
    }

    std::cout << "Initialization complete" << std::endl;

    return true;
}

void ScriptManager::LoadScripts(const json& scriptsConfig, const std::string& scriptType) {
    if (scriptsConfig.is_null() || !scriptsConfig.is_array()) {
        std::cout << "No scripts configuration found or invalid format." << std::endl;
        return;
    }

    m_scripts.clear();

    for (const auto& scriptConfig : scriptsConfig) {
        try {
            ScriptInfo info;

            // 读取必填字段
            if (!scriptConfig.contains("name") || !scriptConfig.contains("type")) {
                std::cerr << "Script configuration missing required fields (name or type). Skipping." << std::endl;
                continue;
            }

            info.name = scriptConfig["name"].get<std::string>();
            info.type = scriptConfig["type"].get<std::string>();
            if (!scriptType.empty() && info.type != scriptType) continue;

            // 显式选择脚本时，可以从同一份运行配置启动默认关闭的 Tracker。
            info.enabled = !scriptType.empty() || scriptConfig.value("enabled", true);
            info.config = scriptConfig.value("config", json::object());

            // 检查脚本类型是否已注册
            if (!ScriptFactory::Instance().IsRegistered(info.type)) {
                std::cerr << "Script type '" << info.type << "' (name: " << info.name
                          << ") is not registered. Skipping." << std::endl;
                continue;
            }

            // 创建脚本实例
            info.instance = ScriptFactory::Instance().CreateScript(info.type, info.config);
            if (info.instance) {
                // 注入资源
                info.instance->SetParser(m_parser);
                info.instance->SetConfig(m_config);
                info.instance->SetOutputDir(m_outputDir);

                // 验证配置
                if (!info.instance->Validate()) {
                    std::cerr << "Script '" << info.name << "' configuration validation failed. Skipping." << std::endl;
                    continue;
                }
            }

            std::cout << "Script loaded: " << info.name << " (type: " << info.type
                      << ", enabled: " << (info.enabled ? "yes" : "no") << ")" << std::endl;
            m_scripts.push_back(std::move(info));

        } catch (const std::exception& e) {
            std::cerr << "Error loading script: " << e.what() << std::endl;
        }
    }

    std::cout << "Total scripts loaded: " << m_scripts.size()
              << " (enabled: " << GetEnabledScriptCount() << ")" << std::endl;
}

std::vector<ScriptInfo> ScriptManager::GetEnabledScripts() const {
    std::vector<ScriptInfo> enabledScripts;

    for (const auto& script : m_scripts) {
        if (script.enabled) {
            enabledScripts.push_back(script);
        }
    }

    return enabledScripts;
}

bool ScriptManager::ExecuteScript(const std::string& name) {
    for (auto& script : m_scripts) {
        if (script.name == name) {
            if (!script.enabled) {
                std::cerr << "Script '" << name << "' is disabled." << std::endl;
                return false;
            }

            if (!script.instance) {
                std::cerr << "Script '" << name << "' instance is null." << std::endl;
                return false;
            }

            try {
                std::cout << "\n=== Executing Script: " << script.name << " ===" << std::endl;
                script.instance->Print();

                bool success = script.instance->Execute();

                if (success) {
                    std::cout << "=== Script '" << script.name << "' completed successfully ===" << std::endl;
                } else {
                    std::cerr << "=== Script '" << script.name << "' failed ===" << std::endl;
                }

                return success;

            } catch (const std::exception& e) {
                std::cerr << "Exception while executing script '" << name << "': "
                          << e.what() << std::endl;
                return false;
            }
        }
    }

    std::cerr << "Script '" << name << "' not found." << std::endl;
    return false;
}

int ScriptManager::ExecuteAllEnabled() {
    int successCount = 0;
    auto enabledScripts = GetEnabledScripts();

    std::cout << "\nExecuting " << enabledScripts.size() << " enabled script(s)..." << std::endl;

    for (const auto& script : enabledScripts) {
        if (ExecuteScript(script.name)) {
            successCount++;
        }
    }

    std::cout << "\nScript execution summary: " << successCount << "/"
              << enabledScripts.size() << " succeeded." << std::endl;

    return successCount;
}

size_t ScriptManager::GetEnabledScriptCount() const {
    size_t count = 0;
    for (const auto& script : m_scripts) {
        if (script.enabled) {
            count++;
        }
    }
    return count;
}
