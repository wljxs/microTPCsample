#include "Script/DeconvPlotScript_AIinit.h"

#include "Algorithm/Deconvolution/DeconvInit_AIinit.h"
#include "Algorithm/Deconvolution/DeconvResultPlots_AIinit.h"
#include "Script/Base/ScriptFactory.h"

#include <iostream>

void DeconvPlotScript_AIinit::LoadConfig(const json& config) {
  m_scriptConfig = config;
  m_configResolved = false;
}

void DeconvPlotScript_AIinit::ApplyMergedConfig() const {
  if (m_configResolved) return;
  const json merged = DeconvInit::MergeDeconvConfig(GetConfig(), m_scriptConfig);
  if (merged.contains("deconvFile")) {
    m_deconvFile = merged.value("deconvFile", m_deconvFile);
  } else {
    m_deconvFile = merged.value("inputFile", m_deconvFile);
  }
  if (merged.contains("analysisFile")) {
    m_analysisFile = merged.value("analysisFile", m_analysisFile);
  } else {
    m_analysisFile = merged.value("outputFile", m_analysisFile);
  }
  m_plotFile = merged.value("plotFile", m_plotFile);
  m_drawMaxEvents = merged.value("drawMaxEvents", m_drawMaxEvents);
  m_cuts.LoadFromJson(merged);
  m_configResolved = true;
}

bool DeconvPlotScript_AIinit::Validate() const {
  ApplyMergedConfig();
  if (m_drawMaxEvents < 0) {
    std::cerr << "DeconvPlotScript_AIinit: drawMaxEvents must be non-negative.\n";
    return false;
  }
  return true;
}

void DeconvPlotScript_AIinit::Print() const {
  ApplyMergedConfig();
  std::cout << "  DeconvPlotScript_AIinit Configuration:\n"
            << "  Analysis input: "
            << DeconvInit::ResolveOutputPath(GetOutputDir(), m_analysisFile)
            << '\n'
            << "  Deconv input: "
            << DeconvInit::ResolveOutputPath(GetOutputDir(), m_deconvFile)
            << '\n'
            << "  Plot output: "
            << DeconvInit::ResolveOutputPath(GetOutputDir(), m_plotFile) << '\n'
            << "  Maximum event displays: " << m_drawMaxEvents << '\n';
}

bool DeconvPlotScript_AIinit::Execute() {
  if (!Validate()) return false;
  const std::string analysisFile =
      DeconvInit::ResolveOutputPath(GetOutputDir(), m_analysisFile);
  const std::string deconvFile =
      DeconvInit::ResolveOutputPath(GetOutputDir(), m_deconvFile);
  const std::string plotFile =
      DeconvInit::ResolveOutputPath(GetOutputDir(), m_plotFile);
  return DrawDeconvAnalysisResults(analysisFile, deconvFile, plotFile,
                                   m_cuts.pitchwidth, m_drawMaxEvents);
}

REGISTER_SCRIPT("DeconvPlotScript_AIinit", DeconvPlotScript_AIinit);
