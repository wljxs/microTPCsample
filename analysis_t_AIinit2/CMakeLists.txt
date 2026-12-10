cmake_minimum_required(VERSION 3.14)
project(BeamAnalysisT LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

find_package(ROOT REQUIRED)
find_package(Eigen3 REQUIRED NO_MODULE)

# run334_t/run338_t：Tracker 径迹重建和逐条 NNLS 共用几何、波形和 ROOT 数据模型。
set(SOURCES
    src/Event/DetectorFrame.cpp
    src/Detector/Detector.cpp
    src/Detector/Planar.cpp
    src/Detector/Cylinder.cpp
    src/Detector/DetectorFactory.cpp
    src/Algorithm/AlgorithmFactory.cpp
    src/Algorithm/algorithms/WaveformProcessor.cpp
    src/Algorithm/algorithms/ClusterBuilder.cpp
    src/Algorithm/algorithms/ClusterReconstructor.cpp
    src/Algorithm/AnalysisUtils.cpp
    src/Algorithm/AnalysisPlotUtils.cpp
    src/Algorithm/Deconvolution/DeconvDelayCalibration.cpp
    src/Algorithm/Deconvolution/DeconvInit_AIinit.cpp
    src/Algorithm/Deconvolution/DeconvAlignment_AIinit.cpp
    src/Algorithm/Deconvolution/DeconvResultPlots_AIinit.cpp
    src/Algorithm/WaveformAnalysis.cpp
    src/Script/Base/RawDataParser.cpp
    src/Script/Base/ScriptFactory.cpp
    src/Script/Base/ScriptManager.cpp
    src/Script/TrackAnalysisScript.cpp
    src/Script/DeconvDelayScript_AIinit.cpp
    src/Script/DeconvNNLSScript_AIinit.cpp
    src/Script/DeconvAlignScript_AIinit.cpp
    src/Script/DeconvPlotScript_AIinit.cpp
    src/Script/MAPNNLS/TrackGuidedMAPNNLS_AIinit.cpp
)

set(INCLUDE_DIRS
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${CMAKE_CURRENT_SOURCE_DIR}/include/Algorithm
    ${CMAKE_CURRENT_SOURCE_DIR}/include/Detector
    ${CMAKE_CURRENT_SOURCE_DIR}/include/Event
    ${CMAKE_CURRENT_SOURCE_DIR}/include/Script
    ${ROOT_INCLUDE_DIRS}
    ${EIGEN3_INCLUDE_DIR}
)

add_executable(BeamAnalysis src/main.cpp ${SOURCES})
target_include_directories(BeamAnalysis PRIVATE ${INCLUDE_DIRS})
target_link_libraries(BeamAnalysis PRIVATE ${ROOT_LIBRARIES} stdc++fs)

ROOT_GENERATE_DICTIONARY(BeamAnalysis_dict
    ${CMAKE_CURRENT_SOURCE_DIR}/include/Event/DataModel.h
    MODULE BeamAnalysis
    LINKDEF ${CMAKE_CURRENT_SOURCE_DIR}/include/LinkDef.h)
