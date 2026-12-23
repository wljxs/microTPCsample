cmake_minimum_required(VERSION 3.14)
project(SimBeamAnalysisLib LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(ROOT REQUIRED)

set(LIB_SOURCES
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
    src/Algorithm/WaveformAnalysis.cpp
)

ROOT_GENERATE_DICTIONARY(BeamAnalysis_dict
    ${CMAKE_CURRENT_SOURCE_DIR}/include/Event/DataModel.h
    ${CMAKE_CURRENT_SOURCE_DIR}/../public/MicroTPCData.h
    MODULE BeamAnalysis
    LINKDEF ${CMAKE_CURRENT_SOURCE_DIR}/include/LinkDef.h
)

add_library(BeamAnalysisLib SHARED ${LIB_SOURCES} ${CMAKE_CURRENT_BINARY_DIR}/BeamAnalysis_dict.cxx)

target_include_directories(BeamAnalysisLib PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${CMAKE_CURRENT_SOURCE_DIR}/include/Algorithm
    ${CMAKE_CURRENT_SOURCE_DIR}/include/Detector
    ${CMAKE_CURRENT_SOURCE_DIR}/include/Event
    ${CMAKE_CURRENT_SOURCE_DIR}/../public
    ${ROOT_INCLUDE_DIRS}
)

target_link_libraries(BeamAnalysisLib
    ${ROOT_LIBRARIES}
    stdc++fs
)
