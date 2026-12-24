cmake_minimum_required(VERSION 3.14)
project(MicroTPCExp LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

find_package(ROOT REQUIRED)
find_package(Eigen3 REQUIRED NO_MODULE)

add_library(exp_public SHARED
    public/io/exp_config_AIinit.cpp
    public/io/raw_data_parser_AIinit.cpp
    public/waveform/waveform_AIinit.cpp
    public/solver/analysis_utils_AIinit.cpp
    public/solver/deconv_common_AIinit.cpp
    public/solver/crossing_template_AIinit.cpp
    public/alignment/deconv_alignment_AIinit.cpp
    public/statistics/gaussian_fit_AIinit.cpp
    public/plot/plot_utils_AIinit.cpp
)

target_include_directories(exp_public PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/public
    ${ROOT_INCLUDE_DIRS}
    ${EIGEN3_INCLUDE_DIR}
)
target_link_libraries(exp_public PUBLIC ${ROOT_LIBRARIES} stdc++fs)

ROOT_GENERATE_DICTIONARY(exp_dict
    ${CMAKE_CURRENT_SOURCE_DIR}/public/model/data_model_AIinit.h
    MODULE exp_public
    LINKDEF ${CMAKE_CURRENT_SOURCE_DIR}/public/model/link_def_AIinit.h)

function(add_exp_tool target_name source_file)
    add_executable(${target_name} ${source_file})
    target_link_libraries(${target_name} PRIVATE exp_public)
endfunction()

add_exp_tool(exp_tracker  data/prepare/tracker_AIinit.cpp)
add_exp_tool(exp_delay    data/prepare/delay_AIinit.cpp)
add_exp_tool(exp_nnls     data/deconv/nnls_AIinit.cpp)
add_exp_tool(exp_path_seg data/deconv/path_seg_AIinit.cpp)
add_exp_tool(exp_align    data/reconstruction/align_AIinit.cpp)
add_exp_tool(exp_track    data/reconstruction/track_AIinit.cpp)
add_exp_tool(exp_plot     plot/plot_deconv_AIinit.cpp)
