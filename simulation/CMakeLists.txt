cmake_minimum_required(VERSION 3.12)
project(microtpc_simulation LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(ROOT REQUIRED COMPONENTS RIO Tree)
find_package(Garfield REQUIRED)

add_executable(microTPC_raw_AIinit microTPC_raw_AIinit.C)
target_link_libraries(microTPC_raw_AIinit PRIVATE Garfield::Garfield ROOT::RIO ROOT::Tree)

add_executable(template microTPCsample_AIinit.C)
add_executable(track microTPCsimulation_AIinit.C)
foreach(program template track)
    target_compile_options(${program} PRIVATE -O2)
    target_link_libraries(${program} PRIVATE Garfield::Garfield Garfield::GarfieldRandom
                          ROOT::RIO ROOT::Tree)
endforeach()

foreach(program microTPCsimulationtime microTPCsimulationxray microTPC_xray_AIinit experiment gas)
    add_executable(${program} tools/${program}.C)
    target_include_directories(${program} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(${program} PRIVATE ROOT::RIO ROOT::Tree)
    if(NOT program STREQUAL "microTPCsimulationtime")
        target_link_libraries(${program} PRIVATE Garfield::Garfield Garfield::GarfieldRandom)
    endif()
endforeach()
