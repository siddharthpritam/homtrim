cmake_minimum_required(VERSION 3.12)
project(ht_trim_engine_v2 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")

add_executable(ht_trim
    src/main.cpp
    src/options.cpp
    src/graph.cpp
    src/filtered_flag_graph.cpp
    src/io.cpp
    src/trim_engine.cpp
    src/domination_oracle.cpp
    src/gudhi_collapse_mode.cpp
    src/lower_link.cpp
    src/homology_oracles.cpp
    src/homology_delay.cpp
    src/rank_sweep.cpp
    src/general_link.cpp
    src/general_homology.cpp
)

target_include_directories(ht_trim PRIVATE include third_party/gudhi_minimal third_party/boost_minimal)
