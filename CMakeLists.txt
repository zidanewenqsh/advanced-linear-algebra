cmake_minimum_required(VERSION 3.16)
project(advanced_linear_algebra LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# 查找 Eigen3
# Find Eigen3
find_package(Eigen3 REQUIRED NO_MODULE)

# ── A: 线性空间 / Linear Space ──────────────────────────────────────────────
file(GLOB A_SOURCES "projects/A_linear_space/*.cpp")
foreach(src ${A_SOURCES})
    get_filename_component(target_name ${src} NAME_WE)
    add_executable(${target_name} ${src})
    target_link_libraries(${target_name} PRIVATE Eigen3::Eigen)
endforeach()
