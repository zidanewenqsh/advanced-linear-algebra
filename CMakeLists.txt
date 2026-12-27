cmake_minimum_required(VERSION 3.16)
project(advanced_linear_algebra LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# 导出编译数据库供 clangd 使用
# Export compile commands for clangd
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# 查找 Eigen3
# Find Eigen3
find_package(Eigen3 REQUIRED NO_MODULE)

# ── W01: 线性代数基础 / Linear Algebra Foundations ─────────────────────────
file(GLOB W01_SOURCES "projects/W01_linear_algebra/*.cpp")
foreach(src ${W01_SOURCES})
    get_filename_component(target_name ${src} NAME_WE)
    add_executable(${target_name} ${src})
    target_link_libraries(${target_name} PRIVATE Eigen3::Eigen)
endforeach()
