# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## 构建与运行 / Build & Run

```bash
# 配置（首次或修改 CMakeLists 后）
cmake -S . -B build

# 编译全部目标
cmake --build build

# 编译单个目标（文件名去掉 .cpp）
cmake --build build --target 01-vector_projection

# 运行
./build/01-vector_projection
```

Python 脚本直接用系统 Python 运行：

```bash
python python/reference/01-vector_projection.py
```

## 目录约定 / Layout Conventions

每个数学主题用三位一体的文件组，编号对齐：

| 编号 | 位置 | 用途 |
|------|------|------|
| `NN-name.cpp` | `projects/<章节>/` | C++ 数值实现，用 Eigen |
| `NN-numpy_name.py` | `python/reference/` | NumPy 数值验证 |
| `NN-sympy_name.py` | `python/reference/` | SymPy 符号推导（可选） |

文档推导和习题解答放在 `docs/derivations/<章节>.md`，每章一个文件，按课次编号「第1课」「第2课」……

章节目录：

- `A_linear_space` — 线性空间、基、秩、子空间
- `B_decompositions` — 矩阵分解
- `C_numerical_solver` — 数值求解器
- `D_nonlinear_optimization` — 非线性优化
- `E_geometry_robotics` — 几何与机器人
- `F_state_estimation` — 状态估计
- `G_final_system` — 综合系统

## CMakeLists 扩展规则

新增章节时照现有 `A` 块的模式追加一个 `foreach` 块：

```cmake
file(GLOB B_SOURCES "projects/B_decompositions/*.cpp")
foreach(src ${B_SOURCES})
    get_filename_component(target_name ${src} NAME_WE)
    add_executable(${target_name} ${src})
    target_link_libraries(${target_name} PRIVATE Eigen3::Eigen)
endforeach()
```

`projects/<章节>/` 下所有 `.cpp` 文件会自动以文件名（去扩展名）作为可执行目标名，无需手动逐一注册。

## 工作习惯

- 新增 `.cpp` 文件后，主动编译并运行，将输出结果反馈给用户。
- 新增题目或推导内容时，整理进 `docs/derivations/<章节>.md`，格式如下：
  - 课次标题：`## 第N课：主题`，每课下含 `### 1.`、`### 2.`、`### 3.` 三个小节（数学推导 / SymPy / NumPy·Eigen），小节数量视课程内容而定
  - 每个小节直接给出题目和完整解答，无需中英双语
  - 若有代码示例，只写 Python，代码块放在解答之后
- 提交前必须先检查 README.md 的章节进度表是否已更新，如有新增文件则先补充再提交。

## 依赖

- Eigen 通过 Homebrew 安装（`brew install eigen`），当前版本 5.x，`find_package(Eigen3 REQUIRED NO_MODULE)` 不加版本约束。
- clangd 配置在 `.vscode/settings.json`，`compile_commands.json` 由 CMake 自动生成于 `build/`。
