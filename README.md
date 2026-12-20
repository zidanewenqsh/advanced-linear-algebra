# Advanced Linear Algebra

线性代数进阶练习项目，用 C++17 + Eigen 实现核心算法，配套 Python 做验证与可视化。

A hands-on project for advanced linear algebra, implementing core algorithms in C++17 with Eigen, and using Python for verification and visualization.

---

## 环境依赖 / Requirements

| 工具 | 版本 |
|------|------|
| CMake | ≥ 3.16 |
| C++ 编译器 | AppleClang 17 / GCC 13+ / MSVC 2022 |
| Eigen | 3.x（Homebrew: `brew install eigen`）|
| Python | 3.10+（可选，用于验证脚本）|
| clangd | 17+（IDE 语义补全）|

---

## 编译 / Build

```bash
cmake -S . -B build
cmake --build build
```

`build/compile_commands.json` 会自动生成，供 clangd 使用。

```bash
cmake -S . -B build
cmake --build build
```

`build/compile_commands.json` is generated automatically for clangd.

---

## 目录结构 / Project Layout

```
projects/          # 各章节可执行示例 / Chapter demos
  A_linear_space/  # A. 线性空间
  B_decompositions/
  C_numerical_solver/
  D_nonlinear_optimization/
  E_geometry_robotics/
  F_state_estimation/
  G_final_system/
include/           # 头文件库 / Header-only library
src/               # 公共实现 / Shared implementations
tests/             # 单元测试 / Unit tests
benchmarks/        # 性能基准 / Benchmarks
python/            # 验证脚本与可视化 / Verification & visualization
datasets/          # 测试数据集 / Test datasets
docs/              # 推导笔记与报告 / Derivations & reports
```

---

## 章节进度 / Chapter Progress

### A. 线性空间 / Linear Space

| 编号 | 文件 | 主题 |
|------|------|------|
| 01 | [01-vector_projection.cpp](projects/A_linear_space/01-vector_projection.cpp) | 向量在直线上的投影 / Vector projection onto a line |

编号 `01` 同时对应三份对照实现：

The id `01` corresponds to three companion implementations:

| 文件 | 作用 |
|------|------|
| [01-vector_projection.cpp](projects/A_linear_space/01-vector_projection.cpp) | C++ 数值实现 / C++ numerical implementation |
| [01-vector_projection.py](python/reference/01-vector_projection.py) | NumPy 数值验证 / NumPy verification |
| [01-vector_projection_symbolic.py](python/reference/01-vector_projection_symbolic.py) | SymPy 符号推导 / SymPy symbolic derivation |

---

## IDE 配置 / IDE Setup

项目包含 `.vscode/settings.json`，配置好了 clangd。安装 VSCode 扩展 `llvm-vs-code-extensions.vscode-clangd` 后即可使用语义跳转、补全和 lint。如已安装 `ms-vscode.cpptools`，其 IntelliSense 已被禁用以避免冲突。

The project ships a `.vscode/settings.json` pre-configured for clangd. Install the `llvm-vs-code-extensions.vscode-clangd` extension to get semantic navigation, completion, and lint. If `ms-vscode.cpptools` is installed, its IntelliSense is disabled to avoid conflicts.
