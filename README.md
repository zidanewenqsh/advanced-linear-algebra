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

`build/compile_commands.json` 会自动生成，供 clangd 使用。`build/compile_commands.json` is generated automatically for clangd.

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

编号对应关系：C++ 实现在 `projects/A_linear_space/`，Python 参考在 `python/reference/`，编号一致。

Each id maps C++ implementation in `projects/A_linear_space/` to Python reference in `python/reference/`.

| 编号 | C++ | Python | 主题 |
|------|-----|--------|------|
| 01 | [01-vector_projection.cpp](projects/A_linear_space/01-vector_projection.cpp) | [01-vector_projection.py](python/reference/01-vector_projection.py) · [01-vector_projection_symbolic.py](python/reference/01-vector_projection_symbolic.py) | 向量投影 / Vector projection |
| 02 | [02-rank_numerical.cpp](projects/A_linear_space/02-rank_numerical.cpp) | [02-rank_and_subspaces.py](python/reference/02-rank_and_subspaces.py) · [02-rank_numerical.py](python/reference/02-rank_numerical.py) | 秩与子空间 / Rank and subspaces |
| 03 | [03-rref_and_four_subspaces.cpp](projects/A_linear_space/03-rref_and_four_subspaces.cpp) | [03-rref_and_four_subspaces.py](python/reference/03-rref_and_four_subspaces.py) | 行化简与四个基本子空间 / RREF and four subspaces |
| 04 | [04-svd_four_subspaces.cpp](projects/A_linear_space/04-svd_four_subspaces.cpp) | [04-sympy_four_subspaces_orthogonality.py](python/reference/04-sympy_four_subspaces_orthogonality.py) · [04-numpy_svd_four_subspaces.py](python/reference/04-numpy_svd_four_subspaces.py) | SVD 四个基本子空间与正交性 / SVD four subspaces and orthogonality |
| 05 | [05-basis_change.cpp](projects/A_linear_space/05-basis_change.cpp) | [05-sympy_rank_similarity.py](python/reference/05-sympy_rank_similarity.py) · [05-numpy_basis_coordinates.py](python/reference/05-numpy_basis_coordinates.py) | 基变换与相似变换 / Basis change and similarity transformation |
| 06 | [06-qr_gram_schmidt.cpp](projects/A_linear_space/06-qr_gram_schmidt.cpp) | [06-sympy_gram_schmidt.py](python/reference/06-sympy_gram_schmidt.py) · [06-numpy_gram_schmidt.py](python/reference/06-numpy_gram_schmidt.py) | QR 分解与 Gram-Schmidt 正交化 / QR decomposition and Gram-Schmidt orthogonalization |
| 07 | [07-least_squares.cpp](projects/A_linear_space/07-least_squares.cpp) | [07-sympy_projection_least_squares.py](python/reference/07-sympy_projection_least_squares.py) · [07-numpy_least_squares.py](python/reference/07-numpy_least_squares.py) | 投影与最小二乘 / Projection and least squares |

---

## IDE 配置 / IDE Setup

项目包含 `.vscode/settings.json`，配置好了 clangd。安装 VSCode 扩展 `llvm-vs-code-extensions.vscode-clangd` 后即可使用语义跳转、补全和 lint。如已安装 `ms-vscode.cpptools`，其 IntelliSense 已被禁用以避免冲突。

The project ships a `.vscode/settings.json` pre-configured for clangd. Install the `llvm-vs-code-extensions.vscode-clangd` extension to get semantic navigation, completion, and lint. If `ms-vscode.cpptools` is installed, its IntelliSense is disabled to avoid conflicts.
