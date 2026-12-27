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
projects/          # 各周可执行示例 / Weekly demos
  W01_linear_algebra/   # W01. 线性代数基础
  W02_xxx/              # W02. （待定）
python/            # 验证脚本与可视化 / Verification & visualization
  
    W01/           # W01 对应 Python 脚本
    W02/
docs/              # 推导笔记与报告 / Derivations & reports
  derivations/
    W01-linear_algebra.md
include/           # 头文件库 / Header-only library
src/               # 公共实现 / Shared implementations
tests/             # 单元测试 / Unit tests
```

---

## 章节进度 / Chapter Progress

## 章节进度 / Chapter Progress

### W01. 线性代数基础 / Linear Algebra Foundations

编号对应关系：C++ 实现在 `projects/W01_linear_algebra/`，Python 参考在 `python/W01/`。

Each id maps C++ in `projects/W01_linear_algebra/` to Python in `python/W01/`.

| 课次 | C++ | Python | 主题 |
|------|-----|--------|------|
| L01 | [L01-vector_projection.cpp](projects/W01_linear_algebra/L01-vector_projection.cpp) | [L01-numpy_vector_projection.py](python/W01/L01-numpy_vector_projection.py) · [L01-sympy_vector_projection.py](python/W01/L01-sympy_vector_projection.py) | 向量与正交投影 / Vector and orthogonal projection |
| L02 | [L02-rank_numerical.cpp](projects/W01_linear_algebra/L02-rank_numerical.cpp) | [L02-numpy_rank_numerical.py](python/W01/L02-numpy_rank_numerical.py) · [L02-sympy_rank_subspaces.py](python/W01/L02-sympy_rank_subspaces.py) | 矩阵秩与子空间 / Matrix rank and subspaces |
| L03 | [L03-rref_and_four_subspaces.cpp](projects/W01_linear_algebra/L03-rref_and_four_subspaces.cpp) | [L03-numpy_rref_nullspace.py](python/W01/L03-numpy_rref_nullspace.py) · [L03-sympy_four_subspaces.py](python/W01/L03-sympy_four_subspaces.py) | 四大基本子空间 / Four fundamental subspaces |
| L04 | [L04-svd_four_subspaces.cpp](projects/W01_linear_algebra/L04-svd_four_subspaces.cpp) | [L04-numpy_svd_four_subspaces.py](python/W01/L04-numpy_svd_four_subspaces.py) · [L04-sympy_svd_orthogonality.py](python/W01/L04-sympy_svd_orthogonality.py) | SVD 与正交性 / SVD and orthogonality |
| L05 | [L05-basis_change.cpp](projects/W01_linear_algebra/L05-basis_change.cpp) | [L05-numpy_basis_coordinates.py](python/W01/L05-numpy_basis_coordinates.py) · [L05-sympy_rank_similarity.py](python/W01/L05-sympy_rank_similarity.py) | 基变换与相似变换 / Basis change and similarity |
| L06 | [L06-qr_gram_schmidt.cpp](projects/W01_linear_algebra/L06-qr_gram_schmidt.cpp) | [L06-numpy_gram_schmidt.py](python/W01/L06-numpy_gram_schmidt.py) · [L06-sympy_gram_schmidt.py](python/W01/L06-sympy_gram_schmidt.py) | Gram-Schmidt 与 QR / Gram-Schmidt and QR |
| L07 | [L07-least_squares.cpp](projects/W01_linear_algebra/L07-least_squares.cpp) | [L07-numpy_least_squares.py](python/W01/L07-numpy_least_squares.py) · [L07-sympy_projection_least_squares.py](python/W01/L07-sympy_projection_least_squares.py) | 投影与最小二乘 / Projection and least squares |
| L08 | — | — | 综合测试（待完成）/ Comprehensive test (pending) |

---

## IDE 配置 / IDE Setup

项目包含 `.vscode/settings.json`，配置好了 clangd。安装 VSCode 扩展 `llvm-vs-code-extensions.vscode-clangd` 后即可使用语义跳转、补全和 lint。如已安装 `ms-vscode.cpptools`，其 IntelliSense 已被禁用以避免冲突。

The project ships a `.vscode/settings.json` pre-configured for clangd. Install the `llvm-vs-code-extensions.vscode-clangd` extension to get semantic navigation, completion, and lint. If `ms-vscode.cpptools` is installed, its IntelliSense is disabled to avoid conflicts.
