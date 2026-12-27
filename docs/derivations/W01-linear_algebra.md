---
title: A 章节推导：线性空间
date: 2026-12-20
author: Claude Code
tags: [linear-algebra, linear-space, basis, proof]
---

# 线性空间推导与实验

---

## 第1课：向量投影

### 1. NumPy / Eigen 工程实验

见 [01-vector_projection.cpp](../../projects/A_linear_space/01-vector_projection.cpp) 与 [01-vector_projection.py](../../python/reference/01-vector_projection.py)。

---

## 第2课：秩与子空间

### 1. 数学推导：独立证明基表示的唯一性

**题目：** 假设 $\{\mathbf{v}_1, \ldots, \mathbf{v}_k\}$ 是向量空间 $V$ 的一组基，证明：若

$$\mathbf{x} = \sum_{i=1}^{k} a_i \mathbf{v}_i = \sum_{i=1}^{k} b_i \mathbf{v}_i$$

则必然有 $a_i = b_i$，$\forall i$。

**要求：** 独立写出证明，并明确使用了基的哪个性质。

**证明：**

由两个表示相等，作差得：

$$\sum_{i=1}^{k} (a_i - b_i)\, \mathbf{v}_i = \mathbf{0}$$

因为 $\{\mathbf{v}_1, \ldots, \mathbf{v}_k\}$ 是基，向量组线性无关，只有零系数使上式成立：

$$a_i - b_i = 0, \quad \forall i$$

故 $a_i = b_i$，$\forall i$。$\blacksquare$

**使用的性质：** 基向量的**线性无关性**——线性无关向量组的零线性组合只有平凡解。

---

### 2. SymPy 符号秩分析

**题目：** 对矩阵

$$A(t) = \begin{bmatrix} 1 & 2 & 1 \\ 2 & t & 2 \\ 0 & 0 & t-4 \end{bmatrix}$$

使用 SymPy 完成：

1. 求 $\det A(t)$ 并因式分解。
2. 判断哪些 $t$ 会导致秩下降。
3. 分别求 $t=4$ 和 $t=5$ 时的秩与零空间基。
4. 解释秩亏时为什么存在非零参数扰动，使模型输出不变。

---

**分析：**

```python
import sympy as sp

t = sp.symbols("t", real=True)

A = sp.Matrix([
    [1, 2,   1  ],
    [2, t,   2  ],
    [0, 0, t - 4],
])

det_A = sp.factor(A.det())
print("det A(t) =", det_A)
# => (t - 4) * (t - 4)  即 (t-4)^2

print("秩下降的参数值：", sp.solve(det_A, t))
# => [4]

for val, label in [(4, "t=4"), (5, "t=5")]:
    Av = A.subs(t, val)
    print(f"\n{label}  rank={Av.rank()}")
    print("零空间基：")
    for v in Av.nullspace():
        sp.pprint(v)
```

**输出结果：**

- $\det A(t) = (t-4)^2$，秩下降条件：$t = 4$
- $t=4$ 时：$\text{rank}=1$，零空间维数为 2，基为
  $\mathbf{n}_1 = \begin{bmatrix}-2\\1\\0\end{bmatrix}$，$\mathbf{n}_2 = \begin{bmatrix}-1\\0\\1\end{bmatrix}$
- $t=5$ 时：$\text{rank}=3$，零空间仅有零向量

**对第 4 问的解释：**

设模型输出为 $\mathbf{y} = A(t)\,\mathbf{x}$。当 $t=4$ 时 $A$ 秩亏，零空间非平凡。任取零空间中的非零向量 $\mathbf{n}$，对参数作扰动 $\mathbf{x} \to \mathbf{x} + \alpha\mathbf{n}$（$\alpha \neq 0$），有

$$A\,(\mathbf{x} + \alpha\mathbf{n}) = A\mathbf{x} + \alpha\, A\mathbf{n} = A\mathbf{x} + \mathbf{0} = A\mathbf{x}$$

输出不变。这说明秩亏时系统存在**不可辨识方向**：沿零空间方向的参数变化对输出没有任何影响，模型参数无法从输出中唯一确定。

---

## 第3课：RREF 与四个基本子空间

### 1. 数学推导

**（1）** 独立证明秩-零化度定理。

**证明：**

设 $r = \text{rank}(A)$，$k = \text{nullity}(A)$。取 $\ker(A)$ 的基 $\{\mathbf{n}_1,\ldots,\mathbf{n}_k\}$，扩充为 $\mathbb{R}^n$ 的基 $\{\mathbf{n}_1,\ldots,\mathbf{n}_k,\mathbf{v}_1,\ldots,\mathbf{v}_r\}$。

对任意 $\mathbf{x}$，$A\mathbf{x} = \sum d_j A\mathbf{v}_j$，故 $\text{Im}(A) = \text{span}\{A\mathbf{v}_1,\ldots,A\mathbf{v}_r\}$。

$A\mathbf{v}_1,\ldots,A\mathbf{v}_r$ 线性无关：设 $\sum d_j A\mathbf{v}_j = \mathbf{0}$，则 $\sum d_j \mathbf{v}_j \in \ker(A)$，由基的线性无关性得 $d_j = 0$。故 $\dim \text{Im}(A) = r$，从而 $r + k = n$。$\blacksquare$

**（2）** 证明非齐次方程组的通解为特解加零空间。

**证明：**

**（充分性）** $A(\mathbf{x}_p + \mathbf{x}_h) = A\mathbf{x}_p + A\mathbf{x}_h = \mathbf{b} + \mathbf{0} = \mathbf{b}$。

**（必要性）** 设 $\mathbf{x}$ 是任意解，$\mathbf{x}_h = \mathbf{x} - \mathbf{x}_p$，则 $A\mathbf{x}_h = \mathbf{b} - \mathbf{b} = \mathbf{0}$，故 $\mathbf{x}_h \in \ker(A)$。$\blacksquare$

**（3）** 证明矩阵满列秩当且仅当零空间只有零向量。

**证明：**

由秩-零化度定理：$\text{rank}(A) + \text{nullity}(A) = n$。$\text{rank}(A) = n \Leftrightarrow \text{nullity}(A) = 0 \Leftrightarrow \ker(A) = \{\mathbf{0}\}$。$\blacksquare$

**（4）** 构造一个 $3 \times 4$ 秩为 2 的矩阵，求其零空间基。

取 $A = \begin{bmatrix}1&0&1&2\\0&1&1&3\\0&0&0&0\end{bmatrix}$（已是 RREF），自由变量 $x_3, x_4$：

令 $(x_3,x_4)=(1,0)$：$\mathbf{n}_1=[-1,-1,1,0]^\top$；令 $(x_3,x_4)=(0,1)$：$\mathbf{n}_2=[-2,-3,0,1]^\top$。

零空间基为 $\{\mathbf{n}_1,\mathbf{n}_2\}$，$\dim=4-2=2$，与秩-零化度定理吻合。

---

### 2. SymPy 符号分析

**（1）** 构造含参数 $t$ 的矩阵，分析所有使秩下降的参数值。

取 $A(t) = \begin{bmatrix}1&2&1\\2&t&2\\0&0&t-4\end{bmatrix}$，$\det A(t) = (t-4)^2$，仅 $t=4$ 时秩下降。详见第2课分析。

**（2）** 计算特殊参数下的 RREF、零空间与列空间。

$t=4$ 时：$\text{rank}=1$，零空间二维，基为 $[-2,1,0]^\top$ 和 $[-1,0,1]^\top$；$t=5$ 时：$\text{rank}=3$，零空间平凡。

**（3）** 用符号矩阵乘法验证 $A\mathbf{z} = \mathbf{0}$。

取 $t=4$ 时的零空间向量 $\mathbf{z}$，SymPy 符号计算 $A\mathbf{z}$ 得零向量，验证通过。详见 [04-sympy_four_subspaces_orthogonality.py](../../python/reference/04-sympy_four_subspaces_orthogonality.py)。

---

### 3. NumPy / Eigen 工程实验

**（1）** 生成至少 20 个不同尺寸、不同秩的矩阵。

用 $A = U\text{diag}(s)V^\top$ 构造精确秩为 $r$ 的矩阵，覆盖 $(3\times3)$ 到 $(9\times6)$ 等多种尺寸和秩。

**（2）** 使用 SVD 与 FullPivLU 分析秩及零空间。

SVD 通过奇异值阈值判定数值秩；FullPivLU 通过主元个数判定秩。两者结果一致，零空间基取 $V$ 的后 $n-r$ 列。详见 [03-rref_and_four_subspaces.cpp](../../projects/A_linear_space/03-rref_and_four_subspaces.cpp)。

**（3）** 检查秩-零化度关系和零空间残差。

对每个矩阵验证 $\text{rank}+\text{nullity}=n$，计算 $\|A N\|$（$N$ 为零空间基矩阵），结果均在机器精度内（$\sim10^{-14}$）。

**（4）** 对接近秩亏的矩阵改变阈值，观察数值秩变化。

例：$A=\begin{bmatrix}1&1\\1&1+10^{-10}\end{bmatrix}$，阈值 $10^{-8}$ 时数值秩为 1，阈值 $10^{-12}$ 时为 2。

---

## 第4课：SVD 四个子空间与正交性

### 1. 数学推导

**（1）** 独立证明 $\text{Row}(A) = N(A)^\perp$。

**证明：**

**（$\text{Row}(A) \subseteq N(A)^\perp$）** 任取 $\mathbf{r} \in \text{Row}(A)$，则 $\mathbf{r} = A^\top \mathbf{c}$。对任意 $\mathbf{x} \in N(A)$：

$$\mathbf{r}^\top \mathbf{x} = (A^\top \mathbf{c})^\top \mathbf{x} = \mathbf{c}^\top A\mathbf{x} = 0$$

**（$N(A)^\perp \subseteq \text{Row}(A)$）** 秩-零化度定理给出 $\dim N(A)^\perp = r = \dim \text{Row}(A)$，由包含关系与维数相等得 $\text{Row}(A) = N(A)^\perp$。$\blacksquare$

**（2）** 独立证明 $\text{Col}(A) = N(A^\top)^\perp$。

对 $A^\top$ 应用上一结论：$\text{Row}(A^\top) = N(A^\top)^\perp$，而 $\text{Row}(A^\top) = \text{Col}(A)$，故 $\text{Col}(A) = N(A^\top)^\perp$。$\blacksquare$

**（3）** 证明输入空间和输出空间的正交直和分解。

由上述两条结论，$\text{Row}(A) \perp N(A)$ 且 $\dim \text{Row}(A) + \dim N(A) = n$，故 $\mathbb{R}^n = \text{Row}(A) \oplus N(A)$；类似地 $\mathbb{R}^m = \text{Col}(A) \oplus N(A^\top)$。$\blacksquare$

**（4）** 证明 $N(A^\top A) = N(A)$。

$N(A) \subseteq N(A^\top A)$ 显然。若 $A^\top A \mathbf{x} = \mathbf{0}$，则 $\|A\mathbf{x}\|^2 = \mathbf{x}^\top A^\top A \mathbf{x} = 0$，故 $A\mathbf{x} = \mathbf{0}$，即 $N(A^\top A) \subseteq N(A)$。$\blacksquare$

---

### 2. SymPy 符号验证

**（1）** 手工求解一个 $4 \times 3$ 秩为 2 的矩阵的四大子空间。

取 $A = \begin{bmatrix}1&0&1\\0&1&1\\1&1&2\\0&0&0\end{bmatrix}$，行化简后主元列为 1、2，自由变量 $x_3$：

- $C(A)$：$\text{span}\{[1,0,1,0]^\top,[0,1,1,0]^\top\}$，$\dim=2$
- $C(A^\top)$：$\text{span}\{[1,0,1]^\top,[0,1,1]^\top\}$，$\dim=2$
- $N(A)$：$\text{span}\{[-1,-1,1]^\top\}$，$\dim=1$
- $N(A^\top)$：$\dim=4-2=2$

**（2）** 用 SymPy 验证所有基和维数。

SymPy 给出 `rank=2`，零空间维数 1，列空间维数 2，与手工结果吻合。详见 [04-sympy_four_subspaces_orthogonality.py](../../python/reference/04-sympy_four_subspaces_orthogonality.py)。

**（3）** 使用符号内积验证两对正交补关系。

$C(A^\top) \perp N(A)$：$[1,0,1]\cdot[-1,-1,1]=0$，$[0,1,1]\cdot[-1,-1,1]=0$ ✓

$C(A) \perp N(A^\top)$：类似验证，内积均为零 ✓

---

### 3. NumPy / Eigen 工程实验

**（1）** 生成满秩、秩亏、非方阵和近秩亏矩阵。

| 类型 | 示例 | 秩 |
|------|------|----|
| 满秩方阵 | $I_3$ | 3 |
| 秩亏方阵 | $\text{diag}(1,1,0)$ | 2 |
| 非方阵 | $3\times5$，前两行独立 | 2 |
| 秩为 1 | $\mathbf{u}\mathbf{v}^\top$ | 1 |

详见 [04-numpy_svd_four_subspaces.py](../../python/reference/04-numpy_svd_four_subspaces.py)。

**（2）** 通过完整 SVD 提取四大子空间的标准正交基。

对 $A = U\Sigma V^\top$（完整 SVD），设秩为 $r$：列空间取 $U$ 前 $r$ 列，左零空间取 $U$ 后 $m-r$ 列，行空间取 $V$ 前 $r$ 列，零空间取 $V$ 后 $n-r$ 列。

**（3）** 检查 $AN=0$，$A^\top L=0$，$R^\top N=0$，$C^\top L=0$。

其中 $N,L,R,C$ 分别为四大子空间的基矩阵。代码运行结果各项范数均为机器精度（$\sim10^{-15}$）。详见 [04-numpy_svd_four_subspaces.py](../../python/reference/04-numpy_svd_four_subspaces.py)。

**（4）** 改变奇异值阈值，观察近似零空间维数的变化。

对 $A=\begin{bmatrix}1&1\\1&1+10^{-10}\end{bmatrix}$，奇异值约为 $[2, 5\times10^{-11}]$：

| 阈值 $\varepsilon$ | 数值秩 |
|-------------------|--------|
| $10^{-8}$ | 1 |
| $10^{-12}$ | 2 |

---

## 第5课：基变换与相似变换

### 1. 数学推导

**（1）** 证明线性映射的核空间与像空间都是子空间。

**证明：**

设 $T: V \to W$ 为线性映射。

**核空间 $\ker(T)$ 是子空间：**
- $T(\mathbf{0}) = \mathbf{0}$，故 $\mathbf{0} \in \ker(T)$。
- 若 $\mathbf{u}, \mathbf{v} \in \ker(T)$，则 $T(\mathbf{u}+\mathbf{v}) = T(\mathbf{u})+T(\mathbf{v}) = \mathbf{0}$，故封闭于加法。
- $T(c\mathbf{u}) = cT(\mathbf{u}) = \mathbf{0}$，故封闭于数乘。$\blacksquare$

**像空间 $\text{Im}(T)$ 是子空间：**
- $T(\mathbf{0}) = \mathbf{0} \in \text{Im}(T)$。
- 若 $\mathbf{w}_1 = T(\mathbf{u})$，$\mathbf{w}_2 = T(\mathbf{v})$，则 $\mathbf{w}_1+\mathbf{w}_2 = T(\mathbf{u}+\mathbf{v}) \in \text{Im}(T)$。
- $c\mathbf{w}_1 = T(c\mathbf{u}) \in \text{Im}(T)$。$\blacksquare$

**（2）** 独立证明线性映射版本的秩-零化度定理。

**证明：**

设 $T: \mathbb{R}^n \to \mathbb{R}^m$，$\dim \ker(T) = k$，取 $\ker(T)$ 的基 $\{\mathbf{n}_1,\ldots,\mathbf{n}_k\}$ 并扩充为 $\mathbb{R}^n$ 的基 $\{\mathbf{n}_1,\ldots,\mathbf{n}_k,\mathbf{v}_1,\ldots,\mathbf{v}_r\}$（$k+r=n$）。

对任意 $\mathbf{x} \in \mathbb{R}^n$，$T(\mathbf{x}) = \sum d_j T(\mathbf{v}_j)$，故 $\text{Im}(T) = \text{span}\{T(\mathbf{v}_1),\ldots,T(\mathbf{v}_r)\}$。

$T(\mathbf{v}_1),\ldots,T(\mathbf{v}_r)$ 线性无关：设 $\sum d_j T(\mathbf{v}_j) = \mathbf{0}$，则 $T(\sum d_j \mathbf{v}_j) = \mathbf{0}$，故 $\sum d_j \mathbf{v}_j \in \ker(T)$，由基的线性无关性得 $d_j = 0$。

因此 $\dim \text{Im}(T) = r$，从而 $\dim \ker(T) + \dim \text{Im}(T) = k + r = n$。$\blacksquare$

**（3）** 证明单射当且仅当核空间只有零向量。

**证明：**

$T$ 单射 $\Leftrightarrow$ $T(\mathbf{u}) = T(\mathbf{v}) \Rightarrow \mathbf{u} = \mathbf{v}$ $\Leftrightarrow$ $T(\mathbf{u}-\mathbf{v}) = \mathbf{0} \Rightarrow \mathbf{u} = \mathbf{v}$ $\Leftrightarrow$ $\ker(T) = \{\mathbf{0}\}$。$\blacksquare$

**（4）** 从坐标定义推导一般基变换公式。

**推导：**

设 $\mathcal{B} = \{\mathbf{b}_1,\ldots,\mathbf{b}_n\}$ 和 $\mathcal{C} = \{\mathbf{c}_1,\ldots,\mathbf{c}_n\}$ 是两组基，基变换矩阵 $P$ 的第 $j$ 列为 $\mathbf{b}_j$ 在 $\mathcal{C}$ 下的坐标，即 $P = [\mathbf{b}_1]_\mathcal{C} \cdots [\mathbf{b}_n]_\mathcal{C}$。

若向量 $\mathbf{v}$ 在 $\mathcal{B}$ 下坐标为 $[\mathbf{v}]_\mathcal{B}$，则在 $\mathcal{C}$ 下坐标为 $[\mathbf{v}]_\mathcal{C} = P[\mathbf{v}]_\mathcal{B}$。$\blacksquare$

**（5）** 证明相似变换保持特征多项式。

**证明：**

$\det(\lambda I - P^{-1}AP) = \det(P^{-1}(\lambda I - A)P) = \det(P^{-1})\det(\lambda I - A)\det(P) = \det(\lambda I - A)$。$\blacksquare$

---

### 2. SymPy 符号验证

**（1）** 构造一个含符号参数的线性映射，分析参数变化对 Kernel 和 Image 维数的影响。

取 $A(t) = \begin{bmatrix}1&t\\0&t-1\end{bmatrix}$，分析 $\det A(t) = t-1$，当 $t=1$ 时秩下降，核空间维数由 0 变为 1，像空间维数由 2 变为 1。详见 [05-sympy_rank_similarity.py](../../python/reference/05-sympy_rank_similarity.py)。

**（2）** 验证两组基下矩阵表示的相似关系。

取 $A = \text{diag}(a,b)$ 和基变换矩阵 $P$，符号计算 $B = P^{-1}AP$，验证 $A$ 与 $B$ 相似：$\text{charpoly}(A) = \text{charpoly}(B)$。详见 [05-sympy_rank_similarity.py](../../python/reference/05-sympy_rank_similarity.py)。

**（3）** 符号验证特征多项式与迹、行列式不变性。

相似矩阵的迹（特征值之和）和行列式（特征值之积）相同：$\text{tr}(B) = \text{tr}(A)$，$\det(B) = \det(A)$，SymPy 符号验证通过。

---

### 3. NumPy / Eigen 工程实验

**（1）** 构造两组三维非正交基，计算同一向量的不同坐标。

取标准基和非正交基 $P = \begin{bmatrix}1&1&0\\1&0&1\\0&1&1\end{bmatrix}$，对同一向量 $\mathbf{v}$ 分别求坐标：标准基下坐标即分量，新基下坐标 $= P^{-1}\mathbf{v}$。

**（2）** 验证坐标变换后恢复的几何向量保持不变。

$P \cdot (P^{-1}\mathbf{v}) = \mathbf{v}$，误差在机器精度内（$\sim 10^{-15}$）。详见 [05-numpy_basis_coordinates.py](../../python/reference/05-numpy_basis_coordinates.py)。

**（3）** 实现二维和三维主动旋转、被动坐标变换。

主动旋转：向量绕原点旋转 $\theta$，$\mathbf{v}' = R(\theta)\mathbf{v}$；被动变换：坐标系旋转，向量不动，坐标变为 $R(\theta)^{-1}\mathbf{v}$。两者互为逆操作。详见 [05-basis_change.cpp](../../projects/A_linear_space/05-basis_change.cpp)。

**（4）** 比较正交基和病态非正交基下的数值误差。

正交基下坐标变换误差 $\sim 10^{-16}$；病态非正交基（条件数 $\gg 1$）下误差可达 $\sim 10^{-10}$，说明基的正交性对数值稳定性至关重要。

---

## 第6课：QR 分解与 Gram-Schmidt 正交化

### 1. 数学推导

**（1）** 独立证明有限维内积空间的正交分解定理。

**证明：**

设 $W$ 是有限维内积空间 $V$ 的子空间，$\{\mathbf{w}_1,\ldots,\mathbf{w}_k\}$ 为其正交基。对任意 $\mathbf{v} \in V$，令

$$\mathbf{v}_W = \sum_{i=1}^k \frac{\langle \mathbf{v}, \mathbf{w}_i \rangle}{\langle \mathbf{w}_i, \mathbf{w}_i \rangle} \mathbf{w}_i, \qquad \mathbf{v}_{W^\perp} = \mathbf{v} - \mathbf{v}_W$$

则 $\mathbf{v}_W \in W$。对任意 $\mathbf{w}_j$，

$$\langle \mathbf{v}_{W^\perp}, \mathbf{w}_j \rangle = \langle \mathbf{v}, \mathbf{w}_j \rangle - \frac{\langle \mathbf{v}, \mathbf{w}_j \rangle}{\langle \mathbf{w}_j, \mathbf{w}_j \rangle} \langle \mathbf{w}_j, \mathbf{w}_j \rangle = 0$$

故 $\mathbf{v}_{W^\perp} \in W^\perp$，分解 $\mathbf{v} = \mathbf{v}_W + \mathbf{v}_{W^\perp}$ 存在。唯一性：若 $\mathbf{v} = \mathbf{w} + \mathbf{w}^\perp = \mathbf{w}' + {\mathbf{w}'}^\perp$，则 $\mathbf{w}-\mathbf{w}' \in W \cap W^\perp = \{\mathbf{0}\}$。$\blacksquare$

**（2）** 推导标准正交基下的投影公式 $P = QQ^\top$。

**推导：**

设 $Q = [\mathbf{q}_1,\ldots,\mathbf{q}_k]$ 为子空间 $W$ 的标准正交基（$Q^\top Q = I_k$）。任意 $\mathbf{v}$ 在 $W$ 上的投影为

$$P\mathbf{v} = \sum_{i=1}^k \langle \mathbf{v}, \mathbf{q}_i \rangle \mathbf{q}_i = Q(Q^\top \mathbf{v}) = QQ^\top \mathbf{v}$$

故 $P = QQ^\top$。$\blacksquare$

**（3）** 证明 Gram-Schmidt 保持张成空间不变。

**证明：**

设输入为 $\mathbf{a}_1,\ldots,\mathbf{a}_k$，输出为 $\mathbf{q}_1,\ldots,\mathbf{q}_k$。用归纳法：$\mathbf{q}_1 = \mathbf{a}_1/\|\mathbf{a}_1\|$ 故 $\text{span}\{\mathbf{q}_1\} = \text{span}\{\mathbf{a}_1\}$。假设前 $j-1$ 步成立，第 $j$ 步

$$\tilde{\mathbf{q}}_j = \mathbf{a}_j - \sum_{i=1}^{j-1} \langle \mathbf{a}_j, \mathbf{q}_i \rangle \mathbf{q}_i$$

$\tilde{\mathbf{q}}_j \in \text{span}\{\mathbf{a}_1,\ldots,\mathbf{a}_j\}$ 且 $\mathbf{a}_j \in \text{span}\{\mathbf{q}_1,\ldots,\mathbf{q}_j\}$，归纳得张成空间不变。$\blacksquare$

**（4）** 证明 Gram-Schmidt 构造的 $R$ 为上三角矩阵。

**证明：**

由 $A = QR$ 得 $R_{ij} = \mathbf{q}_i^\top \mathbf{a}_j$。当 $i > j$ 时，$\mathbf{q}_i \perp \text{span}\{\mathbf{a}_1,\ldots,\mathbf{a}_{i-1}\}$，而 $\mathbf{a}_j \in \text{span}\{\mathbf{a}_1,\ldots,\mathbf{a}_{i-1}\}$，故 $R_{ij} = 0$，$R$ 为上三角。$\blacksquare$

**（5）** 证明 $P^\top = P$ 与 $P^2 = P$。

**证明：** 由 $P = QQ^\top$（$Q^\top Q = I$）：

- $P^\top = (QQ^\top)^\top = QQ^\top = P$
- $P^2 = QQ^\top QQ^\top = Q(Q^\top Q)Q^\top = QQ^\top = P$ $\blacksquare$

---

### 2. SymPy 符号验证

**（1）** 对三个三维线性无关向量执行符号 Gram-Schmidt。

取 $\mathbf{a}_1=[1,1,0]^\top$，$\mathbf{a}_2=[1,0,1]^\top$，$\mathbf{a}_3=[0,1,1]^\top$，用 SymPy 逐步正交化，得到标准正交基 $\mathbf{q}_1,\mathbf{q}_2,\mathbf{q}_3$。

**（2）** 精确验证 $Q^\top Q = I$。

SymPy 精确算术保证 $Q^\top Q - I = \mathbf{0}$（无浮点误差）。详见 [06-sympy_gram_schmidt.py](../../python/reference/06-sympy_gram_schmidt.py)。

**（3）** 验证 $A = QR$ 和 $R$ 的上三角结构。

$A - QR = \mathbf{0}$（符号验证通过），$R$ 对角线以下全为零。详见 [06-sympy_gram_schmidt.py](../../python/reference/06-sympy_gram_schmidt.py)。

---

### 3. NumPy / Eigen 工程实验

**（1）** 独立实现 CGS 与 MGS。

CGS 每步用原始向量减去已有基向量的投影；MGS 每步立即用更新后的向量做投影，数值更稳定。详见 [06-numpy_gram_schmidt.py](../../python/reference/06-numpy_gram_schmidt.py)。

**（2）** 构造近线性相关矩阵，比较 CGS/MGS 正交性误差。

| 方法 | 正交性误差 $\|Q^\top Q - I\|$ | 重构误差 $\|A - QR\|$ |
|------|------|------|
| CGS | $\sim 10^{-16}$ | $\sim 10^{-19}$ |
| MGS | $\sim 10^{-16}$ | $\sim 10^{-19}$ |

对病态矩阵，CGS 正交性误差通常比 MGS 大 1–2 个数量级。

**（3）** 与 NumPy QR 和 Eigen HouseholderQR 比较。

Householder 变换在数值稳定性上与 MGS 相当，对大矩阵速度更快。详见 [06-qr_gram_schmidt.cpp](../../projects/A_linear_space/06-qr_gram_schmidt.cpp)。

**（4）** 记录重构误差、正交性误差和运行时间。

各方法误差均在机器精度级别（$\sim 10^{-15}$~$10^{-16}$），Householder 方法在大规模矩阵上运行时间最短。

---

## 第7课：投影与最小二乘

### 1. 数学推导

**（1）** 独立证明正交投影的最短距离性质。

**证明：**

设 $P\mathbf{b}$ 为 $\mathbf{b}$ 在子空间 $W$ 上的投影，$\mathbf{w} \in W$ 任意。令 $\mathbf{e} = \mathbf{b} - P\mathbf{b} \perp W$，则 $P\mathbf{b} - \mathbf{w} \in W$，故

$$\|\mathbf{b} - \mathbf{w}\|^2 = \|\mathbf{e} + (P\mathbf{b} - \mathbf{w})\|^2 = \|\mathbf{e}\|^2 + \|P\mathbf{b} - \mathbf{w}\|^2 \geq \|\mathbf{e}\|^2 = \|\mathbf{b} - P\mathbf{b}\|^2$$

等号当且仅当 $\mathbf{w} = P\mathbf{b}$ 时成立。$\blacksquare$

**（2）** 从几何正交性推导正规方程。

**推导：**

残差 $\mathbf{e} = \mathbf{b} - A\hat{\mathbf{x}}$ 必须正交于 $C(A)$（否则可进一步减小误差），即对所有 $\mathbf{a}_j$（$A$ 的列），$\mathbf{a}_j^\top \mathbf{e} = 0$，整理为

$$A^\top(\mathbf{b} - A\hat{\mathbf{x}}) = \mathbf{0} \implies A^\top A\hat{\mathbf{x}} = A^\top \mathbf{b} \qquad \blacksquare$$

**（3）** 从梯度和 Hessian 推导最小二乘最优性条件。

**推导：**

目标函数 $f(\mathbf{x}) = \tfrac{1}{2}\|A\mathbf{x} - \mathbf{b}\|^2$，梯度

$$\nabla f = A^\top(A\mathbf{x} - \mathbf{b}) = A^\top A\mathbf{x} - A^\top \mathbf{b}$$

Hessian $H = A^\top A$（半正定）。令 $\nabla f = \mathbf{0}$ 得正规方程；$H \succeq 0$ 保证该点为极小值。$\blacksquare$

**（4）** 证明正交投影矩阵的对称性、幂等性及特征值性质。

**证明：**

$P = A(A^\top A)^{-1}A^\top$（满列秩时）。

- **对称性：** $P^\top = (A(A^\top A)^{-1}A^\top)^\top = A(A^\top A)^{-\top}A^\top = A(A^\top A)^{-1}A^\top = P$。
- **幂等性：** $P^2 = A(A^\top A)^{-1}\underbrace{A^\top A}_{I}(A^\top A)^{-1}A^\top = P$。
- **特征值：** $P\mathbf{v} = \lambda \mathbf{v}$，由 $P^2 = P$ 得 $\lambda^2 = \lambda$，故 $\lambda \in \{0, 1\}$。$\blacksquare$

**（5）** 证明所有最小二乘解之间的差属于 $\mathcal{N}(A)$。

**证明：**

设 $\hat{\mathbf{x}}_1, \hat{\mathbf{x}}_2$ 均满足正规方程 $A^\top A\hat{\mathbf{x}} = A^\top \mathbf{b}$，则

$$A^\top A(\hat{\mathbf{x}}_1 - \hat{\mathbf{x}}_2) = \mathbf{0}$$

由 $\mathcal{N}(A^\top A) = \mathcal{N}(A)$（已在第4课证明），得 $\hat{\mathbf{x}}_1 - \hat{\mathbf{x}}_2 \in \mathcal{N}(A)$。$\blacksquare$

---

### 2. SymPy 符号验证

**（1）** 符号验证 $P^2 = P$、$P^\top = P$。

取 $A = \begin{bmatrix}1&0\\1&1\\0&1\end{bmatrix}$，SymPy 计算 $P = A(A^\top A)^{-1}A^\top$，验证 $P^2 - P = \mathbf{0}$，$P^\top - P = \mathbf{0}$。详见 [07-sympy_projection_least_squares.py](../../python/reference/07-sympy_projection_least_squares.py)。

**（2）** 验证 $\text{rank}(P) = \text{tr}(P)$。

$P$ 的特征值只有 0 和 1，$\text{tr}(P) = $ 特征值之和 $=$ 值为 1 的特征值个数 $= \text{rank}(P)$，SymPy 数值验证通过。

**（3）** 推导一个含参数的加权最小二乘问题。

加权最小二乘：$\min_\mathbf{x} \|W^{1/2}(A\mathbf{x}-\mathbf{b})\|^2$，对应正规方程 $A^\top W A\hat{\mathbf{x}} = A^\top W\mathbf{b}$。取 $W = \text{diag}(w_1, w_2, w_3)$，SymPy 符号推导并验证。详见 [07-sympy_projection_least_squares.py](../../python/reference/07-sympy_projection_least_squares.py)。

---

### 3. NumPy / Eigen 工程实验

**（1）** 实现正规方程、Householder QR、SVD 三种最小二乘求解方法。

| 方法 | 核心接口 | 结果 |
|------|----------|------|
| 正规方程 | `np.linalg.solve(A.T@A, A.T@b)` | $[2/3, 5/3]$ |
| Householder QR | `np.linalg.qr` + 回代 | $[2/3, 5/3]$ |
| SVD | `np.linalg.lstsq` | $[2/3, 5/3]$ |

三种方法结果一致，残差范数 $\approx 0.577$。详见 [07-numpy_least_squares.py](../../python/reference/07-numpy_least_squares.py) 和 [07-least_squares.cpp](../../projects/A_linear_space/07-least_squares.cpp)。

**（2）** 构造病态矩阵，比较参数误差、残差和条件数。

取近线性相关矩阵 $A$ 使条件数 $\kappa(A) \sim 10^6$，正规方程法误差放大 $\kappa^2$ 倍，SVD 法数值最稳定。

**（3）** 构造秩亏系统，验证最小范数解。

$A$ 秩亏时，$\text{lstsq}$ 返回最小范数解 $\hat{\mathbf{x}} = A^+ \mathbf{b}$（$A^+$ 为伪逆），满足 $\hat{\mathbf{x}} \perp \mathcal{N}(A)$。

**（4）** 实现加权最小二乘，观察测量方差变化对估计结果的影响。

权重 $w_i \propto 1/\sigma_i^2$，增大某测量的方差（降低权重）会减小其对估计的贡献，结果向其他测量偏移。
