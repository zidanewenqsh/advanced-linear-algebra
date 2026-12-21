---
title: A 章节推导：线性空间
date: 2026-12-20
author: Claude Code
tags: [linear-algebra, linear-space, basis, proof]
---

# A 章节推导：线性空间

# Chapter A Derivations: Linear Space

---

## 任务 A1：独立证明基表示的唯一性

**题目：** 假设 $\{\mathbf{v}_1, \ldots, \mathbf{v}_k\}$ 是向量空间 $V$ 的一组基，证明：若

$$\mathbf{x} = \sum_{i=1}^{k} a_i \mathbf{v}_i = \sum_{i=1}^{k} b_i \mathbf{v}_i$$

则必然有 $a_i = b_i$，$\forall i$。

**要求：** 独立写出证明，并明确使用了基的哪个性质。

---

**证明：**

由两个表示相等，作差得：

$$\sum_{i=1}^{k} a_i \mathbf{v}_i - \sum_{i=1}^{k} b_i \mathbf{v}_i = \mathbf{0}$$

即

$$\sum_{i=1}^{k} (a_i - b_i)\, \mathbf{v}_i = \mathbf{0}$$

因为 $\{\mathbf{v}_1, \ldots, \mathbf{v}_k\}$ 是基，**基的定义要求其向量组线性无关**，即只有零系数才能使上式成立：

$$a_i - b_i = 0, \quad \forall i$$

因此 $a_i = b_i$，$\forall i$。$\blacksquare$

**使用的性质：** 基向量的**线性无关性**——线性无关向量组的零线性组合只有平凡解（所有系数均为零）。

---

## Task A1: Prove the Uniqueness of Basis Representation

**Problem:** Let $\{\mathbf{v}_1, \ldots, \mathbf{v}_k\}$ be a **basis** (/ˈbeɪsɪs/) of a vector space $V$. Prove: if

$$\mathbf{x} = \sum_{i=1}^{k} a_i \mathbf{v}_i = \sum_{i=1}^{k} b_i \mathbf{v}_i$$

then $a_i = b_i$ for all $i$.

**Requirement:** Write the proof independently and state which property of a basis is used.

---

**Proof:**

Subtracting the two **representations** (/ˌrɛprɪzɛnˈteɪʃənz/) gives:

$$\sum_{i=1}^{k} a_i \mathbf{v}_i - \sum_{i=1}^{k} b_i \mathbf{v}_i = \mathbf{0}$$

that is,

$$\sum_{i=1}^{k} (a_i - b_i)\, \mathbf{v}_i = \mathbf{0}$$

Because $\{\mathbf{v}_1, \ldots, \mathbf{v}_k\}$ is a basis, its vectors are **linearly independent** (/ˈlɪniərli ˌɪndɪˈpɛndənt/) — a zero **linear combination** (/ˈlɪniər ˌkɒmbɪˈneɪʃən/) of linearly independent vectors has only the trivial solution:

$$a_i - b_i = 0, \quad \forall i$$

Therefore $a_i = b_i$ for all $i$. $\blacksquare$

**Property used:** **Linear independence** (/ˈlɪniər ˌɪndɪˈpɛndəns/) of the basis vectors — the only solution to a zero linear combination of linearly independent vectors is the trivial one (all coefficients zero).

---

## 任务 A2：SymPy 符号秩分析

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

## Task A2: SymPy Symbolic Rank Analysis

**Problem:** For the matrix

$$A(t) = \begin{bmatrix} 1 & 2 & 1 \\ 2 & t & 2 \\ 0 & 0 & t-4 \end{bmatrix}$$

use SymPy to: (1) compute and factor $\det A(t)$; (2) find values of $t$ causing **rank** (/ræŋk/) drop; (3) compute the rank and **null space** (/nʌl speɪs/) basis at $t=4$ and $t=5$; (4) explain why a rank-deficient system admits non-zero parameter perturbations that leave the output unchanged.

**Key result:** $\det A(t) = (t-4)^2$, so rank drops only at $t=4$.

**Explanation for (4):** When $A$ is **rank-deficient** (/ræŋk dɪˈfɪʃənt/), its null space is non-trivial. Any null-space vector $\mathbf{n}$ satisfies $A\mathbf{n} = \mathbf{0}$, so the perturbation $\mathbf{x} \to \mathbf{x} + \alpha\mathbf{n}$ leaves $A\mathbf{x}$ unchanged. These are **unidentifiable directions** (/ʌnaɪˈdɛntɪfaɪəbl dəˈrɛkʃənz/) — parameter changes along the null space produce no observable effect on the output.

---

## 实践 A：数学推导

### A3：独立证明 Row(A) = N(A)^⊥

**题目：** 独立证明 $\text{Row}(A) = N(A)^\perp$

---

### A4：独立证明 Col(A) = N(A^T)^⊥

**题目：** 独立证明 $\text{Col}(A) = N(A^T)^\perp$

---

### A5：证明输入空间和输出空间的正交直和分解

**题目：** 证明输入空间和输出空间的正交直和分解

---

### A6：证明 N(A^T A) = N(A)

**题目：** 证明 $N(A^T A) = N(A)$

---

### A7：秩-零化度定理

**题目：** 独立证明秩-零化度定理：对 $m \times n$ 矩阵 $A$，

$$\text{rank}(A) + \text{nullity}(A) = n$$

**证明：**

设 $r = \text{rank}(A)$，$k = \text{nullity}(A) = \dim \ker(A)$。取零空间的一组基 $\{\mathbf{n}_1,\ldots,\mathbf{n}_k\}$，将其扩充为 $\mathbb{R}^n$ 的基：$\{\mathbf{n}_1,\ldots,\mathbf{n}_k,\mathbf{v}_1,\ldots,\mathbf{v}_r\}$。

对任意 $\mathbf{x} \in \mathbb{R}^n$，写

$$\mathbf{x} = \sum_{i=1}^k c_i \mathbf{n}_i + \sum_{j=1}^r d_j \mathbf{v}_j$$

则

$$A\mathbf{x} = \sum_{j=1}^r d_j A\mathbf{v}_j$$

故 $\text{Im}(A) = \text{span}\{A\mathbf{v}_1,\ldots,A\mathbf{v}_r\}$。

下证 $A\mathbf{v}_1,\ldots,A\mathbf{v}_r$ 线性无关：设 $\sum d_j A\mathbf{v}_j = \mathbf{0}$，则 $A\bigl(\sum d_j \mathbf{v}_j\bigr) = \mathbf{0}$，即 $\sum d_j \mathbf{v}_j \in \ker(A)$。由于 $\mathbf{n}_1,\ldots,\mathbf{n}_k$ 是零空间的基，存在 $e_i$ 使

$$\sum d_j \mathbf{v}_j = \sum e_i \mathbf{n}_i$$

由 $\{\mathbf{n}_1,\ldots,\mathbf{n}_k,\mathbf{v}_1,\ldots,\mathbf{v}_r\}$ 的线性无关性，所有系数均为零，特别地 $d_j = 0$。

因此 $\dim \text{Im}(A) = r = \text{rank}(A)$，从而

$$\text{rank}(A) + \text{nullity}(A) = r + k = n \qquad \blacksquare$$

**使用的性质：** 基的扩充定理；线性无关向量组的零线性组合只有平凡解。

---

### A8：非齐次方程组的通解为特解加零空间

**题目：** 证明：若 $A\mathbf{x} = \mathbf{b}$ 有解，则其通解为

$$\mathbf{x} = \mathbf{x}_p + \mathbf{x}_h, \quad \mathbf{x}_h \in \ker(A)$$

其中 $\mathbf{x}_p$ 是任意一个特解。

**证明：**

**（充分性）** 设 $\mathbf{x}_p$ 满足 $A\mathbf{x}_p = \mathbf{b}$，$\mathbf{x}_h \in \ker(A)$，则

$$A(\mathbf{x}_p + \mathbf{x}_h) = A\mathbf{x}_p + A\mathbf{x}_h = \mathbf{b} + \mathbf{0} = \mathbf{b}$$

故 $\mathbf{x}_p + \mathbf{x}_h$ 是解。

**（必要性）** 设 $\mathbf{x}$ 是 $A\mathbf{x} = \mathbf{b}$ 的任意解，令 $\mathbf{x}_h = \mathbf{x} - \mathbf{x}_p$，则

$$A\mathbf{x}_h = A\mathbf{x} - A\mathbf{x}_p = \mathbf{b} - \mathbf{b} = \mathbf{0}$$

故 $\mathbf{x}_h \in \ker(A)$，即 $\mathbf{x} = \mathbf{x}_p + \mathbf{x}_h$。$\blacksquare$

---

### A9：满列秩当且仅当零空间只有零向量

**题目：** 证明：$m \times n$ 矩阵 $A$ 满列秩（$\text{rank}(A) = n$）当且仅当 $\ker(A) = \{\mathbf{0}\}$。

**证明：**

由秩-零化度定理：$\text{rank}(A) + \text{nullity}(A) = n$。

- 若 $\text{rank}(A) = n$，则 $\text{nullity}(A) = 0$，即 $\ker(A) = \{\mathbf{0}\}$。
- 若 $\ker(A) = \{\mathbf{0}\}$，则 $\text{nullity}(A) = 0$，故 $\text{rank}(A) = n$。$\blacksquare$

---

### A10：构造秩为 2 的 $3 \times 4$ 矩阵并求零空间基

**题目：** 构造一个 $3 \times 4$、秩为 2 的矩阵，求其零空间基。

**构造：** 取前两列线性无关，后两列分别等于前两列的线性组合：

$$A = \begin{bmatrix} 1 & 0 & 1 & 2 \\ 0 & 1 & 1 & 3 \\ 0 & 0 & 0 & 0 \end{bmatrix}$$

此矩阵已是 RREF 形式，主元列为第 1、2 列，自由变量为 $x_3, x_4$。

令 $(x_3, x_4) = (1, 0)$：$x_1 = -1,\ x_2 = -1$，得 $\mathbf{n}_1 = [-1,-1,1,0]^\top$

令 $(x_3, x_4) = (0, 1)$：$x_1 = -2,\ x_2 = -3$，得 $\mathbf{n}_2 = [-2,-3,0,1]^\top$

零空间基为 $\{\mathbf{n}_1, \mathbf{n}_2\}$，维数为 $4 - 2 = 2$，与秩-零化度定理吻合。

```python
import sympy as sp

A = sp.Matrix([
    [1, 0, 1, 2],
    [0, 1, 1, 3],
    [0, 0, 0, 0],
])

print("rank:", A.rank())
print("nullspace basis:")
for v in A.nullspace():
    sp.pprint(v)
```

---

## 实践 B：SymPy 符号分析

### B1：手工求解一个 4×3 秩为 2 的距离的四个子空间

**题目：** 手工求解一个 $4 \times 3$ 秩为 2 的距离的四个子空间。

---

### B2：用 SymPy 验证所有基和维数

**题目：** 用 SymPy 验证所有基和维数。

---

### B3：使用符号积验证两对正交关系

**题目：** 使用符号积验证两对正交关系。

---

## 实践 C：NumPy / Eigen 工程实验

### C1：生成不同类型的矩阵并分析秩与秩距阵

**题目：** 生成满秩、秩亏、非方阵和秩为 1 的矩阵，使用 NumPy / Eigen 计算其秩与秩距阵。

---

### C2：通过完整 SVD 提取四个子空间的标准正交基

**题目：** 通过完整 SVD 提取四个子空间的标准正交基。

---

### C3：检查 AN = 0, A^T L = 0, R^T N = 0, C^T L = 0

**题目：** 检查 $AN = 0$, $A^T L = 0$, $R^T N = 0$, $C^T L = 0$。

---

### C4：改变奇异值阈值，观察接近零空间维数的变化

**题目：** 改变奇异值阈值，观察接近零空间维数的变化。

---

## Practice C: NumPy / Eigen Engineering Experiments

## Practice C: NumPy / Eigen Engineering Experiments

### C1: Generate Different Matrix Types and Analyze Rank

Generate **full-rank** (/fʊl ræŋk/), **rank-deficient** (/ræŋk dɪˈfɪʃənt/), **non-square** (/nɒn skuːər/), and **rank-1** (/ræŋk wʌn/) matrices; use NumPy / Eigen to compute their **rank** (/ræŋk/) and **rank profile** (/ræŋk ˈproʊfaɪl/).

---

### C2: Extract Orthonormal Bases of Four Subspaces via Complete SVD

Use **complete SVD** (/siː viː diː/) to extract **standard orthonormal bases** (/stændərd ˌɔrθəˈnɔrməl ˈbeɪsiːz/) of all four subspaces: column space, row space, null space, and left null space.

---

### C3: Verify AN = 0, A^T L = 0, R^T N = 0, C^T L = 0

Verify the **orthogonality relations** (/ˌɔrθəɡɒnəˈlɪti əˈreɪʃənz/): $AN = 0$, $A^T L = 0$, $R^T N = 0$, $C^T L = 0$, where $N, L, R, C$ are matrices whose columns form bases for the four subspaces.

---

### C4: Threshold Sensitivity — Near-Zero Null Space Dimension

Change the **singular value threshold** (/ˈsɪŋɡjələr vælju ˈθrɛʃhoʊld/) to observe how the **near-zero null space dimension** (/nɪr zoʊ ruːl speɪs ˈdɪmɛnʃən/) changes for ill-conditioned matrices.

---
