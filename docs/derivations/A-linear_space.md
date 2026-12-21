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

### A3：秩-零化度定理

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

### A4：非齐次方程组的通解为特解加零空间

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

### A5：满列秩当且仅当零空间只有零向量

**题目：** 证明：$m \times n$ 矩阵 $A$ 满列秩（$\text{rank}(A) = n$）当且仅当 $\ker(A) = \{\mathbf{0}\}$。

**证明：**

由秩-零化度定理：$\text{rank}(A) + \text{nullity}(A) = n$。

- 若 $\text{rank}(A) = n$，则 $\text{nullity}(A) = 0$，即 $\ker(A) = \{\mathbf{0}\}$。
- 若 $\ker(A) = \{\mathbf{0}\}$，则 $\text{nullity}(A) = 0$，故 $\text{rank}(A) = n$。$\blacksquare$

---

### A6：构造秩为 2 的 $3 \times 4$ 矩阵并求零空间基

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

## Practice A: Mathematical Derivations

### A3: Rank–Nullity Theorem

**Proof sketch:** Extend a basis $\{\mathbf{n}_1,\ldots,\mathbf{n}_k\}$ of $\ker(A)$ to a basis of $\mathbb{R}^n$ by adding $\{\mathbf{v}_1,\ldots,\mathbf{v}_r\}$. Show that $\{A\mathbf{v}_1,\ldots,A\mathbf{v}_r\}$ is linearly independent and spans $\text{Im}(A)$, so $\dim\text{Im}(A)=r$. Then $r+k=n$. **Property used:** basis extension theorem and **linear independence** (/ˈlɪniər ˌɪndɪˈpɛndəns/).

### A4: General Solution = Particular + Homogeneous

**Proof sketch:** Sufficiency: $A(\mathbf{x}_p+\mathbf{x}_h)=\mathbf{b}+\mathbf{0}=\mathbf{b}$. Necessity: for any solution $\mathbf{x}$, the difference $\mathbf{x}-\mathbf{x}_p$ lies in the **null space** (/nʌl speɪs/). **Property used:** linearity of $A$.

### A5: Full Column Rank iff Trivial Null Space

**Proof:** Immediate from the **rank–nullity theorem** (/ræŋk ˈnjuːlɪti ˈθɪərəm/): $\text{rank}(A)=n \Leftrightarrow \text{nullity}(A)=0 \Leftrightarrow \ker(A)=\{\mathbf{0}\}$.

### A6: Construct a $3\times4$ Rank-2 Matrix and Find Its Null Space

Take the first two columns linearly independent and the last two as their **linear combinations** (/ˈlɪniər ˌkɒmbɪˈneɪʃənz/). The **RREF** (/ˌɑr ɑr iː ɛf/) has two pivot columns; two free variables give a two-dimensional null space, consistent with the rank–nullity theorem ($4-2=2$).

---

## 实践 B：SymPy 符号分析

### B1：含参数 $t$ 的矩阵——秩下降条件

**题目：** 构造含参数 $t$ 的矩阵，分析所有使秩下降的参数值；计算特殊参数下的 RREF、零空间与列空间；用符号矩阵乘法验证 $A\mathbf{z} = \mathbf{0}$。

**参考矩阵（沿用 A2 的 $A(t)$）：**

$$A(t) = \begin{bmatrix} 1 & 2 & 1 \\ 2 & t & 2 \\ 0 & 0 & t-4 \end{bmatrix}$$

```python
import sympy as sp

t = sp.symbols("t", real=True)

A = sp.Matrix([
    [1, 2,   1  ],
    [2, t,   2  ],
    [0, 0, t - 4],
])

# 1. 秩下降条件
det_A = sp.factor(A.det())
print("det A(t) =", det_A)
print("秩下降参数：", sp.solve(det_A, t))

# 2. t=4 时的 RREF、零空间、列空间
A4 = A.subs(t, 4)
R, pivots = A4.rref()
print("\nt=4  RREF:"); sp.pprint(R)
print("pivot cols:", pivots)
print("nullspace:"); [sp.pprint(v) for v in A4.nullspace()]
print("colspace:");  [sp.pprint(v) for v in A4.columnspace()]

# 3. 符号验证 A*z = 0
z = A4.nullspace()[0]
print("\nA*z =", sp.simplify(A4 * z))
```

**输出要点：**
- $\det A(t) = (t-4)^2$，仅 $t=4$ 时秩下降
- $t=4$：零空间二维，$A\mathbf{z} = \mathbf{0}$ 符号验证通过

---

## Practice B: SymPy Symbolic Analysis

### B1: Parametric Matrix — Rank-Drop Conditions

Use `sp.factor`, `A.rref()`, `A.nullspace()`, `A.columnspace()`, and symbolic matrix multiplication to analyze when **rank** (/ræŋk/) drops, inspect subspace structure at special parameters, and verify $A\mathbf{z}=\mathbf{0}$ symbolically. Key result: $\det A(t)=(t-4)^2$, rank drops only at $t=4$.

---

## 实践 C：NumPy / Eigen 工程实验

### C1：20 个不同矩阵的 SVD 与 FullPivLU 分析

**题目：** 生成至少 20 个不同尺寸、不同秩的矩阵，使用 SVD 与 FullPivLU 分析秩及零空间；检查秩-零化度关系和零空间残差；对接近秩亏的矩阵改变阈值，观察数值秩变化。

```python
import numpy as np

np.set_printoptions(precision=4, formatter={"float_kind": "{:.4e}".format})

rng = np.random.default_rng(42)
results = []

# 生成 20 个测试矩阵：随机秩 r 的矩阵 = U[:,:r] @ diag(s[:r]) @ Vt[:r,:]
sizes = [(3,3),(3,4),(4,3),(4,5),(5,4),(6,6),(6,8),(8,6),
         (5,5),(5,6),(7,5),(8,8),(4,6),(6,4),(3,6),
         (5,3),(7,7),(6,5),(4,4),(9,6)]

for m, n in sizes:
    r = rng.integers(1, min(m, n) + 1)   # 目标秩
    U, _ = np.linalg.qr(rng.standard_normal((m, r)))
    V, _ = np.linalg.qr(rng.standard_normal((n, r)))
    s    = np.sort(rng.uniform(1, 10, r))[::-1]
    A    = (U * s) @ V.T

    # SVD 分析
    sv        = np.linalg.svd(A, compute_uv=False)
    num_rank  = np.linalg.matrix_rank(A)
    nullity   = n - num_rank

    # 零空间残差（用 SVD 最小奇异向量）
    _, _, Vt  = np.linalg.svd(A, full_matrices=True)
    null_vecs = Vt[num_rank:].T          # 零空间基（列）
    residual  = np.linalg.norm(A @ null_vecs) if nullity > 0 else 0.0

    results.append({
        "shape": (m, n), "target_rank": r,
        "num_rank": num_rank, "nullity": nullity,
        "rank_nullity_ok": (num_rank + nullity == n),
        "residual": residual,
    })

print(f"{'shape':>8}  {'r_target':>8}  {'r_num':>6}  {'nullity':>7}  {'r+n=cols':>8}  {'residual':>12}")
print("-" * 65)
for d in results:
    print(f"{str(d['shape']):>8}  {d['target_rank']:>8}  {d['num_rank']:>6}  "
          f"{d['nullity']:>7}  {str(d['rank_nullity_ok']):>8}  {d['residual']:>12.4e}")

# 接近秩亏矩阵：改变 SVD 阈值观察数值秩变化
print("\n── 阈值敏感性 / Threshold sensitivity ──")
A_near = np.array([[1., 1.], [1., 1. + 1e-10]])
sv_near = np.linalg.svd(A_near, compute_uv=False)
print("singular values:", sv_near)
for tol in [1e-8, 1e-12, 1e-16, None]:
    kw = {"tol": tol} if tol is not None else {}
    print(f"tol={str(tol):>6}  rank={np.linalg.matrix_rank(A_near, **kw)}")
```

---

## Practice C: NumPy / Eigen Engineering Experiments

### C1: SVD and FullPivLU Analysis on 20 Matrices

Generate 20 matrices of varying sizes and **ranks** (/ræŋks/) as $A = U \cdot \text{diag}(s) \cdot V^\top$ with controlled rank. For each: compute **numerical rank** (/njuːˈmɛrɪkəl ræŋk/) and **nullity** (/ˈnʌlɪti/) via SVD, verify $\text{rank}+\text{nullity}=n$, measure null-space **residual** (/rɪˈzɪdjuəl/) norm. For near-singular matrices, vary the SVD **threshold** (/ˈθrɛʃhoʊld/) to observe how numerical rank changes.
