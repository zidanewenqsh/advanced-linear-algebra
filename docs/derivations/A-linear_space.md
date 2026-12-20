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
