import sympy as sp

# ── 第一部分：列相关矩阵的秩与子空间 ──────────────────────────────────────────
# Part 1: Rank and subspaces of a column-dependent matrix

v1 = sp.Matrix([1, 2, 3])
v2 = sp.Matrix([2, 4, 6])   # v2 = 2*v1，线性相关 / linearly dependent
v3 = sp.Matrix([0, 1, 1])

A = sp.Matrix.hstack(v1, v2, v3)

print("=" * 40)
print("矩阵 A / Matrix A:")
sp.pprint(A)

print("\nrank(A) =", A.rank())

print("\n零空间基 / Null space basis:")
for v in A.nullspace():
    sp.pprint(v)

print("\n列空间基 / Column space basis:")
for v in A.columnspace():
    sp.pprint(v)

# ── 第二部分：参数矩阵的秩退化条件 ────────────────────────────────────────────
# Part 2: Rank-deficiency condition for a parametric matrix

print("\n" + "=" * 40)
t = sp.symbols("t", real=True)

B = sp.Matrix([
    [1, 2],
    [2, t]
])

det_B = sp.factor(B.det())

print("矩阵 B / Matrix B:")
sp.pprint(B)
print("\ndet(B) =", det_B)
print("秩下降的参数值 / Parameter value making rank drop:", sp.solve(det_B, t))

print("t=4 时的秩 / rank at t=4:", B.subs(t, 4).rank())
print("t=5 时的秩 / rank at t=5:", B.subs(t, 5).rank())
