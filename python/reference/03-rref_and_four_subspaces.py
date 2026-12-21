import sympy as sp

# ── 第一部分：RREF 与四个基本子空间 ───────────────────────────────────────────
# Part 1: RREF and the four fundamental subspaces

A = sp.Matrix([
    [1, 2, 1],
    [2, 4, 3],
    [1, 2, 2]
])

print("=" * 40)
print("矩阵 A / Matrix A:")
sp.pprint(A)

print("\nRank:", A.rank())

print("\nRREF:")
R, pivots = A.rref()
sp.pprint(R)
print("Pivot columns:", pivots)

print("\nNull space basis:")
for v in A.nullspace():
    sp.pprint(v)

print("\nColumn space basis:")
for v in A.columnspace():
    sp.pprint(v)

assert A.rank() == 2
assert len(A.nullspace()) == 1

# ── 第二部分：参数矩阵的秩随 t 变化 ───────────────────────────────────────────
# Part 2: Rank variation of a parametric matrix

print("\n" + "=" * 40)
t = sp.symbols("t", real=True)

B = sp.Matrix([
    [1, 2,   1  ],
    [2, t,   2  ],
    [0, 0, t - 4],
])

det_B = sp.factor(B.det())
print("det(B) =", det_B)
print("Singular parameters:", sp.solve(det_B, t))

for value in [3, 4, 5]:
    Bv = B.subs(t, value)
    print(f"\nt={value}, rank={Bv.rank()}")
    ns = Bv.nullspace()
    if ns:
        print("nullspace basis:")
        for v in ns:
            sp.pprint(v)
    else:
        print("nullspace: {0}")
