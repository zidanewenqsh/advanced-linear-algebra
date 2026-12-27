import sympy as sp

# ── Part 1：秩、零空间与列空间 ────────────────────────────────────────────────
# Part 1: Rank, null space, and column space

A = sp.Matrix([
    [1, 1, 0],
    [0, 1, 1]
])

print("rank =", A.rank())

print("Kernel:")
for v in A.nullspace():
    sp.pprint(v)

print("Image basis:")
for v in A.columnspace():
    sp.pprint(v)

assert A.rank() == 2
assert len(A.nullspace()) == 1

# ── Part 2：相似变换下特征多项式不变性 ────────────────────────────────────────
# Part 2: Invariance of characteristic polynomial under similarity transformation

a, b = sp.symbols("a b", real=True)

B = sp.Matrix([
    [a, 0],
    [0, b]
])

P = sp.Matrix([
    [1, 1],
    [1, -1]
])

C = sp.simplify(P.inv() * B * P)

print("\nNew matrix representation:")
sp.pprint(C)

lam = sp.symbols("lam")

char_B = B.charpoly(lam).as_expr()
char_C = C.charpoly(lam).as_expr()

assert sp.simplify(char_B - char_C) == 0

print("Characteristic polynomials are identical.")
