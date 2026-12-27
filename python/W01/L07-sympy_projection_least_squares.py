"""
07-sympy_projection_least_squares.py

符号验证投影矩阵性质与最小二乘法。
Symbolic verification of projection matrix properties and least squares.
"""

import sympy as sp

# ============================================================
# Part 1：投影矩阵性质验证
# Projection matrix properties verification
# ============================================================

A = sp.Matrix([
    [1, 0],
    [1, 1],
    [0, 1]
])

P = sp.simplify(
    A * (A.T * A).inv() * A.T
)

print("Projection matrix:")
sp.pprint(P)

# 对称性：P^T = P
assert sp.simplify(P.T - P) == sp.zeros(3)
# 幂等性：P^2 = P
assert sp.simplify(P * P - P) == sp.zeros(3)

# 迹等于列空间维数（即 A 的秩）
assert P.rank() == A.rank()
assert sp.simplify(sp.trace(P) - A.rank()) == 0

print("All projection properties verified.")

# ============================================================
# Part 2：最小二乘法——梯度与 Hessian 符号推导
# Least squares — symbolic gradient and Hessian
# ============================================================

x1, x2 = sp.symbols("x1 x2", real=True)

b = sp.Matrix([1, 2, 2])
x = sp.Matrix([x1, x2])

# 残差向量与目标函数
r = A * x - b
f = sp.Rational(1, 2) * (r.dot(r))

# 梯度 ∇f = A^T(Ax - b)
grad = sp.Matrix([
    sp.diff(f, x1),
    sp.diff(f, x2)
])

# Hessian = A^T A
H = grad.jacobian([x1, x2])

print("\nGradient:")
sp.pprint(grad)

print("\nHessian:")
sp.pprint(H)

# 验证 Hessian 确实等于 A^T A
assert sp.simplify(H - A.T * A) == sp.zeros(2)
print("Hessian == A^T A: verified.")

# 令梯度为零，求最小二乘解
solution = sp.solve(list(grad), [x1, x2])
print("\nLeast squares solution:", solution)
