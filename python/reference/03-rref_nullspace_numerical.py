import numpy as np

# SVD 数值零空间：最小奇异值对应的右奇异向量
# Numerical null space via SVD: right singular vector of the smallest singular value

A = np.array([
    [1., 2., 1.],
    [2., 4., 3.],
    [1., 2., 2.]
])

U, s, Vt = np.linalg.svd(A)

print("Singular values:", s)
print("Numerical rank:", np.linalg.matrix_rank(A))

# 取最小奇异值对应的右奇异向量
z = Vt[-1, :]

print("Approximate null vector:", z)
print("Residual norm:", np.linalg.norm(A @ z))
