import numpy as np

# ── SVD 计算四个基本子空间与正交性验证 ─────────────────────────────────────────
# SVD-based four fundamental subspaces computation and orthogonality verification

A = np.array([
    [1., 2., 1.],
    [2., 4., 2.],
    [1., 2., 1.],
    [0., 0., 0.]
])

U, s, Vt = np.linalg.svd(
    A, full_matrices=True
)

tol = max(A.shape) * np.finfo(float).eps * s[0]
rank = np.sum(s > tol)

# 四大基本子空间的正交基
# Orthogonal bases for the four fundamental subspaces
col_basis = U[:, :rank]
left_null_basis = U[:, rank:]

row_basis = Vt[:rank, :].T
null_basis = Vt[rank:, :].T

print("Rank:", rank)

print("Column space dimension:", col_basis.shape[1])
print("Row space dimension:", row_basis.shape[1])
print("Null space dimension:", null_basis.shape[1])
print("Left null space dimension:", left_null_basis.shape[1])

# 验证零空间 / Verify null space
print("||A N|| =", np.linalg.norm(A @ null_basis))

# 验证左零空间 / Verify left null space
print("||A.T L|| =", np.linalg.norm(A.T @ left_null_basis))

# 验证正交性 / Verify orthogonality
print("Row-Null orthogonality:",
      np.linalg.norm(row_basis.T @ null_basis))

print("Col-LeftNull orthogonality:",
      np.linalg.norm(col_basis.T @ left_null_basis))
