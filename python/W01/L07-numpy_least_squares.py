"""
07-numpy_least_squares.py

三种方法求解最小二乘问题：正规方程、QR 分解、SVD。
Three methods for least squares: normal equations, QR decomposition, SVD.
"""

import numpy as np

A = np.array([
    [1.0, 0.0],
    [1.0, 1.0],
    [0.0, 1.0]
])

b = np.array([1.0, 2.0, 2.0])

# 1. 正规方程
x_normal = np.linalg.solve(
    A.T @ A,
    A.T @ b
)

# 2. QR
Q, R = np.linalg.qr(A, mode="reduced")
x_qr = np.linalg.solve(R, Q.T @ b)

# 3. SVD-based least squares
x_svd, residuals, rank, s = np.linalg.lstsq(
    A, b, rcond=None
)

print("Normal equations:", x_normal)
print("QR:", x_qr)
print("SVD/lstsq:", x_svd)

for name, x in [
    ("Normal", x_normal),
    ("QR", x_qr),
    ("SVD", x_svd)
]:
    print(
        name,
        "residual norm =",
        np.linalg.norm(A @ x - b)
    )
