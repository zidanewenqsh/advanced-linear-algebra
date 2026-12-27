import numpy as np

# 经典 Gram-Schmidt 与修正 Gram-Schmidt QR 分解
# Classical and Modified Gram-Schmidt QR decomposition

def classical_gs(A):
    m, n = A.shape
    Q = np.zeros((m, n))
    R = np.zeros((n, n))

    for j in range(n):
        for i in range(j):
            R[i, j] = Q[:, i] @ A[:, j]

        v = A[:, j] - Q[:, :j] @ R[:j, j]
        R[j, j] = np.linalg.norm(v)

        if R[j, j] < 1e-14:
            raise ValueError("Rank deficient or nearly dependent")

        Q[:, j] = v / R[j, j]

    return Q, R


def modified_gs(A):
    m, n = A.shape
    Q = np.zeros((m, n))
    R = np.zeros((n, n))

    for j in range(n):
        v = A[:, j].copy()

        for i in range(j):
            R[i, j] = Q[:, i] @ v
            v -= R[i, j] * Q[:, i]

        R[j, j] = np.linalg.norm(v)

        if R[j, j] < 1e-14:
            raise ValueError("Rank deficient or nearly dependent")

        Q[:, j] = v / R[j, j]

    return Q, R


A = np.array([
    [1.0, 1.0],
    [1.0, 0.0],
    [0.0, 1.0]
])

for name, func in [
    ("CGS", classical_gs),
    ("MGS", modified_gs)
]:
    Q, R = func(A)

    orth_error = np.linalg.norm(
        Q.T @ Q - np.eye(Q.shape[1])
    )

    reconstruction_error = np.linalg.norm(A - Q @ R)

    print(name)
    print("Orthogonality error:", orth_error)
    print("Reconstruction error:", reconstruction_error)
