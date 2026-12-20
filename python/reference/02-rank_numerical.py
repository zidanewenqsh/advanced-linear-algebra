import numpy as np

# 统一输出格式：科学计数法，6位小数
# Uniform output format: scientific notation, 6 decimal places
np.set_printoptions(precision=6, formatter={"float_kind": "{:.6e}".format})

# 观察不同扰动下矩阵的奇异值与数值秩
# Observe singular values and numerical rank under various perturbations

print(f"{'eps':>10}  {'singular values':>36}  {'rank':>5}  {'threshold':>14}")
print("-" * 75)

for eps in [1e-2, 1e-8, 1e-14, 0.0]:
    A = np.array([
        [1.0, 1.0],
        [1.0, 1.0 + eps]
    ])

    s = np.linalg.svd(A, compute_uv=False)

    # numpy 的默认阈值：max(M,N) * max(s) * eps_machine
    # numpy default threshold: max(M,N) * max(s) * machine_eps
    tol = max(A.shape) * s[0] * np.finfo(float).eps
    rank = np.linalg.matrix_rank(A)

    print(f"eps={eps:.0e}  {str(s):>36}  {rank:>5}  {tol:.6e}")
