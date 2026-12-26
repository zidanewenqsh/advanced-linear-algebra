import numpy as np

# 基变换：求新基下的坐标并恢复原向量
# Change of basis: compute coordinates in the new basis and recover the original vector

P = np.array([
    [1.0, 1.0],
    [1.0, -1.0]
])

v = np.array([3.0, 2.0])

# 新基下的坐标
# Coordinates in the new basis
coord_B = np.linalg.solve(P, v)

# 恢复原几何向量
# Recover the original geometric vector
v_recovered = P @ coord_B

print("Coordinates in B:", coord_B)
print("Recovered vector:", v_recovered)

assert np.allclose(coord_B, [2.5, 0.5])
assert np.allclose(v_recovered, v)
