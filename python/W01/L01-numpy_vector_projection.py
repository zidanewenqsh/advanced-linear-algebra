import numpy as np

a = np.array([3.0, 4.0])
b = np.array([2.0, 0.0])

p = (a @ b) / (b @ b) * b
r = a - p

print("projection:", p)
print("residual:", r)
print("orthogonality:", b @ r)

assert np.allclose(p, [3.0, 0.0])
assert np.allclose(r, [0.0, 4.0])
assert np.isclose(b @ r, 0.0)
