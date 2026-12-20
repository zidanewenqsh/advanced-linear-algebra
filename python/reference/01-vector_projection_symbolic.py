import sympy as sp

a1, a2, b1, b2 = sp.symbols(
    "a1 a2 b1 b2", real=True
)

a = sp.Matrix([a1, a2])
b = sp.Matrix([b1, b2])

# 假设 b 是非零向量
lam = (b.dot(a)) / b.dot(b)

# 投影与残差
p = lam * b
r = a - p

# 符号验证
orthogonality = sp.simplify(b.dot(r))

print("投影系数：")
sp.pprint(lam)

print("正交性验证：")
sp.pprint(orthogonality)

assert orthogonality == 0
