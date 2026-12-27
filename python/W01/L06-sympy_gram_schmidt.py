import sympy as sp

# Gram-Schmidt 正交化的符号推导与验证
# Symbolic Gram-Schmidt orthogonalization and verification

a1 = sp.Matrix([1, 1])
a2 = sp.Matrix([1, 0])

q1 = a1 / sp.sqrt(a1.dot(a1))

u2 = a2 - q1.dot(a2) * q1
q2 = u2 / sp.sqrt(u2.dot(u2))

Q = sp.Matrix.hstack(q1, q2)
A = sp.Matrix.hstack(a1, a2)

R = sp.simplify(Q.T * A)

print("Q:")
sp.pprint(Q)

print("R:")
sp.pprint(R)

print("Q.T * Q:")
sp.pprint(sp.simplify(Q.T * Q))

print("A - Q * R:")
sp.pprint(sp.simplify(A - Q * R))

assert sp.simplify(Q.T * Q - sp.eye(2)) == sp.zeros(2)
assert sp.simplify(A - Q * R) == sp.zeros(2)
