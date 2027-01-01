"""Exact symbolic checks of the formulas in the paper (SymPy): Gram matrix (Section 2) and the
identities for H and G (section on well separated rates)."""
import sympy as sp

rat = sp.Rational
A, B, C, P, R, k, D, q, r, b = sp.symbols('A B C P R k D q r b', positive=True)
a = rat(1, 5)
M = sp.Matrix([[A, B], [B, C]])


def ip(x, y):
    return (x.T * M * y)[0]


def ok(name, cond):
    assert cond, name
    print('ok:', name)


# Gram matrix from int (e^{-rt}-e^{-st}) dt/t = log(s/r): sum c_j e^{-m_j t} with sum c_j = 0 integrates to -sum c_j log m_j
l1, l2, l3 = sp.symbols('l1 l2 l3', positive=True)
u, v = l2 / l1, l3 / l2


def gram(p, n):
    """exponent (as argument of log) of the integral of (e^-p0 - e^-p1)(e^-n0 - e^-n1)"""
    return (p[0] + n[1]) * (p[1] + n[0]) / ((p[0] + n[0]) * (p[1] + n[1]))


ok('A', sp.simplify(gram((l1, l2), (l1, l2)) - (1 + u)**2 / (4 * u)) == 0)
ok('B', sp.simplify(gram((l1, l2), (l2, l3)) - 2 * (1 + u * v) / ((1 + u) * (1 + v))) == 0)
ok('C', sp.simplify(gram((l2, l3), (l2, l3)) - (1 + v)**2 / (4 * v)) == 0)

# well separated rates
c = [sp.Matrix(x) for x in ([P, 1 - R], [1, 1], [0, 1], [0, 0])]
Y = sp.Matrix([P * k / D, 1 - R / D])
V = [x - Y for x in c]
p2 = 1 - P - R
sub = {P: q * R * B / (k * A)}
kap = A * C / B**2
N = rat(6, 5) - R
H = kap * k * (1 + R - D) - q * (k * R + k - D + R) + R * q**2
G = 6 * (2 * N * k - rat(6, 5) * D) * q**2 - 2 * (N * (6 + k) - rat(6, 5) * D) * q * k + (2 * N - D / 5) * kap * k**2
ok('Q22-Q12', sp.simplify(ip(V[2], V[2]) - ip(V[1], V[2]) - R * B / D * (k * P * A / (R * B) - 1)) == 0)
ok('Q22-Q03', sp.simplify((ip(V[2], V[2]) - ip(V[0], V[3])).subs(sub) - R * B**2 / (A * D * k) * H) == 0)
W = [(a * a, 0, 0), (2 * a * P, 0, 1), (P * P, 1, 1), (2 * a * p2, 0, 2), (2 * P * p2, 1, 2)]
lhs = sum(w for w, i, j in W) * ip(V[2], V[2]) - sum(w * ip(V[i], V[j]) for w, i, j in W)
ok('Q22-mean', sp.simplify(lhs.subs(sub) - a * R**2 * B**2 / (A * D * k**2) * G) == 0)

print('ALL IDENTITIES HOLD')
