"""Exact S³ tensor ambiguity in RELATED.md. The frame has unit sectional curvature."""
import sympy as s

if not __debug__:
    raise RuntimeError('Keep assertions enabled')

I = s.eye(3)
zero = s.zeros(3)
eps = [s.Matrix(3, 3, lambda j, k: s.LeviCivita(i, j, k)) for i in range(3)]


def cov(i, T):
    # (D_i T)_{jk} = -eps_{ijm} T_{mk} - eps_{ikm} T_{jm}
    return T*eps[i] - eps[i]*T


def inner(X, Y):
    return s.trace(X.T*Y)


def gradient(X, Y):
    return sum(inner(cov(i, X), cov(i, Y)) for i in range(3))


a, b, c, d, e, f = s.symbols('a b c d e f', real=True)
T = s.Matrix([[a, b, c], [b, d, e], [c, e, f]])
assert all(sum(cov(i, T)[i, j] for i in range(3)) == 0 for j in range(3))
lap = sum((cov(i, cov(i, T)) for i in range(3)), zero)
assert lap == -6*T + 2*s.trace(T)*I
assert s.expand(gradient(T, T) + inner(T, lap)) == 0
ell = 2
assert ell*(ell+2) - 2 == 6

A = s.diag(1, -1, 0) / s.sqrt(2)
B = s.diag(1, 1, -2) / s.sqrt(6)
assert s.Matrix(2, 2, [inner(X, Y) for X in (A, B) for Y in (A, B)]) == s.eye(2)
assert s.Matrix(2, 2, [gradient(X, Y) for X in (A, B) for Y in (A, B)]) == 6*s.eye(2)
assert A.rank() == 2 and B.rank() == 3
assert A.det() == 0 and s.simplify(B.det() + 1/(3*s.sqrt(6))) == 0

# Polarization readouts and cubic invariant for general linear combinations.
x, y = s.symbols('x y', real=True)
U = x*A + y*B
assert U.trace() == 0
assert s.expand(inner(U, U) - (x**2 + y**2)) == 0
assert s.expand(gradient(U, U) - 6*(x**2+y**2)) == 0
assert s.expand(3*s.sqrt(6)*U.det() - (3*x**2*y - y**3)) == 0
assert s.simplify(inner(A, U)-x) == 0 and s.simplify(inner(B, U)-y) == 0

# Left- and right-invariant quadrupoles together. Curl acts on the first index.
X = T-s.trace(T)*I/3
curl = s.Matrix(3, 3, lambda j, k: sum(
    s.LeviCivita(j, i, m)*cov(i, X)[m, k] for i in range(3) for m in range(3)))
assert curl == -3*X  # opposite frame changes the sign of every covariant derivative

# Full tensor measured at each point, expressed in a calibrated left frame.
def coefficients(M):
    assert M.trace() == 0 and M == M.T
    return s.Matrix([M[0, 0], M[1, 1], M[0, 1], M[0, 2], M[1, 2]])


basis = [s.diag(1, 0, -1), s.diag(0, 1, -1)]
for i, j in [(0, 1), (0, 2), (1, 2)]:
    basis.append(I[:, i]*I[:, j].T + I[:, j]*I[:, i].T)


def point(R):
    assert R.T*R == I and R.det() == 1
    return s.Matrix.hstack(s.eye(5), *(coefficients(R*M*R.T) for M in basis))


Rx = s.Matrix([[1, 0, 0], [0, 0, -1], [0, 1, 0]])
Rz = s.Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
assert point(I).rank() == 5
for Q in [Rx, Rz]:
    assert point(I).col_join(point(Q)).rank() == 9
    assert point(I).col_join(point(Q**2)).rank() == 7
M = point(I).col_join(point(Rx)).col_join(point(Rz))
assert M.rank() == 10

# Frobenius norms on all input and output tensors. The coordinate basis is not orthonormal.
W = s.Matrix(5, 5, [inner(X, Y) for X in basis for Y in basis])
domain = s.diag(W, W)
normal = M.T*s.diag(W, W, W)*M
assert (domain.inv()*normal).eigenvals() == {1: 2, 2: 1, 3: 4, 4: 1, 5: 2}
print('Unit S³ tensor identities, equal intensities, curl and three-site rank checks passed')
