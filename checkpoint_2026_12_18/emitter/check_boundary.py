"""Algebra for the stationary outer collar, its weighted energy and test fields."""
from itertools import combinations

import sympy as s

if not __debug__:
    raise RuntimeError("Enable checks")


def zero(matrix):
    return all(s.cancel(entry) == 0 for entry in matrix)


def check_geometry():
    r = s.Symbol('r', positive=True)
    f = 1 + r**2
    # Null covector with angular squared norm L on the unit three-sphere.
    tau, xi, L = s.symbols('tau xi L')
    symbol = -tau**2 / f + f * xi**2 + L / r**2
    radial_speed = symbol.diff(xi)
    radial_accel = radial_speed * radial_speed.diff(r) - symbol.diff(r) * radial_speed.diff(xi)
    tangent = {xi: 0, L: tau**2 * r**2 / f}
    assert symbol.subs(tangent).simplify() == radial_speed.subs(tangent) == 0
    assert s.cancel(radial_accel.subs(tangent) - 4 * f / r * (tau / f)**2) == 0


def check_action():
    """Extract the second-order terms with two derivatives from the inverse action."""
    c, p = s.symbols('c p')
    eta = s.diag(-1, 1, 1, 1, 1)
    K = s.diag(1-c, c, p+c, p+c, p+c)
    V = -(-1 + 3*p + 3*c) / 2
    B = s.Matrix(5, 5, lambda i, j: s.Symbol(f'B{i}{j}'))
    # det(I+tB) and inverse metric contraction through t^2.
    B2 = B * B
    det2 = (B.trace()**2 - B2.trace()) / 2
    scalar0 = -(K*eta).trace()/2 - V
    assert s.expand(scalar0 + c) == 0
    scalar1 = (K * (B*eta + eta*B.T)).trace()/2
    scalar2 = -(K * (B2*eta + B*eta*B.T + eta*B2.T)).trace()/2
    quadratic = scalar0 * det2 + scalar1 * B.trace() + scalar2
    minors = sum((K[i,i]*eta[i,i] + K[j,j]*eta[j,j] - c)
                 * (B[i,i]*B[j,j] - B[i,j]*B[j,i])
                 for i, j in combinations(range(5), 2))
    assert s.expand(quadratic + (K*B*eta*B.T).trace()/2 - minors) == 0
    grad = s.Matrix(5, 5, lambda i, j: s.expand(quadratic.diff(B[i,j])))

    U = s.Matrix(s.symbols('U0:5'))
    q = s.Matrix(s.symbols('q0:5'))
    rank_one = grad.xreplace(dict(zip(B, U*q.T)))
    assert zero(rank_one*q + K*U*q.dot(eta*q))
    # Independently differentiate the direct scalar equation at phi = identity.
    # Keep only factors of rho'' and rho' times a derivative of the variation.
    normal = s.eye(5)[:,1]
    second_density = (K*eta*normal + scalar0*normal) * U[1]
    assert zero(second_density)
    first_density = K*B*eta*normal + K*eta*B.T*normal - normal*(K*eta*B).trace()
    assert zero(first_density + grad[:,1])

    # Scalar spherical harmonics. Rows 0 and 1 carry Y, the third carries
    # G = -grad(Y)/n. Angular gradients contribute -d and divergence +d.
    sigma, lam, d, n = s.symbols('sigma lambda d n', positive=True)
    radial = s.Matrix(s.symbols('R0:3'))
    harmonics = s.zeros(5)
    harmonics[:3,0] = n*sigma*U[:3,:]
    harmonics[:3,1] = radial
    harmonics[:2,2] = -n*d*U[:2,:]
    harmonics[2,2] = n*d*U[2]  # only the trace of the angular block enters
    momentum = grad[:3,1].xreplace(dict(zip(B, harmonics)))
    A = s.Matrix([[0, sigma, 0], [-(1-c)*sigma/c, 0, (c+p)*d/c], [0, d, 0]])
    assert zero(momentum + K[:3,:3]*(radial - n*A*U[:3,:]))
    expected = lam*(lam**2 - sigma**2 - d**2 - (p*d**2 - sigma**2)/c)
    assert s.cancel((lam*s.eye(3) - A).det() - expected) == 0

    # Local plane phase gives the same positive eigenvector and wave condition.

    phase = s.Matrix([sigma, lam, s.I*d, 0, 0])
    trial = s.Matrix([U[0], 1, U[2], 0, 0])
    traction = grad[:,1].xreplace(dict(zip(B, trial*phase.T)))
    pol = s.solve([traction[0], traction[2]], [U[0], U[2]], dict=True)
    assert pol == [{U[0]: sigma/lam, U[2]: -s.I*d/lam}]
    cone = {lam: s.sqrt(sigma**2 + d**2)}
    assert s.expand(phase.dot(eta*phase).subs(cone)) == 0
    dispersion = s.expand((lam*traction[1].subs(pol[0])).subs(cone))
    assert dispersion == p*d**2 - sigma**2
    z = s.Symbol('z', positive=True)
    static = {p: s.sin(z)**2/3, d: 1/s.sin(z), sigma: 1/s.sqrt(3)}
    assert zero(traction.subs(pol[0]).subs(cone).subs(static))
    eigenvector = s.Matrix([sigma/lam, 1, d/lam])
    assert zero(((A-lam*s.eye(3))*eigenvector).subs(cone).subs(static))
    # Control. Removing tangential pressure leaves a nonzero normal term.
    assert dispersion.subs({p: 0, sigma: 1/s.sqrt(3)}) == -s.Rational(1,3)


def check_energy():
    """Two coupled components with arbitrary mixing and diagonalized positive H."""
    def vector(name):
        return s.Matrix(s.symbols(name+'0:2'))

    def matrix(name):
        return s.Matrix(2, 2, s.symbols(name+'0:4'))

    u, t, z = map(vector, ('u', 't', 'z'))
    H = s.diag(*s.symbols('h0:2', positive=True))
    J, P, Q, R = map(matrix, ('J', 'P', 'Q', 'R'))
    J, R = J - J.T, R + R.T
    rho, extra = s.symbols('rho Lambda', positive=True)
    L = rho*((t.dot(H*t) - z.dot(H*z) + u.dot(R*u))/2
             + t.dot(J*z + P*u) + z.dot(Q*u))
    energy = t.dot(s.Matrix([L.diff(i) for i in t])) - L + rho*extra*u.dot(u)/2
    flux = t.dot(s.Matrix([L.diff(i) for i in z]))
    v = z - H.inv()*Q*u
    W = extra*s.eye(2) - R - Q.T*H.inv()*Q
    assert s.expand(energy - rho*(t.dot(H*t) + v.dot(H*v) + u.dot(W*u))/2) == 0
    assert s.expand(flux + rho*t.dot(H*v)) == 0
    for sign in (-1, 1):
        w = t - sign*v
        assert s.expand(energy + sign*flux - rho*(w.dot(H*w) + u.dot(W*u))/2) == 0


def check():
    check_geometry()
    check_action()
    check_energy()
    print('Outer convexity, inverse action, direct density terms, energy, flux and growing test passed')


if __name__ == '__main__':
    check()
