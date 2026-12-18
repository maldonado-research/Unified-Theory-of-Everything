"""Exact checks for the finite observation statements in BALLISTIC.md."""

from math import comb, factorial

import sympy as sp


def require(condition, label):
    if not condition:
        raise AssertionError(label)


X, Y, U, V = sp.symbols("X Y U V", real=True)


def flow(expr):
    """Time derivative along the unit-frequency oscillator."""
    return (U * expr.diff(X) + V * expr.diff(Y)
            - X * expr.diff(U) - Y * expr.diff(V)).expand()


def minor(expr):
    return expr.diff(X, V) - expr.diff(Y, U)


def check_recovery():
    d = sp.Symbol("d")
    matrix = sp.Matrix([[2, 4*(d-2), (d-2)*(d-3)],
                        [1, d-4, 3-d], [1, -2, 1]])
    require(sp.factor(matrix.det()) == -d*(d-1)*(d-2), "recovery determinant")
    L = X*V - Y*U
    require(flow(L) == 0, "conserved minor")
    for n in (6, 7, 24):
        F, G, K = Y**2 * X**(n-2), L*Y*X**(n-3), L**2 * X**(n-4)
        measured = sp.Matrix([flow(flow(F)) + n*F, flow(G), K])
        target = sp.Matrix([X**(n-2)*V**2, Y*X**(n-3)*U*V, Y**2*X**(n-4)*U**2])
        require((measured - matrix.subs(d, n)*target).expand().is_zero_matrix,
                f"second moment recovery at degree {n}")


def hermite_rank(d, n, multiplicity):
    # Divide by cos(T)^d and use t=tan(T) at n distinct finite nodes.
    # A zero of given order is unchanged by these operations.
    rows = [[comb(k, j) * t**(k-j) if k >= j else 0 for k in range(d+1)]
            for t in range(n) for j in range(multiplicity)]
    return sp.Matrix(rows).to_DM().rank()


def check_counts():
    for ell in (2, 3, 20):
        for d, order in ((ell, 3), (ell+4, 3), (ell+2, 2), (ell, 1)):
            n = d // order + 1
            require(hermite_rank(d, n, order) == d+1, "full Hermite rank")
            if n > 1:
                require(hermite_rank(d, n-1, order) == order*(n-1),
                        "missing Hermite data")
        require(max((ell+4)//3, (ell+2)//2, ell) == ell, "pressure threshold")


def check_invisible_data():
    # The minor and directional derivative in the two label charts.
    c, s, a, b, px, py, pu, pv = sp.symbols("c s a b px py pu pv")
    ax, ay, bx, by = c*px-s*pu, c*py-s*pv, s*px+c*pu, s*py+c*pv
    require(sp.expand(ax*by-ay*bx - (c*c+s*s)*(px*pv-py*pu)) == 0, "minor")
    require(sp.expand(-b*ax+a*bx - (s*a-c*b)*px - (c*a+s*b)*pu) == 0,
            "sample direction")
    for ell in (2, 3, 7, 20):
        H = sp.re((X + sp.I*Y)**ell).expand()
        require(H.diff(X, ell) == factorial(ell), "density derivative")
        require((H.diff(X, 2)+H.diff(Y, 2)).expand() == 0, "harmonic")
        # W^2 kills all velocities and all spectator terms in x dot v.
        Z = sp.Symbol("Z")
        projected = minor(minor(H*(X*U + Y*V + Z)**2)).expand()
        require(projected.free_symbols <= {X, Y}, "velocity independence")
        require(projected.diff(X, ell) == -2*(ell*ell+ell+2)*factorial(ell),
                "radial pressure derivative")
    for ell, k in ((2, 1), (3, 2), (7, 3)):
        H = (X**2+Y**2)**k * sp.re((X+sp.I*Y)**ell).expand()
        m = ell+2*k
        coeff = minor(minor(H*(X*U+Y*V)**2)).subs({X: 1, Y: 0})
        transverse = H.diff(Y, 2).subs({X: 1, Y: 0})
        require(coeff == 2*transverse - 4*(m+1) < 0, "general pressure witness")
    test = sp.Function("test")(X, Y)
    for i in range(3):
        for j in range(3-i):
            probe = test*U**i*V**j
            require(probe.diff(U, 3) == minor(minor(probe)).diff(U)
                    == minor(minor(minor(probe))) == 0,
                    "all stress tests vanish at a sample")


def check_switch():
    n = sp.symbols("n", positive=True, integer=True)
    j = sp.Symbol("j", integer=True)
    require(sp.simplify(sp.summation((2*j-n)**2, (j, 0, n)) -
                        n*(n+1)*(n+2)/3) == 0, "second derivative bound")
    f, r, energy, vr = sp.symbols("f r E v_r", positive=True)
    radial_pushforward = (energy*vr/sp.sqrt(f))**2/(energy/f)
    require(sp.simplify((r/f)**2 * radial_pushforward -
                        energy*(r*vr/f)**2) == 0, "radial pushforward")
    # The linear interpolation constant is attained by this quadratic.
    t, b = sp.symbols("t b", real=True)
    q = -t*(t+b)
    require(q.subs(t, -b) == q.subs(t, 0) == 0 and
            q.subs(t, -b/2) == b**2*abs(q.diff(t, 2))/8, "peak constant")


def check_windows():
    lo, hi = sp.Rational("4.65"), sp.Rational("4.692")
    s2 = hi**2/(1+hi**2)
    R = (s2 - lo**2/(1+lo**2))/2
    h = sp.Rational("0.00003")
    density = s2**10 * (20*h)**3 / 6
    radial = s2**10 * R**2 * 24*h
    require(sp.Rational("2.30e-11") < density < sp.Rational("2.31e-11"),
            "density bound")
    require(sp.Rational("6.55e-11") < radial < sp.Rational("6.56e-11"),
            "pressure bound")
    # At d=2, w=pi/6, evaluate the three cardinal functions at T=pi/2.
    nodes = [-sp.pi/6, 0, sp.pi/6]
    weights = [sp.prod(sp.cos(t)/sp.sin(node-t) for t in nodes if t != node)
               for node in nodes]
    require(weights == [2, -3, 2], "signed cardinal functions")
    require(sum(map(abs, weights)) == sp.chebyshevt(2, 2), "extrapolation")
    require(sp.chebyshevt(20, 3) == 1023286908188737, "short-window limit")
    print(f"ell=20, one slice, normalized bounds  {float(density):.9g}  {float(radial):.9g}")


if __name__ == "__main__":
    check_recovery()
    check_counts()
    check_invisible_data()
    check_windows()
    check_switch()
    print("PASS  free-orbit stress recovery, sharp snapshots and window bounds")
