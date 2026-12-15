"""Exact identities and sufficient thresholds for BULK.md."""
from fractions import Fraction as F

import sympy as s

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def zero(x):
    assert s.simplify(x) == 0, x


def israel():
    e, p, d, a = s.symbols("e p d a")
    stress = s.diag(-1-e, p-1, p-1, p-1)
    K = -3*stress + s.trace(stress)*s.eye(4)
    curvature = (s.trace(K)**2-s.trace(K*K)-12)/6
    zero(curvature - (e-e**2-3*p-3*e*p))
    zero(curvature.subs({e: e+d, p: p+d/3})-curvature + 3*(e+p)*d+2*d**2)
    dark = 1/a**2 - e*(2+e)
    zero(curvature-1/a**2 - (1/a**2-2*dark-3*(1+e)*(e+p)))


def normal_constraints():
    # Tangential normal coordinates at one event. Use index 4 for z.
    signature = [-1, 1, 1, 1]
    K = s.Matrix(4, 4, lambda i, j: s.Symbol(f'k{min(i,j)}{max(i,j)}'))
    k = s.trace(s.diag(*signature)*K)
    gamma = s.MutableDenseNDimArray.zeros(5, 5, 5)
    for i in range(4):
        for j in range(4):
            gamma[4, i, j] = -K[i, j]
            gamma[i, 4, j] = gamma[i, j, 4] = signature[i]*K[i, j]
    C, Cp, divM = s.symbols('C Cp divM')
    M, Mp, dC = (s.symbols(f"{prefix}0:4") for prefix in ("m", "v", "c"))
    # Mixed Einstein residual E^A_B - delta^A_B tr(E)/2 once E_ab = 0.
    residual = s.diag(-C/2, -C/2, -C/2, -C/2, C/2)
    for i in range(4):
        residual[4, i] = M[i]
        residual[i, 4] = signature[i]*M[i]
    for b in range(5):
        partial = Cp/2+divM if b == 4 else Mp[b]-dC[b]/2
        divergence = partial + sum(gamma[a, a, c]*residual[c, b]
                                   - gamma[c, a, b]*residual[a, c]
                                   for a in range(5) for c in range(5))
        zero(divergence - partial - k*(C if b == 4 else M[b]))


def radial_event():
    # The metric's first two time jets suffice. Take arbitrary radial lapse,
    # log-density contrast f, and second time derivative B of log scale.
    t, x, y, w = coords = s.symbols('t x y w', real=True)
    a = s.Symbol('a', positive=True)
    N, f, B = [s.Function(name)(x) for name in ('N', 'f', 'B')]
    scale = a*s.exp(t**2*B/2)
    h = [-N**2, scale**2, (scale*s.sin(x))**2, (scale*s.sin(x)*s.sin(y))**2]
    gamma = s.MutableDenseNDimArray.zeros(4, 4, 4)
    for i in range(4):
        for j in range(4):
            for k in range(4):
                gamma[i, j, k] = ((s.diff(h[i], coords[j]) if i == k else 0)
                                  + (s.diff(h[i], coords[k]) if i == j else 0)
                                  - (s.diff(h[j], coords[i]) if j == k else 0))/(2*h[i])
    # Direct diagonal Ricci components from the Christoffel symbols.
    def ricci(i):
        expr = sum(s.diff(gamma[k, i, i], coords[k])
                   - s.diff(gamma[k, k, i], coords[i])
                   + sum(gamma[k, k, j]*gamma[j, i, i]
                         - gamma[k, i, j]*gamma[j, i, k] for j in range(4))
                   for k in range(4))
        return s.simplify(expr.subs(t, 0))

    def lap(z):
        return s.diff(z, x, 2) + 2*s.cot(x)*s.diff(z, x)

    R = s.simplify(sum(ricci(i)/h[i].subs(t, 0) for i in range(4)))
    zero(R-6/a**2-6*B/N**2+2*lap(N)/(a**2*N))
    zero(2*ricci(0)/N**2+R-6/a**2)
    # The Euler equation at rest gives acceleration = -df/4.
    v = -t*(s.diff(N, x)+N*s.diff(f, x)/4)
    Ut = s.sqrt(1+v**2/scale**2)/N
    Ux = v/scale**2
    zero((s.diff(v, t)/N + gamma[0, 0, 1] + s.diff(f, x)/4).subs(t, 0))
    volume = N*scale**3*s.sin(x)**2*s.sin(y)
    theta = (s.diff(volume*Ut, t) + s.diff(volume*Ux, x))/volume
    zero(theta.subs(t, 0))
    proper_rate = s.diff(theta, t).subs(t, 0)/N
    zero(proper_rate/3 - R/6 + 1/a**2 + lap(f)/(12*a**2)
         - s.diff(f, x)**2/(48*a**2))


def volume_elements():
    # Initial orthonormal spatial frame at one material label. With vanishing
    # expansion, shear and vorticity the first derivative of h vanishes.
    t, L, aa = s.symbols('t L aa')
    a = s.Matrix(s.symbols('a0:3'))
    beta = t*a
    acc_sq = a.dot(a)
    B = s.Matrix(3, 3, lambda i, j: s.Symbol(f'b{min(i,j)}{max(i,j)}'))
    h = s.eye(3) + t**2*B/2
    q = s.Matrix([[-1]]).row_join(beta.T).col_join(beta.row_join(h))
    rest_sq, slice_sq = (h+beta*beta.T).det(), h.det()
    zero(q.det()+rest_sq)
    for volume_sq, target in ((slice_sq, s.trace(B)/2),
                              (rest_sq, s.trace(B)/2+acc_sq)):
        assert volume_sq.subs(t, 0) == 1
        zero(s.diff(volume_sq, t).subs(t, 0))
        zero(s.diff(volume_sq, t, 2).subs(t, 0)/2-target)
    # Equation (2), with L = Laplacian and aa = squared gradient of f, a_b=1.
    zero(3*(-L/12+aa/48)-aa/16+L/4)


def harmonics():
    # On the round S^3 the zonal operator is (1-x^2) d²/dx² - 3x d/dx.
    x = s.Symbol('x')
    for ell in (2, 3, 4, 7, 12, 31, 64):
        Q = -s.chebyshevu(ell, x)/(ell+1)
        assert Q.subs(x, 1) == -1
        assert s.expand((1-x*x)*s.diff(Q, x, 2)-3*x*s.diff(Q, x)
                        + ell*(ell+2)*Q) == 0


def thresholds():
    lo, hi = F("4.542"), F("4.7")
    mu = F("9.391")
    assert hi**2 < 4*mu and 1/hi**2-2*mu/hi**4 < F(".0068")
    A = F(".00051")
    # R <= A, e+p <= 2A, |delta R| <= 2A for f<=1 since exp(1)<3.
    W, max_delta = 2*A, 2*A
    assert 3*(F(".00226")-3*W*max_delta-2*max_delta**2) > F(".00676")
    good = F(".00226")-3*W*max_delta-2*max_delta**2-F(1, 2)/(12*lo**2)
    bad = F(".0068")+3*W*A-2/(12*hi**2)
    assert good > F(".00023") and bad < -F(".0007")
    print("Strict lower and upper comparison constants", good, bad)


if __name__ == '__main__':
    israel()
    normal_constraints()
    radial_event()
    volume_elements()
    harmonics()
    thresholds()
    print("Israel, normal constraints, radial Ricci and expansion, both volume elements, zonal modes passed")
