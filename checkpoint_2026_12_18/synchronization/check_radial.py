"""Local algebra, numerical scales and sharp-coefficient checks for RADIAL.md."""
from mpmath import mp
import sympy as sp

if not __debug__:
    raise RuntimeError("Enable checks")


def local():
    r = sp.Symbol("r", positive=True)
    rho, pressure, trace, flux = sp.symbols("rho S tau j")
    f = 1 + r**2
    # Metric and upper stress in a locally orthonormal angular chart on S^3.
    g = sp.diag(-f, f, r**2, r**2, r**2)
    stress = sp.diag(rho/f, pressure/f, *([trace/(3*r**2)]*3))
    stress[0, 1] = stress[1, 0] = flux/f
    assert sp.simplify(sp.sqrt(-g.det()) - f*r**3) == 0
    current = sp.simplify(stress*g)
    assert current[0, 0] == -rho and current[1, 0] == -flux
    assert current[0, 1] == flux
    force = sp.trace(stress*g.diff(r))*f/2
    k = r + 1/r
    assert sp.simplify(force + r*(rho-pressure) - k*trace) == 0
    assert sp.simplify(force.subs({pressure: 0, trace: rho*r**2/f})) == 0

    # DEC pairing in the time, radial and one angular subspace.
    h, v, q, c, b, m, n = sp.symbols("h v q c b m n", real=True)
    T = sp.Matrix([[1, -v, -m], [-v, 1-2*h, n], [-m, n, q]])
    for sign in (-1, 1):
        pairing = 0
        for d in (b, -b):
            X, Y = sp.Matrix([1, c, d]), sp.Matrix([1, c, sign*d])
            pairing += (X.T*T*Y)[0]/2
        rhs = 1-2*c*v+c**2*(1-2*h) + sign*(1-c**2)*q
        assert sp.expand(pairing).subs(b**2, 1-c**2).expand() == rhs.expand()
    # y = exp(t). The residual after subtracting h is a positive sum
    # alpha*y + beta/y whose infimum is twice the geometric mean.
    y = sp.Symbol("y", positive=True)
    alpha, beta = (1-h-v)/2, (1-h+v)/2
    angle = (y-1)/(y+1)
    ratio = (1-2*angle*v+angle**2*(1-2*h))/(1-angle**2)
    assert sp.cancel(ratio-h-alpha*y-beta/y) == 0
    assert sp.expand(4*alpha*beta - ((1-h)**2-v**2)) == 0
    # A boost with y=exp(2*rapidity) gives density one, flux v at equality.
    s = sp.sqrt((1-h)**2-v**2)
    C, D = (1-h)/s, v/s
    assert sp.simplify(C**2-D**2-1) == 0
    energy, radial = h+s, s-h
    assert sp.simplify(((C+1)*energy+(C-1)*radial)/2-1) == 0
    assert sp.simplify(((C-1)*energy+(C+1)*radial)/2-(1-2*h)) == 0
    assert sp.simplify((energy+radial)*D/2-v) == 0

    # The integrated scalar current and pressure give independent checks.
    a, d, ax, dx = sp.symbols("a d ax dx")
    outgoing = {a: -d, ax: -dx}
    at, dt = dx+3*k*d, ax
    assert sp.simplify((at+dt).subs(outgoing)-3*k*d) == 0
    assert sp.simplify((a*at-d*dt).subs(outgoing)+3*k*d**2) == 0
    assert sp.expand((a*a+d*d)/2+a*d-(a+d)**2/2) == 0
    # ∂T(r³(-ad)) + ∂x(r³(a²+d²)/2) = 3k r³(a²-d²)/2.
    balance = -at*d-a*dt + 3*k*(a*a+d*d)/2+a*ax+d*dx
    assert sp.simplify(balance-3*k*(a*a-d*d)/2) == 0


def envelope():
    mp.dps = 45
    R, lower, b = map(mp.mpf, ("4.6935", "4.65", "0.000024"))
    K = R+1/R
    rate = 3*K
    A = 1+2*R/rate
    B = mp.sqrt(A*A-1)
    u = B/A

    def bound(v):
        return A-B*abs(v) if abs(v) <= u else mp.sqrt(1-v*v)

    assert mp.almosteq(A-B*u, mp.sqrt(1-u*u))
    assert mp.almosteq(-B, -u/mp.sqrt(1-u*u))
    for step in range(-50, 51):
        v = mp.mpf(step)/50
        opt = max(0, 1-abs(v)/u)
        for h in [opt]+[(1-abs(v))*i/10 for i in range(11)]:
            rhs = A*h + mp.sqrt(max(0, (1-h)**2-v**2))
            assert rhs <= bound(v)+mp.mpf("1e-19")
            if h == opt:
                assert mp.almosteq(rhs, bound(v))
    switch = mp.acos(u)/rate
    stop = (mp.acos(u)+mp.log(A*A)/B)/rate
    for v in (0, u/2, u):
        integral = mp.quad(lambda t: 1/bound(t), [v, u, 1])
        assert abs(integral-mp.acos(u)-mp.log(A*(A-B*v))/B) < mp.mpf("1e-20")
    width = mp.atan(R)-mp.atan(lower)
    assert rate*width < 1/A
    residence = mp.asin(rate*width)/rate
    fraction = 1-mp.cos(rate*b)
    assert b < residence < switch < stop
    assert abs(fraction-mp.mpf("6.2400681052e-8")) < mp.mpf("1e-18")
    for t, rounded in zip([residence, switch, stop], ["0.00190607", "0.04462226", "0.09630166"]):
        assert abs(t-mp.mpf(rounded)) < mp.mpf("5e-9")
    print("stationary fraction bound, residence, switch, stop", *map(float, (fraction, residence, switch, stop)))


if __name__ == "__main__":
    local()
    envelope()
