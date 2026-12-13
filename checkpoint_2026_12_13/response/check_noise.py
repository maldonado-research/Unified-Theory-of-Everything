"""Exact identities and high-precision checks for the independent thermal tracker."""
import sympy as sp
from mpmath import iv


def zero(expr):
    assert sp.simplify(expr) == 0, expr


def exchange():
    # Deterministic diagnostic from SOURCES.md.
    a, b, B = sp.symbols("a b B", real=True)
    J = sp.Matrix([[0, -1], [1, 0]])
    R = sp.eye(2)*sp.cos(a) + J*sp.sin(a)
    assert J.T + J == sp.zeros(2)
    assert sp.simplify(R.T*R) == sp.eye(2)
    H, sigma, tau, weight = sp.symbols("H sigma tau weight", real=True)
    effective = b-2*sigma*H*tau*B
    da = effective-B
    assert (R.diff(a)*da + R*B*J - effective*J*R).expand() == sp.zeros(2)
    zero(weight*da + 2*sigma*H*weight*tau*B - weight*(b-B))


def thermal():
    k, T, L, tau, t = sp.symbols("k T L tau t", positive=True)
    m, b, db = sp.symbols("m b db", real=True)
    # Here T denotes thermal energy k_B T.
    dm = (b-m)/tau
    zero(-2*(T/k)/tau + 2*T/(k*tau))
    zero(k*(b-m)*db - k*tau*dm**2 - k*(b-m)*(db-dm))
    V = 2*T*tau*(L - tau*(1-sp.exp(-L/tau)))/k
    zero(V - 2*T/k*sp.integrate((L-t)*sp.exp(-t/tau), (t, 0, L)))
    # Gaussian characteristic function at angular frequency two.
    s, mu, v = sp.symbols("s mu v", real=True)
    cf = sp.exp(sp.I*s*mu-v*s**2/2)
    zero(sp.expand_complex(cf.subs(s, 2)).as_real_imag()[0] - sp.cos(2*mu)*sp.exp(-2*v))


def sharp_bound():
    r, y, theta = sp.symbols("r y theta", positive=True)
    d = 1/(2*(1+2*r))
    g = 1-y-d
    C = (1+8*r)/(12*(1+2*r))
    def avg(z):
        return sp.integrate(sp.expand(z), (y, 0, 1))

    zero(avg(g)/2-r*d)
    zero(r*g+avg(g)/2-r*(1-y))
    zero(avg(g*(1-y))-C)
    zero(r*avg(g*g)+avg(g)**2/2-r*C)
    # Angle and target of the minimizer.
    h = theta*((1-d)*y-y*y/2)/C
    w = h.diff(y)
    a = h+r*w
    zero(h.subs(y, 0))
    zero(avg(h)-theta)
    zero(r*avg(w*w)+h.subs(y, 1)**2/2-r*theta**2/C)
    zero(a.subs(y, 0)-theta*r*(1-d)/C)
    zero(a.subs(y, 1)-theta*r*d/C)
    zero(a.diff(y, 2)+theta/C)
    zero(r*h.subs(y, 1)-12*theta*r*r/(1+8*r))
    # Integrate moving-center work directly. Include both endpoint jumps.
    start = a.subs(y, 0)**2/2
    stop = (h**2-(h-a)**2).subs(y, 1)/2
    zero(start+avg((a-h)*a.diff(y))+stop-r*theta**2/C)


def precision():
    iv.dps = 45
    p = iv.mpf("0.99")

    def angle(d):
        return iv.pi/2-d

    def variance(d):
        return iv.log(iv.cos(2*d)/(2*p-1))/2

    def slope(d):
        return angle(d)*iv.tan(2*d)-2*variance(d)

    lo, hi = "0.00643036764469578245", "0.00643036764469578246"
    assert slope(iv.mpf(lo)) < 0 < slope(iv.mpf(hi))
    opt = iv.mpf([lo, hi])
    assert iv.mpf("1.5643659591") < angle(opt) < iv.mpf("1.5643659592")
    assert iv.mpf("0.0100600028") < variance(opt) < iv.mpf("0.0100600029")

    for ratio, nominal, optimum in [
        ("0.01", "0.548129", "0.545885"),
        ("0.10", "35.174251", "35.030254"),
        ("0.30", "176.458528", "175.736140"),
        ("1.00", "718.878811", "715.935856"),
    ]:
        r = iv.mpf(ratio)
        C = (1+8*r)/(12*(1+2*r))
        factor = 2*r**2*(1-r*(1-iv.exp(-1/r)))/C
        for delta, cost in [(iv.mpf(0), nominal), (opt, optimum)]:
            v = variance(delta)
            q = angle(delta)
            assert abs(factor*q**2/v-iv.mpf(cost)) < iv.mpf("0.0000005")
            assert abs((1-iv.exp(-2*v)*iv.cos(2*q))/2-p) < iv.mpf("1e-18")
        print("tau/L", ratio, "work in thermal units", nominal, optimum)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    exchange()
    thermal()
    sharp_bound()
    precision()
    print("Exchange rotation, Gaussian tracker and optimal pulse checks passed")
