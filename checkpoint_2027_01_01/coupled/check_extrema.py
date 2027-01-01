"""Check the curved pressure weight, the tail identities and scan recovery."""
import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre
import sympy as sp

from limits import a, predict, pressure, profile, star


def algebra():
    x, D, F, y, P = sp.symbols("x D F y P", positive=True)
    A = D + P / 2
    B = 4 * (2 + x) / (2 - x)
    rho = P * (B - 1)
    rates = {
        x: x*A/F,
        D: (rho-6*D)/(4*y),
        F: D-rho/2,
        P: -(rho+P)*A/(2*F),
        y: 1,
    }

    def deriv(expr):
        return sum(sp.diff(expr, k)*value for k, value in rates.items())

    def zero(expr):
        assert sp.cancel(expr) == 0

    zero(deriv(1-2*y*D)-rates[F])
    explicit = (2-x)**4/(11*x*x)
    zero((deriv(explicit)-rates[P]).subs(P, explicit))
    w = sp.sqrt(x)*P/(2*sp.sqrt(y*F))
    M = 1/y + B*D/F
    zero(2*deriv(w)/w + M)
    lower = 32*x*D**2*(2+x-A/D)/(2-x)**2
    numerator = B**2*D**2 + 2*B*D*rates[F] - 32*x*A*D/(2-x)**2
    zero(M**2-2*deriv(M) - (3/y**2 + 2*B*D/(y*F) - 2*B*rates[D]/F
                            + numerator/F**2))
    zero(numerator-lower-2*B*D*(3*D-rho/2))
    W, J, H = [sp.Function(name)(y) for name in ("w", "J", "H")]
    g = sp.Symbol("g")
    ratio = sp.diff(y/W,y)/sp.diff(1/W,y)
    zero(sp.diff(ratio,y)-W*sp.diff(W,y,2)/sp.diff(W,y)**2)
    zero(sp.diff(J**2*H, y).subs({J.diff(y): -W, H.diff(y): -W*g}) + W*J*(J*g+2*H))
    t, s = sp.symbols("t s", positive=True)
    for k in range(11):
        G = t**k
        q = t*G + 2*sp.integrate(G, (t,0,t))
        recovered = q/t - 2*sp.integrate(s*q.subs(t,s), (s,0,t))/t**3
        zero(recovered-G)


def invert(x, n):
    # In (3), q vanishes between the surface and the outer edge of the core.
    # Change the remaining integration variable from pressure depth to lapse.
    nodes, weights = roots_legendre(n)
    s = (1+nodes)/2
    X = x + (a-x)*s*s
    y, D = star()(X)
    F = 1-2*y*D
    w = pressure(X)*np.sqrt(X)/(2*np.sqrt(y*F))
    dydx = F/(X*(D+pressure(X)/2))
    _, col, _, slope = np.array([predict(z, n) for z in X]).T
    integral = (a-x)*(weights @ (s*w*dydx*col*(-5*X*slope)))
    _, t, _, value = predict(x, n)
    return -5*x*value/t - 2*integral/t**3


def example():
    assert [np.sign(predict(x)[2]) for x in (1.001,1.005,1.07)] == [1,-1,1]
    points = (1.005, 1.025, 1.07)
    assert [np.sign(predict(x)[3]) for x in points] == [-1,1,-1]
    zeros = [brentq(profile, lo, lo+.005, xtol=1e-15) for lo in (1.005,1.05)]
    for x, sign in zip(zeros, (1,-1)):
        leading, _, tail, slope = predict(x)
        assert abs(leading) < 1e-23 and sign*tail < 0 < sign*slope
        assert abs(slope + 2*tail/(5*x)) < 1e-24
        print(f'x={x:.12f}, leading zero estimate, feedback slope {slope:.7g}')
    for x in points:
        target = float(profile(x))
        for n in (32, 48):
            err = abs(invert(x, n)/target-1)
            print(f'x={x}, order {n}, inversion relative difference {err:.3g}')
            assert err < 1e-8


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    algebra()
    example()
