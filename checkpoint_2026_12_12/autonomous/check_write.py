"""Rational checks for WRITE.md and the bounded smooth capture law."""
from fractions import Fraction as Q
from math import factorial

from sympy import diff, expand, symbols, cancel


def identities():
    x, j, f, rho, H, a = symbols("x j f rho H a")
    D, lam = symbols("D lam")
    dx = 2*f*j-f*f*x-2*H*x-lam*x
    dD = lam*x*x-4*H*D
    drho = (j-f*x)**2-4*H*rho
    assert expand(x*dx+drho+dD + 4*H*(x*x/2+rho+D) - j*j) == 0
    assert expand(a*a*(dx+2*H*x+lam*x)-2*f*(a*a*j)+f*f*(a*a*x)) == 0
    b, c, u = symbols("b c u")
    cost = (b-c*u)**2/(c*(2*b-c*u))
    assert cancel(diff(cost, b)-2*b*(b-c*u)/(c*(2*b-c*u)**2)) == 0
    # Ramp b/P = 1-y, y' = -q y and A' = -A, in z = c^2 t.
    y, q, A = symbols("y q A")
    v = 2*(1-A-(y-A)/(1-q))
    assert cancel(-q*y*diff(v, y)-A*diff(v, A)-2*(1-y)+v) == 0
    assert v.subs({A: 1, y: 1}) == 0
    integral = -2*(1-y)/q+(1-y*y)/(2*q)
    assert expand(1-q*y*diff(integral, y)-(1-y)**2) == 0


def negative_exp(x):
    """Taylor bounds for exp(-x) at the arguments used below."""
    assert 0 < x < 2
    lower = sum(x**k/factorial(k) for k in range(21))
    upper = lower + x**21/factorial(21)/(1-x/22)
    return 1/upper, 1/lower


L, K = 5_600_000, 17_200
ENERGY = Q("6.344")
OFFSET = Q(".0001")*Q("4.7")**2


def constants():
    g, h = Q("66.53692346204019"), Q("116.64192840712242")
    assert Q("1.91")*(g*g+h*h)/2-Q("2.8") > K
    assert Q("1.91")*Q("4.09")*713000 < L
    assert Q(".96")**32+Q(".99")**32 < 1
    assert 1-Q(".01")**2 == Q(".9999")
    assert OFFSET == Q(".002209")
    assert Q("3.56")**2 < 2*ENERGY


def capture(loss, target):
    # gain sqrt(1-loss/E) - OFFSET/sqrt(2 E) > sqrt(target).
    # Clear the two square roots, checking signs before squaring.
    extra = OFFSET/Q("3.56")
    gain = Q(".9999")*(1-Q(".01")*Q(".00882"))
    assert gain > 0
    margin = gain**2*(1-loss/ENERGY)-target-extra**2
    assert margin > 0 and margin**2 > 4*target*extra**2


def ramp(F, z, loss, target):
    c = Q(".96")*F
    q = K/(c*c)
    assert 0 < q < 1
    ylo, yhi = negative_exp(q*z)
    Alo, Ahi = negative_exp(z)
    # At this time even the constant-cap trajectory is above matching.
    assert 2*(1-Ahi-(yhi-Alo)/(1-q)) > 1-ylo
    assert 1-yhi > q*yhi
    cost = z-2*(1-yhi)/q+(1-ylo**2)/(2*q)-(1-yhi)**2/2
    assert 0 < (Q(L, K)/c)**2*cost < loss
    capture(loss, target)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    identities()
    constants()
    # Independently check the simpler bound using only the linear rise.
    capture(Q(".079258")*L**2/Q("211.2")**6, Q(".9939"))
    ramp(200, Q("1.398"), Q(".02952"), Q(".9937"))
    ramp(220, Q("1.425"), Q(".01797"), Q(".9955"))
    print("Smooth local capture above 99.37% at cap 200 and 99.55% at cap 220 passed")
