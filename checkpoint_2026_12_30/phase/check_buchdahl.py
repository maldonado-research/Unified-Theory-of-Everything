"""Offline symbolic and rational checks of the Buchdahl example."""
from math import factorial

import sympy as s

R = s.Rational


def geometry():
    t, b = s.symbols('t b', positive=True)
    radius2 = (1-t**2)*(1+b*t)**4/t**2
    w = (1-b*t)/(1+b*t)
    A = 1 - 2*b*t*(1-t**2)/(1+b*t)
    F = A**2
    # (dr/dsigma)^2/(1+u)^4, with t=(1+sigma^2)^(-1/2)
    assert s.cancel(radius2.diff(t)**2*t**4*(1-t**2)/(4*radius2*(1+b*t)**4)-F) == 0
    H = 1/(16*b**4)
    rho = 6*H*(1-w)**5
    P = H*(1-w)**6/w
    assert s.cancel((1-F)/radius2 - 2*F.diff(t)/radius2.diff(t) - rho) == 0
    assert s.cancel((F-1)/radius2 + 4*F*w.diff(t)/(radius2.diff(t)*w) - P) == 0
    assert s.cancel(P.diff(t) + (rho+P)*w.diff(t)/w) == 0
    assert s.limit(s.sqrt(radius2)*(1-F)/2, t, 0, dir='+') == 2*b
    assert s.cancel(16*(b**2/(1-w**2)**2 - 1/(1+w)**4) - radius2) == 0
    assert w.subs({b: R(1,21), t:1}) == R(10,11)


def inversion():
    w = s.Symbol('w', positive=True)
    D = w**3*(1-w)**6
    for _ in range(3):
        D = s.diff(D, w)/(2*w)
    poly = 105*w**3-69*w**2+3*w+1
    assert s.cancel(D - 3*(w-1)**3*poly/(8*w**3)) == 0
    lo = R(9,10)
    assert lo**2*(105*lo-69)+3*lo+1 > 24
    assert R(3,8)*24/2**3 > 1

    def beta(a, b):
        return s.gamma(a)*s.gamma(b)/s.gamma(a+b)

    z, y, Y = s.symbols('z y Y', positive=True)
    x = w**2
    terms = [(Y/x)**2, -2*Y/x, 1]
    assert s.cancel(sum(g*y**j/x**(j+2) for j, g in enumerate(terms)) - (y-Y)**2/x**4) == 0
    for j in range(3):
        c = s.pi*beta(R(3,2), j+1)
        k = (-1)**(j+3)*2/(s.pi**2*factorial(j))
        # Compose forward and inverse transforms, then integrate by parts.
        assert s.simplify(c*k*beta(j+R(5,2), R(1,2))*(-1)**(j+3)*factorial(j+2)) == 1
    assert s.diff(z**8,z,5) == 6720*z**3
    assert beta(R(1,2),4) == R(32,35)
    assert 6720*beta(R(1,2),4) == 6144
    assert s.simplify(c * 6144/s.pi**2 * beta(R(9,2),R(9,2))) == 1


def positivity():
    b, a, lower, radius = R(1,21), R(9,10), R(81,100), R(1,20)
    assert lower < R(100,121) < a
    assert 16*b**2/(1-a)**2 < 4 and 4*(a/lower-1) == R(4,9) < R(1,2)
    assert lower-radius > R(87,100)**2
    assert 16*(b**2/(1-a-radius)**2 + R(100,187)**4)/(lower-radius) < 22
    bound = 2*s.sqrt(a-lower)*(a-lower+radius)**8*sum(
        h * factorial(j+3)/(radius**(j+3)*2**j*factorial(j)) for j,h in enumerate([484,44,1]))
    assert bound < 16
    assert 16*R(1,10**5) < R(32,35)*R(3,10000) < R(32,35)*(1-a)**R(7,2)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for this check')
    geometry()
    inversion()
    positivity()
    print('Buchdahl metric, Abel constants, signs and positivity bounds passed.')
