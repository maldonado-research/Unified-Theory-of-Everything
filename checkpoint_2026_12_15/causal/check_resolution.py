"""Angular averaging, unresolved data and sharp bandwidth thresholds."""
from math import comb, cos, fsum, pi, sin, sqrt

import sympy as sp

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

Q = sp.Rational
x = sp.Symbol("x")


def mean(expression):
    total = 0
    for (j,), value in sp.Poly(expression, x).terms():
        if j % 2 == 0:
            k = j // 2
            total += value * Q(comb(2*k, k), 4**k*(k+1))
    return total


def Y(j):
    return sp.chebyshevu(j, x)/(j+1)


def hess_norm(y):
    """Squared norm for y times trace-free dx tensor dx at unit radius."""
    return Q(2, 3)*(1-x*x)**2*y**2


def double_div(y):
    """Double divergence of that tensor at unit radius."""
    return Q(2, 3)*((1-x*x)**2*sp.diff(y, x, 2)
                    -10*x*(1-x*x)*sp.diff(y, x) + (20*x*x-5)*y)


w = Q(128, 7)*x**8
h2 = hess_norm(sp.diff(w, x, 2))
assert mean(w) == 1 and mean(w*Y(2)) == Q(2, 3)
assert mean(h2) == Q(3520, 3)
ratio = mean(w*h2)/mean(h2)
assert ratio == Q(323, 77)

# Verify the square identity in a single orthonormal tensor component.
t, h, z, b = sp.symbols("t h z b", positive=True)
square = z**2*t/18+h**2/(72*(b+t))-(b+t)*(z+h/(2*(b+t)))**2/18
assert sp.cancel(square+(h*z+b*z**2)/18) == 0
assert 18/(36*mean(h2)) == Q(3, 7040)
# (sqrt(1.002)-1) > 6 * ratio * 1.002 * L0/s over the given range.
r = Q('1.002')
assert (1 + 6*ratio*r*3*Q('4.5')**4*Q('.00013')/7040)**2 < r

# Harmonic inverse, cutoff normalization, and the closed sum by telescoping.
def q(j):
    return j*(j+2)


def cutoff(j):
    return j*(j-1)*(j+1)*(j+2)*(j+3)*(j+4)*(2*j+3)*Q(1, 378)


k = sp.Symbol("k")
assert sp.expand(cutoff(k)-cutoff(k-1)-q(k)*(q(k)-3)*(k+1)**2/27) == 0
assert cutoff(1) == 0 and 1/(4*cutoff(4)) == Q(3, 7040)
assert sp.Poly(cutoff(k), k).LC() == Q(1, 189)
K = 0
for j in range(2, 13):
    y = sp.diff(Y(j), x, 2)
    assert sp.expand(double_div(y)*Q(27, q(j)*(q(j)-3))-18*Y(j)) == 0
    assert Y(j).subs(x, 1) == 1 and mean(Y(j)**2) == Q(1, (j+1)**2)
    K += (j+1)**2*Y(j)
    assert mean(hess_norm(sp.diff(K, x, 2))) == 18*cutoff(j)
    assert double_div(sp.diff(K, x, 2)).subs(x, 1) == 18*cutoff(j)

# An exact finite experiment. Match all harmonics through degree eight and
# two point readings off the north pole. The equal squares cancel identically.
def J(j):
    return (Y(2*j)+Y(2*j+1))/2


def readings(j):
    return sp.Matrix([J(j).subs(x, p) for p in (0, Q(1, 2))])


matrix = sp.Matrix.hstack(readings(5), readings(6))
coef = matrix.inv()*readings(13)
F = J(13)-coef[0]*J(5)-coef[1]*J(6)
assert list(coef) == [Q(11, 26), Q(1, 54)]
assert F.subs(x, 1) == Q(196, 351) > Q(1, 2)
assert mean(F*w) == 0
assert all(F.subs(x, p) == 0 for p in (-1, 0, Q(1, 2)))
assert all(mean(Y(j)*F) == 0 for j in range(9))

# Numerical illustration from the unshifted 16,384-mode launch.
kernel = fsum(40000/(6*(((2*i+1)*pi/6)**2+10000)) for i in range(16384))
R, u, eps = .00037, .001, .01
V = .00125*(.006-.0012-.000015-sqrt(.02544/.0025))**2
e = V + u**2/2 + R
pressure = -V + u**2/2 + R/3
a = (e-e**2-3*(1+e)*pressure)**(-.5)


def amplitude(n):
    points = (pi*i/n for i in range(1, n))
    m = fsum(2/n*sin(v)**2*(1-eps*(4*cos(v)**2-1)/3)**.75 for v in points)
    return u**2/3*8*kernel/m**(4/3)*eps*(1+e+8/(24*R*a**2))


s = amplitude(2048)
assert abs(s-amplitude(512)) < 1e-17
assert 4.4 < a < 4.5 and .0001248 < s < .000125
loss = [s*s*a**4/(4*float(cutoff(j))) for j in (2, 4, 8, 16)]
for observed, expected in zip(loss, (1.12e-7, 2.55e-9, 4.47e-11, 5.79e-13)):
    assert abs(observed/expected-1) < .002
assert loss[0] < s/2
# Orthogonality gives the mean squared norm of s T F divided by 18.
def pair_cost(i):
    return sum(Q(27, 4*q(j)*(q(j)-3)*(j+1)**2) for j in (2*i, 2*i+1))


example = s*s*a**4*(pair_cost(13) + coef[0]**2*pair_cost(5) + coef[1]**2*pair_cost(6))
assert 6.95e-12 < example < 6.97e-12 < loss[1]
assert sp.expand((k+1)*(k+2)*(2*k+3) - k*(k+1)*(2*k+1) - 6*(k+1)**2) == 0
print("Angular sign and resolution checks passed. Pole thresholds", loss)
