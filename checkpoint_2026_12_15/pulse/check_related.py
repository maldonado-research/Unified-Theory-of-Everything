"""Exact polynomial and coefficient checks for the angular tests in RELATED.md."""
from fractions import Fraction as Q
from math import comb

import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

# Quadrupole restricted to a great circle. Construct the Laurent polynomial.
z, y = s.symbols("z y")
for k in range(1, 11):
    cosine = s.expand(((z**2 + z**-2)/2)**k)
    assert cosine.coeff(z, 20) == (0 if k < 10 else s.Rational(1, 1024))
    assert all(cosine.coeff(z, 4*j-2*k) == s.Rational(comb(k, j), 2**k)
               for j in range(k+1))

# Check the Laplacian and leading derivative of the extremizing mixtures.
for m in (2, 3, 4, 6, 10, 12, 20, 48):
    pol = s.chebyshevt(m, y)
    assert s.expand(2*pol-s.chebyshevu(m, y)+s.chebyshevu(m-2, y)) == 0
    # Angular average of (-cos(m t))^k with weight (1-cos(2 t))/pi.
    # Check coefficients of the Bessel formula through order eight.
    for k in range(9):
        series = s.expand((-(z**m + z**-m)/2)**k*(1-(z**2 + z**-2)/2))
        expected = comb(k, k//2) if k % 2 == 0 or m == 2 else 0
        assert series.coeff(z, 0) == s.Rational(expected, 2**k)
    lap = (1-y*y)*pol.diff(y, 2) - 3*y*pol.diff(y)
    W = (y*y-1)*s.chebyshevu(m-1, y)
    W1 = W.diff(y)
    assert s.expand(W1-m*pol-y*s.chebyshevu(m-1, y)) == 0
    assert W1.subs(y, 1) == 2*m and W1.subs(y, -1) == 2*m*(-1)**m
    assert pol.subs(y, 1) == 1 and lap.subs(y, 1) == -3*m*m
    # Cardinal polynomial of the +1 endpoint, normalized by U_{m-1}(1)=m.
    endpoint = (1+y)*s.chebyshevu(m-1, y)/(2*m)
    assert endpoint.subs(y, 1) == 1
    assert endpoint.diff(y).subs(y, 1) == s.Rational(2*m*m+1, 6) >= s.Rational(1, 2)

# Test the endpoint interpolation signs and total variation independently.
for m in (2, 3, 4, 6):
    nodes = [s.cos(s.pi*j/m) for j in range(m+1)]
    W = (y*y-1)*s.chebyshevu(m-1, y)
    weights = []
    for i, a in enumerate(nodes):
        card = s.prod((y-b)/(a-b) for j, b in enumerate(nodes) if i != j)
        deriv = W.diff(y).subs(y, a)
        assert s.simplify(deriv) == (-1)**i * m * (2 if i in (0, m) else 1)
        assert s.simplify(card*(y-a)*deriv-W) == 0
        w = s.radsimp(card.diff(y).subs(y, 1))
        assert (-1)**i * w >= s.Rational(1, 2)
        weights.append(w)
    assert s.simplify(sum((-1)**i*w for i, w in enumerate(weights))) == m*m
    assert s.simplify(sum(weights)) == 0

# Absolute bounds on |M'| for |f| <= 1, using exp(1)<3, and M(-d-C).
a, h, R = Q("4.7"), Q(".00102"), Q(".00051")
scale = 12*a*a
assert scale*(3*h + 8*R)*3*R < Q(".003") < Q(3, 2)
assert Q(3, 2)-3*Q(".003") > 0
err = Q(".00083")
assert scale*6*h*R < err
lo, hi = Q(".55"), Q("1.81")
assert 12*Q("4.542")**2*Q(".00226") > lo
assert scale*Q(".0068") < hi
assert hi/(3*2**2 - err) < Q(1, 2)
d = Q(1, 220)
assert lo - 3*6**2*d > scale*Q(".00022")
assert hi - (3*12**2 - err)*d < -scale*Q(".00057")
assert 3*(Q(".00226")-3*h*2*R-2*(2*R)**2) > Q(".00676")
print("Quadrupole harmonics, Chebyshev mixtures, endpoint weights and both sign tests passed")
