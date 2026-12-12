"""Bracket loss thresholds for the 17 decimal inputs in the earlier DRIVE.json."""
from fractions import Fraction as R
import json
from math import isqrt
from pathlib import Path

DRIVE = Path(__file__).resolve().parent.parent / 'drive' / 'DRIVE.json'


def sqrt_bounds(x):
    scale = 10**24
    n = isqrt((x.numerator * scale**2) // x.denominator)
    lo, hi = R(n, scale), R(n+1, scale)
    assert lo*lo <= x < hi*hi
    return lo, hi


def sign(y, h, mu, e_bounds, q_bounds):
    """Sign of minimum over z >= y. A float proposes z. Rationals prove signs."""
    e, q = float(e_bounds[0]), float(q_bounds[0])
    z = float(y)
    for _ in range(8):
        z = 1/(2*float(mu)+4*q*(1+e+q*(z*z-float(y)**2)))
    z = max(y, R(str(z)))
    diff = z*z-y*y

    def value(e, q):
        rise = q*diff
        return h*h-(z-y)+mu*diff+rise*(2*(1+e)+rise)

    e, q = e_bounds[0], q_bounds[0]
    slope = 2*mu*z-1+4*q*z*(1+e+q*diff)
    # Lower polynomial has curvature at least 2 mu throughout [y, infinity).
    if value(e, q)-slope*slope/(4*mu) > 0:
        return 1
    if value(e_bounds[1], q_bounds[1]) < 0:
        return -1
    raise ArithmeticError("Inconclusive bounds on polynomial minimum")


def bracket(row):
    a, h = row['end'][:2]
    mu, bath = row['mu'], row['S']
    assert a > 0 and mu > 0 and h < 0 and bath > 0
    y = a**-2
    e = [t-1 for t in sqrt_bounds(1+h*h+y-mu*y*y)]
    kappa = [4-3*t/32 for t in reversed(sqrt_bounds(R(2)))]
    assert e[0] > bath*y*y and 0 < kappa[0] < kappa[1] < 4

    def test(loss):
        return sign(y, h, mu, e, [k*(1-loss)*bath/4 for k in kappa])

    lo, hi = R('.94342868'), R('.94343622')
    assert test(lo) == 1 and test(hi) == -1
    for _ in range(18):
        mid = (lo+hi)/2
        if test(mid) > 0:
            lo = mid
        else:
            hi = mid
    assert hi-lo < R(1, 10**10)

    # Earlier comparison from drive/RETURN.md and the intermediate quadratic.
    x = -a*h
    p = [1+x*x-x*t for t in reversed(sqrt_bounds(2+x*x))]
    assert p[0]*a*a > 2*mu
    old = [1-(u*a*a-2*mu)/(k*bath) for u, k in zip(reversed(p), kappa)]
    quad = [1-(1-v)/(1+t) for v, t in zip(old, e)]
    assert old[1] < quad[0] <= quad[1] < lo
    return old, quad, (lo, hi)


def all_angles():
    # Use drive/RETURN.md on 0 < b < .168. The affine upper bound below
    # replaces v(b)^2 by v(.168)^2 and sqrt(2+v^2) by 1.414.
    b = R(".168")
    v = R(".049")+R(".05")*b
    c = R("1.414")
    assert c*c < 2 and 1/(2*R('4.7')**2*R('2.016')) > R('.011')
    upper = (b+v*v-c*v)/(R('.808')*(1+b))
    # The affine numerator has positive slope and negative intercept.
    assert 1-c*R('.05') > 0 > v*v-c*R('.049')
    assert 1-upper > R('.9044') and 1-upper/R('1.011') > R('.9055')
    print('All-angle loss bounds passed')


def check(path=DRIVE):
    all_angles()
    runs = json.loads(Path(path).read_text(), parse_float=R, parse_int=R)['runs']
    assert [r['factor'] for r in runs] == [R(i, 4) for i in range(-6, 11)]
    rows = [bracket(r) for r in runs]
    for label, pairs in zip(('earlier', 'quadratic', 'quartic'), zip(*rows)):
        lows, highs = zip(*pairs)
        print(label, 'minimum enclosed by', float(min(lows)), float(min(highs)),
              'maximum enclosed by', float(max(lows)), float(max(highs)))
    for row, (_, _, bounds) in zip(runs, rows):
        if row['factor'] in (0, 1):
            print('factor', row['factor'], 'quartic', *map(float, bounds))
    print('All 17 decimal endpoints passed the loss comparisons')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    check()
