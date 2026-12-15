"""Enclose the static, regular AdS5 master slope and compare to a Pfaff series."""
from fractions import Fraction as Q

import mpmath as mp
from scipy.special import hyp2f1


def enclose(ell, radius, depth):
    """Rational bounds on d(log u)/d chi for chi = arctan(r)."""
    r = Q(radius)
    a = Q(ell + 2, 2)
    f = 1 + r*r
    if a < 2 or not 0 < r or f > 25 or depth < 1:
        raise ValueError("outside the certified domain")
    d, h = (f + 1)/(2*f), (f - 1)/(2*f)
    bottom, top = Q(0), d - Q(1, 5)
    lo, hi = bottom, top
    for n in reversed(range(depth)):
        j = a + n
        def step(s):
            return j*h*h/((2*j + 1)*d - (j + 1)*s)
        left, right = step(lo), step(hi)
        if not bottom <= left < right <= top or 3*(right-left) > 2*(hi-lo):
            raise ArithmeticError("interval propagation failed")
        lo, hi = left, right
    return tuple(f/r*(2*a*(d-s)-Q(1, 2)) for s in (hi, lo))


def pfaff(ell, r):
    z = r*r/(1+r*r)
    a = (ell + 2)/2
    ratio = hyp2f1(a+1, a+1, 2*a+1, z)/hyp2f1(a, a, 2*a, z)
    return (ell+1.5)/r - r/2 + a*r/(1+r*r)*ratio


def direct(ell, radius, lo, hi):
    """Differentiate the negative-argument solution independently."""
    with mp.workdps(70):
        def as_mp(q):
            return mp.mpf(q.numerator)/q.denominator
        r = as_mp(radius)
        a = mp.mpf(ell+2)/2

        def u(x):
            return x**(ell+mp.mpf("1.5"))*mp.hyp2f1(a, a, 2*a, -x*x)

        slope = (1+r*r)*mp.diff(u, r)/u(r)
        if not as_mp(lo) < slope < as_mp(hi):
            raise ArithmeticError((ell, radius, "negative-argument derivative"))


def check():
    worst = width = 0.0
    count = 0
    for radius in (Q(93, 20), Q(467, 100), Q(47, 10)):
        for ell in range(2, 49):
            lo, hi = enclose(ell, radius, 60)
            if not 0 < lo < hi or hi-lo > Q(1,10**18):
                raise ArithmeticError((ell, radius, float(hi-lo)))
            mid = float((lo+hi)/2)
            relative = abs(pfaff(ell, float(radius))/mid-1)
            if not relative < 2e-6:
                raise ArithmeticError((ell, radius, relative))
            worst, width = max(worst, relative), max(width, float(hi-lo))
            count += 1
            if ell in (2, 3, 20, 48):
                direct(ell, radius, lo, hi)
                print(f"r={float(radius):.2f} ell={ell} slope={mid:.12g}")
    print(f"PASS {count} comparisons, max width {width:.3g}, max relative gap {worst:.3g}")


if __name__ == "__main__":
    check()
