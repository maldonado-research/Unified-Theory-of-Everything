"""Exact uniform comparisons and separate floating-point tests for RETURN.md."""
from fractions import Fraction as Q
from math import factorial, sqrt
from pathlib import Path
import json

def uniform():
    a, low, high = Q('4.7'), Q('4.699'), Q('4.701')
    assert 1-2*Q('9.2')/a**2 < Q('.168')
    assert Q('3.03')**2 < Q('9.2') and a**2 == 2*Q('11.045')
    assert Q('3.867')*Q('.843')/(2*Q('2.016')) > Q('.808')
    assert Q('1.34')**2 < Q('1.8')
    z, rate = Q('1.7'), 2
    # e^z from below and above using the first omitted term and a geometric tail.
    partial = sum(z**n/factorial(n) for n in range(10))
    assert partial+z**10/factorial(10)/(1-z/11) < 1/Q('.18')
    assert partial > 1/Q('.185')
    assert z/rate == Q('.85')
    # Each expression being compared is affine in the normalized radius gap b.
    for b in (0, Q('.168')):
        ell = Q('.808')*(1+b)
        x = Q('.049')+Q('.05')*b
        assert low*(Q('11.045')*(1+b)/(2*high**4*Q('1.033'))-Q('.00046')) > x
        assert b-Q('.1') < b-Q('1.34')*x < Q('.1')*ell
        assert Q('.18')*ell > b
        dh = ell*(1-Q('.185'))-b*z
        dA = ell*(z-1+Q('.18'))-b*z*z/2
        assert dh > 0 and dA > 0
        h1 = x/a+dh/(a*a*rate)
        A1 = x*z/(a*rate)+dA/(a*rate)**2
        assert 2*Q('3.03')*h1 + 2*(1-Q('.168'))*A1 > b


def endpoints():
    rows = json.loads(Path(__file__).with_name('DRIVE.json').read_text())['runs']
    assert len(rows) == 17
    depletion = []
    k = 4-3*sqrt(2)/32
    for row in rows:
        a, H = row['end'][:2]
        x = -a*H
        upper = 1+x*x-x*sqrt(2+x*x)
        assert 0 < upper < 1 and abs(1-upper-sqrt(2*upper)*x) < 1e-14
        depletion.append(1-(upper*a*a-2*row['mu'])/(k*row['S']))
    assert .942688 < min(depletion) <= max(depletion) < .942697
    print("Numerical depletion bounds", min(depletion), max(depletion))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    uniform()
    endpoints()
    print("Uniform 90 percent and rate-2 exclusion checks passed")
