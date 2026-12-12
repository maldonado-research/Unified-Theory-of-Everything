"""Exact inequalities for BOUNDS.md, using EXPANSION.md and LATE.md."""
from fractions import Fraction as Q
from math import factorial

from sympy import expand, symbols


def exp_lower(x, degree):
    assert x > 0
    return sum(x**k/factorial(k) for k in range(degree+1))


def check():
    m2, beta, c = Q('.0025'), Q('.000313'), Q('.1119')
    assert m2/Q('7.99') < beta
    assert m2*Q('3.17')**2*(1-Q('.01')/Q('7.99'))**2/2 > c*c
    assert c*(1-60*beta) > Q('.1')
    assert (60-36)*Q('.1') == Q('2.4')
    assert exp_lower(Q('2.4'), 6) > 10
    assert Q('1.41')**2 < 2-Q(1, 100)
    assert exp_lower(17999*beta, 16) > 279
    assert Q('2.4')+Q('1.41')*c/beta*(1-60*beta-Q(1, 279)) > 495

    a, H, R, u = symbols('a H R u')
    dR = 8*u*u-4*H*R
    assert expand(a**4*dR+4*a**4*H*R-8*a**4*u*u) == 0
    lam, ab = Q('.00029'), Q('4.56')
    assert Q('.00037')**2 > m2*Q('.01')**2/2
    assert 18000-17999 == 1
    assert 4*Q('.01')*lam*ab*exp_lower(Q(10), 20) > 1
    assert 2*495-10 == 980

    B = Q('.322')/lam
    # Divide by exp(1960), then use lower sums at 5 and 1960-B-849.
    assert (ab**2-35/exp_lower(Q(5), 6))*exp_lower(1960-B-849, 1) > 24
    print('Growth above 495 e-folds, maximum above 980 and time above exp(849) passed')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    check()
