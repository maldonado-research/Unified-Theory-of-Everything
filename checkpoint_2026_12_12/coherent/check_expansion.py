"""Rational estimates for EXPANSION.md. The hypotheses come from TURN.md."""
from fractions import Fraction as Q
from math import factorial
from sympy import cancel, diff, symbols


def polynomial(x, n):
    return sum(x**i/factorial(i) for i in range(n+1))


def turn():
    h, duration = Q(".0141"), Q("4.449")
    speed, force = Q(".028"), Q(".008")
    distance = Q(".008")
    assert (speed+force*duration)/Q("7.95") < distance
    A = (Q(".00037")+(h*speed+force)*distance)/(1-4*h*duration)
    assert 1-4*h*duration > 0 and A < Q(".00059")
    assert 2*Q(".01272")/Q(".0025") > (Q("3.17")+distance+Q(".00003")/2)**2
    assert speed/Q("3.17") < Q(".01")
    assert Q(".016")*Q("2.016")+Q("9.45")/Q("4.56")**4 < Q(".24")**2


def growing_radius():
    assert Q(".001")+Q(".028")/polynomial(Q(8), 6) < Q(".0011")
    A = Q(".00059")+Q(".008")*Q(".028")/8
    slope = Q(".008")*Q(".001")
    assert A == Q(".000618") and slope == Q(".000008")
    g = Q(".00437")
    for a in [Q("4.56"), Q(10)]:
        assert a**-2-Q("18.9")*a**-4 > g
    assert g-Q("1.016")*(4*(A+slope)+Q(".028")**2) > Q(".001")
    assert g-Q("1.016")*(4*A+Q(".0011")**2) > Q(".00185")
    rate = Q(".000033")
    assert Q("1.016")*4*slope < rate
    assert Q(".00185")-rate*36 > 0
    log_gain = (Q(".00185")-rate)*35**2/2-rate*35**3/6
    assert log_gain == Q(".8771")
    assert Q("4.56")*polynomial(log_gain, 3) > 10


def field_and_duration():
    D, H, u = symbols("D H u")
    r = u/D
    m2 = Q(".0025")
    dr = diff(r, u)*(m2*D-(8+3*H)*u) - diff(r, D)*u
    assert cancel(dr-m2+(8+3*H)*r-r*r) == 0
    decay, delta = Q("7.99"), Q(".000314")
    assert m2-decay*Q(".01") < 0
    assert m2/decay+Q(".01")/polynomial(2*decay, 8) < delta
    v = Q(".111")
    assert m2*Q("3.17")**2*(1-Q(".01")/decay)**2/2 > v*v
    assert v*(1-delta*36) > Q(".1")
    assert v*(1-delta*2) > Q(".01")
    x = delta*18000
    n = 24
    lower = polynomial(x, n)
    upper = lower + x**(n+1)/factorial(n+1)/(1-x/(n+2))
    assert 0 < x < n+2 and 280 < lower < upper < 300
    assert v/300 == Q(".00037") > delta
    assert v/delta*(1-delta*36-Q(1, 280)) > 348


def acceleration():
    assert Q("4.7")/(1-2*Q(".24")) < 10
    assert (Q(".000618")+36*Q(".000008"))/Q(".01") < Q(".091")
    delta = Q(".000314")
    assert -(4*Q(".00037")-2*delta)*Q(".75")+2*delta < 0
    assert 2*delta**2/Q(".0025") < Q(".00008")
    assert Q("9.45")/100 == Q(".0945")
    assert 2-(2+4*Q(".016"))*Q(".75")-Q(".0945")-Q("1.016")*Q(".00008") > Q(".35")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    turn()
    growing_radius()
    field_and_duration()
    acceleration()
    print("Accelerated expansion for 18000 model time units after the turn and over 348 e-folds passed")
