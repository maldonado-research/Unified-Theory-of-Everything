"""Exact scalar inequalities for the backward comparison in NET.md."""
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def exp_bounds(x):
    """Taylor lower and geometric remainder upper bound, reciprocals for x<0."""
    if x < 0:
        lo, hi = exp_bounds(-x)
        return 1/hi, 1/lo
    assert x < 15
    n = 44
    lo = sum(x**i/factorial(i) for i in range(n+1))
    return lo, lo + x**(n+1)/factorial(n+1)/(1-x/(n+2))


def lower(x):
    return exp_bounds(x)[0]


def upper(x):
    return exp_bounds(x)[1]


# Conformal radius bound and clock conversion
r, m = Q('4.7'), Q('9.391')
a, b = 1/r**2 - 2*m/r**4, 6*m/r**4 - 1/r**2
lo, hi = Q('.966'), Q('1.07')
left, right = Q('5.9'), Q('6.056')
T = right-left
turn = Q('1.97')
assert a > 0 and a*turn < Q('.0134') and r*r < 4*m
w = Q('.265')
assert 0 < b < w*w
t = w*(right-turn)
assert a/b*((upper(t)+upper(-t))/2-1) < 1-1/hi
ratio = Q('1.015')
assert upper(T*hi*Q('.01332')*Q('5.5')) < ratio

# Forward relaxation before the first return
g, gl = Q('2.829'), Q('2.828')
D, k = Q('.8868'), Q('9.7')
tol, drive = Q('.0025'), Q('.162')
assert gl**2 < 8 < g**2 and 1-4*g/100 > D
A, B = Q('.00566'), hi**4 * Q('.008')
assert lo**4*Q('.0025')*Q('3.13')-g*tol*drive > A > 0
for z in (4, 22):
    assert 100*(g/lo**2-z)+g*z*z < -50
assert (Q('.41')-Q('.046'))*50 > 22-4
assert k*D*lo**2 > 8
rate = 8/hi**2
assert rate*(left-Q('.046')) > 40
p0 = Q('.00189')
assert ((B+g*drive*(tol+Q('.0001')))/rate + Q('.028')/2**40)/D < p0


def mass(u, v):
    """Lower bound on the shifted weighted integral for all centers in [u,v]."""
    assert 0 < u <= v < T
    d = T-v
    neg = 100*(lower(k*u)-upper(-100*u))/(100+k)
    pos = 100*(lower(k*u)-upper(k*u-(100-k)*d))/(100-k)
    return neg+pos-2+lower(-100*u)+lower(-100*d)


cl = (lower(k*T)-1)/k
ch = (upper(k*T)-1)/k
assert cl > T
for edges, weight, claim in [
    (['.094', '.12', '.137', '.152'], '2.94', '2.3e-6'),
    (['.100', '.125', '.146'], '3.18', '3.2e-6'),
]:
    edges = list(map(Q, edges))
    bounds = [mass(u, v) for u, v in zip(edges, edges[1:])]
    assert min(bounds) > Q(weight)
    # Complete the square over all possible terminal momenta.
    credit = (A*(cl-T)+gl*Q('.00123')*Q(weight))/k
    minimum = (B*credit/D - (B*ch/D)**2/2 - (ratio*p0)**2/2)/hi**2
    assert minimum > Q(claim)
    print("Centers", edges[0], "to", edges[-1], "mass floors in thousandths",
          [int(1000*x) for x in bounds], "net floor in billionths", int(minimum*10**9))
