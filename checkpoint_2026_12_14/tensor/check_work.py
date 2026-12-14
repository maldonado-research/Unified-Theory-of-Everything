"""Rational bounds for the first gross return in RETURN_WORK.md."""
from fractions import Fraction
from math import factorial

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def f(x):
    return Fraction(str(x))


lo, hi = f(.966), f(1.224)
g, gl = f(2.829), f(2.828)
tol, drive = f(.0025), f(.162)
left, right, short = f(5.9), f(6.056), f(5.99)
assert gl**2 < 8 < g**2
assert lo**4*f(.0025)*f(3.13) > g*tol*drive
for z in (4, 22):
    assert 100*(g/lo**2-z)+g*z*z < -50
assert (f(.41)-f(.046))*50 > 22-4
k = 1-4*g/100
assert lo**3*k > f(.79)
assert 100*(6-left) == 10
assert hi**3*f(.008)+g*drive*(tol+f(1)/2**10)/lo < f(.01632)
assert 8/hi**3 > f(4.36)
assert lo*(left-f(.046))*f(4.36) > 24
assert f(.01632)/f(4.36)+f(.028)/2**24 < f(.00375)
p0 = f(.00424)
assert f(.00375)/k < p0
assert lo**3*f(.0025)*f(3.13)-g*tol*drive/lo > f(.00586)
assert 8/f(.79) < 11 and lo*(left-f(.41)) > 1
assert f(.00586)*(1-f(1)/2**11)/11 > f(.0005)
assert gl*f(.0005)/hi**2 > f(.0009)
assumed = f(.0002)
assert hi**4*f(.008) < f(.018)
pmax = p0+(right-left)*f(.018)+g*assumed
assert max(4*p0, g*pmax/lo**2) < f(.024)
assert 100*min(6-short, right-6-f(.046)) >= 1
assert 100*(right-short)/2 >= 3
assert sum(f(1)/factorial(i) for i in range(6)) > f(2.7)
impulse = (2-1/f(2.7)-f(1)/8)*f(.00123)
assert impulse-(right-short)*(f(.024)+tol*drive) > assumed
assert f(.0009)*assumed == f(1.8e-7)
print("First echo gross comoving return exceeds 1.8e-7")
