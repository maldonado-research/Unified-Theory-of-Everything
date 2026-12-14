"""Rational certificates for the finite comb through its first echo."""
from fractions import Fraction
from math import factorial

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def f(x):
    return Fraction(str(x))


def series(x, n):
    return sum(x**k/factorial(k) for k in range(n+1))


def exp_upper(x):
    assert 0 <= x < 1
    return series(x, 12) + x**13/factorial(13)/(1-x/14)


def G(a, m):
    return a**-2-2*m*a**-4


# Through the first minimum and 5.5 more units of wall proper time.
amin, a0 = f(4.542), f(4.7)
mlo, mhi = f(9.391), f(9.402)
smax = f(5.5)
lo, hi = f(.966), f(1.224)
assert amin/a0 > lo and a0*a0 < 4*mlo
assert G(a0, mlo) < f(.0069)
assert 1/(8*mlo) < f(.01332)
assert exp_upper(f(.01332)*smax*smax/2) < hi
assert (a0*hi)**2 < 4*mlo
assert G(amin, mhi) > f(.004289)
assert (f(4.824)+smax)/lo < f(10.69)
assert smax/lo < f(5.7)
assert f(.0134)/f(.0069)+smax/hi > f(6.43)
assert f(4.824)/lo < f(5.9)
assert f(.044)/lo < f(.046)

# Tail in three half-intervals at a zero of sine and one short piece.
C = f(6)*100**2/f(3.14)**2
N = 16384
assert C/(N-f(.5)) < f(.372) and C/N**2 < f(.0000227)
assert series(f(10.5), 18) > 30000
assert series(f(1), 3) > 3/f(1.31)
tail = 3*f(.372)*f(.0001)+3*f(.0000227)*(3*f(10.5)+1)
images = 4*f(10.69)*100/2**131
tol, drive, g = f(.0025), f(.162), f(2.829)
assert tail+images < tol
assert g*g > 8 and g*hi*f(.04) < drive

# Cone and impulse bounds.
assert lo**4*f(.0025)*f(3.13) > g*tol*drive
assert 100*(g/lo**2-22)+g*22**2 < 0
assert (1-22*g/100)*lo**3 > f(.32)
assert drive*f(5.7)/2**30 < f(.00000001)
assert f(.00123)+f(.009) == f(.01023)
assert (f(.032)+16*f(.01023)+g*f(.00000001))/8 < f(.0245)
assert (f(.008)*hi**3+g*tol*drive/lo)/8 < f(.002)
assert 2*(1-f(1)/2**10)*f(.00123)-f(.3)*tol*drive > f(.00233)


def displacement(s):
    return f(.0245)+f(.002)*s


assert displacement(smax) == f(.0355)
assert f(3.17)-displacement(smax) > f(3.13)
assert 2*f(.00051) < f(.032)**2
assert 2*(f(.00051)+f(.008)*displacement(smax)) < f(.04)**2
assert f(.004289)-3*f(1.016)*(f(.032)+f(.008)*f(.48))**2 > f(.00033)
first = f(.004289)-3*f(1.016)*(f(.032)**2+f(.032)*f(.008)+f(.008)**2/3)
assert first > f(.00027)
for s in (f(1), smax):
    lower = f(.004289)-f(1.016)*(4*f(.00051)+(f(.032)+f(.04)/s)*displacement(s))
    assert lower > f(.00027)
assert lower > f(.00079)
print("First echo, force impulse and expansion through 5.5 after the turn passed")
