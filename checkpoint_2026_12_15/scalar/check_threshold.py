"""Enclose the threshold and verify the zonal harmonic normalization."""
from fractions import Fraction as Q
from math import factorial
import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

amin, amax = Q('4.542'), Q('4.7')
Rmax, hmax = Q('.00051'), Q('.00102')
small = Q('.00083')
assert 12*amin**2*Q('.00226') > Q('.55')
assert 12*amax**2*Q('.0068') < Q('1.81')
assert 12*amax**2*(3*hmax+8*Rmax)*3*Rmax < 8
assert 12*amax**2*6*hmax*Rmax < small
assert small/(8-small) < Q('.000104')
assert Q('1.81')/(8-small) < 1
assert Q('.55') > Q('.5') and Q('1.81')/(1-small/8) < 2
z = Q(1, 220)
assert z-z*z/2 > Q('.00453') and z-z*z/2+z**3/factorial(3) < Q('.00454')
R, u, f, y = s.symbols("R u f y")
delta = R*(s.exp(f)-1)
M = -(3*u**2+4*R)*delta-2*delta**2
assert s.expand(M.diff(f)+(3*u**2+4*R*s.exp(f))*R*s.exp(f)) == 0
for degree in [2, 3, 12, 20, 48]:
    poly = -s.chebyshevu(degree, y)/(degree+1)
    assert poly.subs(y, 1) == -1 and poly.subs(y, -1) == -(-1)**degree
    assert s.expand((1-y*y)*poly.diff(y, 2)-3*y*poly.diff(y)
                    +degree*(degree+2)*poly) == 0
print("Pole minimum, fixed-count correction, threshold bracket and zonal checks passed")

# Bounds used by the degree-20 figure, C=0. exp(z)-1 <= z/(1-z).
defect = Rmax*z/(1-z)
assert defect*(3*hmax+2*defect) < Q('1e-8')
assert Q('.0068')-2/(12*amax**2)+Q('1e-8')+(20*z)**2/(48*amin**2) < -Q('.0007')
