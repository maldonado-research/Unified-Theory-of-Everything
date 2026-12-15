"""Quadratic identity, analytic ball, and scale of the marker example."""
from fractions import Fraction as Q
from math import fsum, pi, sqrt

import sympy as sp

if not __debug__:
    raise RuntimeError("Enable assertions")

x, a, w, v, u, s, m, d = sp.symbols("x a w v u s m d", positive=True)
# Componentwise weighted square completion in any orthonormal tensor basis.
assert sp.expand(-2*w*u*v+w*((u+v)**2-u**2)-w*v**2) == 0
root = (sp.sqrt(d+4*m)-sp.sqrt(d))/2
assert sp.simplify(root**2+sp.sqrt(d)*root-m) == 0
# sqrt(1+4m/d) <= 1+2m/d
assert sp.expand((1+2*m/d)**2-(1+4*m/d)-4*m**2/d**2) == 0
Y = (4*x**2-1)/3
y0 = 27*a**4*s*Y.diff(x, 2)/40
assert sp.expand(y0-sp.Rational(9, 5)*a**4*s) == 0
linear = (s/9)**2/(40/(243*a**4))
assert sp.expand(linear-y0**2*sp.Rational(5, 8)/(27*a**4)) == 0

smax = Q("0.001")**2/3*810*Q("0.0001")*(Q("1.02")+8/(24*Q("0.00037")*Q("4.4")**2))
assert smax < Q("1.3e-6")
amax = Q("4.5")
assert Q(9, 5)*amax**4*smax < Q("0.001")
assert smax/9/(40/(243*amax**4)) < Q("0.0004")
ratio = Q("1.005")
assert 1+2*Q(".39")*5*ratio**2*Q(".001") < ratio
assert 4*Q(".39")*5*ratio*Q(".001") < 1
assert ratio**2*Q("1.0004")**2 < Q("1.011")

# Upper and lower bounds on Bbar avoid numerical mean quadrature.
kernel = fsum(40000/(6*(((2*i+1)*pi/6)**2+10000)) for i in range(16384))
R, velocity, eps = .00037, .001, .0001
V = .00125*(.006-.0012-.000015-sqrt(.02544/.0025))**2
density = V+velocity**2/2+R
pressure = -V+velocity**2/2+R/3
radius = (density-density**2-3*(1+density)*pressure)**(-.5)
losses = []
for length in (1+eps, 1-eps):
    amplitude = velocity**2/3*8*kernel/length*eps*(1+density+8/(24*R*radius**2))
    losses.append((amplitude/9)**2/(40/(243*radius**4)))
assert 4.485e-11 < losses[0] < losses[1] < 4.495e-11
print("Square completion and analytic bounds passed. Linear loss bracket", losses)
