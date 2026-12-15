"""Degenerate homogeneous limit, cap and fold in NEAR.md."""
from fractions import Fraction as Q

import numpy as np
import sympy as sy
from scipy.optimize import brentq

if not __debug__:
    raise RuntimeError("Enable assertions")


def zero(a):
    assert sy.expand(a) == 0, a


# Conserved mass diagnostic in homogeneous evolution.
a,H,e,p,r,V1,V2,u = sy.symbols("a H e p r V1 V2 u")
mass = a*a+a**4*(H*H-e*(2+e))
L = e-e*e-3*(1+e)*p
zero(sy.diff(mass,a)*a*H+sy.diff(mass,H)*(L-1/a**2-2*H*H)
     -sy.diff(mass,e)*3*H*(e+p))

# First variation of the averaged initial second derivative of Theta.
# At a homogeneous limiting slice w and w_dot start at second order.
d,z = sy.symbols("d z")
shape = z-sy.Rational(6,5)*z**2
lap = r*((6-8*z)*sy.diff(shape,z)+4*z*(1-z)*sy.diff(shape,z,2))
u1 = u-d*V1*shape/u
p1 = p-2*d*V1*shape
slope = V1+V2*d*shape
Lt = (1-2*e-3*p1)*u1*d*lap-3*(1+e)*u1*(d*lap-2*slope)
zero(Lt.subs(d,0)-6*(1+e)*u*V1)


def avg(poly):
    t = sy.Poly(poly,z)
    assert t.degree() <= 2
    return t.nth(0)+3*t.nth(1)/4+5*t.nth(2)/8


for expr in (shape,lap,sy.diff(Lt,d).subs(d,0)):
    zero(avg(expr))

# Recompute the limiting polynomials including the displacement z = d^4 Z.
k,koff,J,C,y,Z,s = sy.symbols("k koff J C y Z s")
x = 1+d*y
E = d**3
h = J/2+k*d/4
b = J+3*k*d/4
D = -C*d*(d**4*Z-s*d**8*Z*Z)
theta = E**2*(-h+b*x-(J+k*d)*x*x/2)+E*x*D
off = theta + E**2*(k-koff)*d*x*x/2
total = E**2*(x-1)*(h-J*x/2)
local_poly = -k*y/4-J*y**2/2-C*Z
total_poly = k*y/4-J*y**2/2
for expr,order,lead in ((theta,8,local_poly),(total,8,total_poly),(off,7,(k-koff)/2)):
    t = sy.Poly(expr,d)
    for j in range(order):
        zero(t.nth(j))
    zero(t.nth(order)-lead)
zero(local_poly.subs({Z:0,y:-k/(2*J)}))
zero(total_poly.subs(y,k/(2*J)))
vertex = {Z:k*k/(32*J*C),y:-k/(4*J)}
pair = sy.Matrix([local_poly,sy.diff(local_poly,y)])
for f in pair:
    zero(f.subs(vertex))
zero(pair.jacobian([Z,y]).det()-C*J)
assert Q(".0014")/4 - 2*Q(".000049") - Q("5e-7") > 0
print("Spherical mass, zero first-order mean, scaled roots and fold passed.")

# Evaluate limiting parameters independently using the root at A=0.
V1 = .0025*(.006-.001215-np.sqrt(2*.01272/.0025))
V = 200*V1**2


def state(R):
    e,p = V+.5e-6+R,-V+.5e-6+R/3
    r = e-e*e-3*(1+e)*p
    return e,p,r


def residual(R):
    e,p,r = state(R)
    return (r-e*(2+e))/r**2-9.39599058433817


R = brentq(residual,.0005,.00053,xtol=1.e-18)
e,p,r = state(R)
om = (2*np.arange(16384)+1)*np.pi/6
M = 8*np.sum(40000/(6*(om**2+10000)))*(4.7**2*r)**2
J = -6*(1+e)*.001*V1
C = -6*(1+e)*1.e-5*V1
k = 6*r*1.e-5*.001*(2+5*e+3*p+M/(4*R))
out = [J,k,C,k/(2*J),k/np.sqrt(32*J*C)]
np.testing.assert_allclose(out,[4.8408394e-5,.00151547657,4.8408394e-7,15.65303493,55.34183573],
                           rtol=1.e-8,atol=0)
print("J_*, k, C_*, time and cap coefficients",out)
