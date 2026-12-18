"""Exact cap identities and gain bounds used in TAIL.md and COST.md."""
import sympy as sy
from math import pi,cos

a,c,t = sy.symbols('a c t',positive=True)
area = 2*sy.integrate(c*t,(t,0,a/c))+a*(1-2*a/c)
assert sy.simplify(area-(a-a**2/c))==0
assert sy.solve(area-1,c)==[a**2/(a-1)]
assert sy.factor(a**2/(a-1)-4)==(a-2)**2/(a-1)
assert sy.simplify(area.subs(a,c/2)-c/4)==0
print('trapezoid',area,'triangular area',c/4)
alpha = pi/32
assert pi/4<.9 and cos(2*alpha)>0
factor = (1+alpha**2)/cos(alpha)**2
assert 1.019<factor<1.020
print('clock multiplier',factor)
# The position-readout gain follows from complementary column bounds
# even for exactly parallel stress columns.
x,y,u = sy.symbols('x y u',real=True)
assert sy.trigsimp(x*x+y*y-(x*sy.sin(u)+y*sy.cos(u))**2-
                   (x*sy.cos(u)-y*sy.sin(u))**2)==0
# Check coefficients in the outgoing leading vector, after factoring u p'.
f,k = sy.symbols('f k',positive=True)
B,T,M,h = -(1+2*k/f),-2/f,1/sy.sqrt(f),-1/sy.sqrt(f)
assert sy.simplify(3*(B-k*T/3)**2-3*(1+4*k/(3*f))**2)==0
assert sy.simplify(2*k*(M*M+h*h)/3-4*k/(3*f))==0
assert sy.simplify(2*k*(k-3)*T*T/15-8*k*(k-3)/(15*f*f))==0
