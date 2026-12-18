"""A compact finite-jet extension, the L-infinity switch and nonlinear gains."""
from math import factorial
import sympy as sp

if not __debug__:
    raise RuntimeError("Enable checks")

# The wave jet is a spatial differential operator on the initial p.
# Build its rows symbolically for an arbitrary static potential.
x,t = sp.symbols('x t', real=True)
V = sp.Function('V')(x)
p = sp.Function('p')(x)
order = 6
jet = [p,-p.diff(x)]
for j in range(2,order+1):
    jet.append(sp.expand(jet[-2].diff(x,2)-V*jet[-2]))
shifts = list(range(-3,4))
inverse = sp.Matrix([[i**j for i in shifts] for j in range(order+1)]).inv()
poly = 0
for b in range(order+1):
    terms = [sp.expand(jet[d+b]).coeff(p.diff(x,d))*factorial(d)/factorial(d+b)
             if d+b<=order else 0 for d in range(order+1)]
    coeff = inverse*sp.Matrix(terms)
    if b==0:
        assert list(coeff)==[0,0,1,0,0,0,0]
    for w,i in zip(coeff,shifts):
        poly += w*t**b*sum((i*t)**d*p.diff(x,d)/factorial(d) for d in range(order-b+1))
poly = sp.expand(poly)
for j in range(order+1):
    assert sp.expand(poly.coeff(t,j)*factorial(j)-jet[j])==0
# Independent substitution into the wave operator to order four.
residual = sp.expand(poly.diff(t,2)-poly.diff(x,2)+V*poly)
assert all(residual.coeff(t,j)==0 for j in range(order-1))

# Supremum cost of Q''' with Q,Q',Q'' clamped at both ends.
a,b = sp.Rational(1,4),sp.Rational(3,4)
w = (t-a)*(t-b)/2
def signed_integral(f):
    return sp.integrate(f,(t,0,1))-2*sp.integrate(f,(t,a,b))
assert [signed_integral(y) for y in (1,t,(1-t)**2/2,w)]==[0,0,sp.Rational(1,32),sp.Rational(1,32)]
v = 16*(t**2-2*(t-a)**2)
assert v.subs(t,a)==v.subs(t,b)==1 and v.diff(t,2)<0

# Free oscillator ellipse and local derivative of the readout.
A,B,om,N,G = sp.symbols('A B omega N G', positive=True)
u = om*N*t
q = sp.Matrix([A*sp.sin(u),B*sp.cos(u)])
velocity = q.diff(t)/N
E = (velocity.dot(velocity)+om**2*q.dot(q))/2
assert sp.trigsimp(E-om**2*(A*A+B*B)/2)==0
dT = sp.Matrix([1/(om*N*A*sp.cos(u)),0])
assert sp.trigsimp(dT.dot(velocity)-1/N)==0
# In the signal window, A = (1+alpha) sup|S'|/(omega N G).
# The angular readout derivative approaches G and the transverse derivative
# goes to zero when B/A=sqrt(b/L) and alpha=(b/L)^(1/4).
e = sp.symbols('e',positive=True)
speed_cost = ((1+e)**2*(1+e**4))/2
gain2 = (1/sp.cos(sp.pi*e**4)**2 + (8*sp.pi*e**2)**2)/(1+e)**2
assert sp.limit(speed_cost,e,0)==sp.Rational(1,2)
assert sp.limit((gain2-1)/e,e,0)==-2
print("Arbitrary static V, six matched derivatives, sharp switch 32 and gain cost 1/2")
