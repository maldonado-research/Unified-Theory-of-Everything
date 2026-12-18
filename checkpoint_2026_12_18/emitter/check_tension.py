"""Coercive edge interval, all spatial minors, and a conserved test profile."""
from itertools import combinations
import sympy as s
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.special import expit

if not __debug__:
    raise RuntimeError("Enable checks")

x = s.Symbol('x',real=True)
k = [1,x,x,x]
b = s.symbols("b:16")
grad = s.Matrix(4,4,b)
energy = sum(k[i]*grad[i,j]**2 for i in range(4) for j in range(4))/2
for i,j in combinations(range(4),2):
    energy -= (k[i]+k[j]-1)*(grad[i,i]*grad[j,j]-grad[i,j]*grad[j,i])
H = s.hessian(energy,b)
d = [0,5,10,15]
A = H.extract(d,d)
assert s.factor(A.det()-(3*x-1)**2*(2-3*x-3*x**2))==0
for i,j in combinations(range(4),2):
    pair = [4*i+j,4*j+i]
    assert all(H[a,t]==0 for a in pair for t in range(16) if t not in pair)
    expected = x-x*x if i==0 else x*x-(2*x-1)**2
    assert s.expand(H.extract(pair,pair).det()-expected)==0
assert H.subs(x,s.Rational(2,5)).is_positive_definite
assert not H.subs(x,1).is_positive_definite
assert not H.subs(x,s.Rational(1,3)).is_positive_definite
assert A.subs(x,(s.sqrt(33)-3)/6).det().simplify()==0


def ramp(z):
    u = np.clip(z,1e-8,1-1e-8)
    return expit(1/(1-u)-1/u)


# Work from either endpoint inward. Keep the bump outside the readout region.
for edge,sign in [(4.65,1),(4.6935,-1)]:
    y = np.linspace(0,.005,20001)
    r = edge+sign*y
    f = 1+r*r
    c = 1/(8*f)
    p = r*r/(3*f)
    w = r**3*np.sqrt(f)
    rho = ramp(y/.001)
    chi = 1-ramp((y-.00023)/.00023)
    bump = ramp((y-.002)/.0005)*ramp((.004-y)/.0005)

    def moment(g):
        return cumulative_simpson(3*w/r*rho*g,x=y,initial=0.)

    correction = moment((p+3*c/5)*chi)[-1]/moment(bump)[-1]
    tang = p-(p+3*c/5)*chi+correction*bump
    tau = sign*moment(tang-p)/w
    subset = rho>1.e-7
    rad = tau[subset]/rho[subset]
    assert abs(tau[-1])<1e-15 and correction>0
    assert np.min(c[subset]+rad)>0 and np.min(c+tang)>0
    assert np.min(1-rad-3*tang[subset]-3*c[subset])>0
    assert np.max(-sign*tau)>1e-8 and np.min(-sign*tau)>-1.e-15
    residual = sign*np.gradient(tau,y,edge_order=2)+(rho+tau)*r/f+3/r*(tau-rho*tang)
    assert max(abs(residual))<2e-6
    print(edge, correction, max(abs(residual)))
