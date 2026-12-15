"""Finite oscillator inequality and the same-energies test in BUDGET.md."""
from fractions import Fraction as Q

import numpy as np
import sympy as s

if not __debug__:
    raise RuntimeError('Enable assertions')

# Exponential convolution against ds/2 plus both endpoint masses 1/200.
D,t,x=s.symbols("D t x",positive=True)
left=s.integrate(50*s.exp(-100*(t-x)),(x,0,t))
right=s.integrate(50*s.exp(-100*(x-t)),(x,t,D))
assert s.simplify(left+right+(s.exp(-100*t)+s.exp(-100*(D-t)))/2)==1
a,b=s.symbols("a b",real=True)
assert s.expand(a*a*(D/2+s.Rational(1,100))+
                2*a*(b-a/100)+100*(b-a/100)**2-a*a*D/2-100*b*b)==0
# Uniform kernel constants. The tail is a sum of positive weights.
min_omega=2*Q('3.14')*(16384+Q(1,2))/Q('6.006')
assert min_omega>17000
tail=Q('6.006')*10000/Q('3.14')**2/(16384-Q(1,2))
assert tail<Q('.373')
perturb=Q(400,2**49)+101*(1+Q('5.5'))*Q('1e-8')
assert 2*perturb<Q('.000014')
eps=Q('.0038')
assert tail*(Q(1,100)+1/min_omega)+perturb*Q('2.76')<eps

# Check the exclusion by a positive derivative and a strict endpoint bound.
D=Q('3.25')
I=Q('.01675')
M=Q('.02')
emax=Q('.00008615')
z=Q('.0255')
A=D+Q('.000028')*(D/2+Q('.01'))**2
B=2*Q('100.000014')
r=I-z/100-eps*M
assert r>0 and z*z/B+r*r/A>emax
assert z/B>r/(100*A)
# Constant drive with K=K_exp plus L1 error below .001.
assert 100*D>10 and Q(1,2)**10<Q('.001')
assert (I/D)**2*(D-Q('.01')*(1-Q('.001'))+Q('.001')*D)<emax
# On 0 <= y <= pi/2 use the seventh degree lower polynomial for sine.
# Sum only the first 300 nonnegative contributions.
aligned=Q()
for j in range(300):
    m=2*j+1
    residue=(13*m)%48
    y=Q('3.14159')*min(residue,48-residue)/48
    sin_lo=y-y**3/6+y**5/120-y**7/5040
    omega_hi=m*Q('3.14160')/6
    assert 0<sin_lo<=1
    aligned+=I*40000/(6*(omega_hi**2+10000))*sin_lo/(omega_hi*D/2)
assert aligned>Q('.028')

# Pole readout, using the exact potential on the smooth branch.
radius=Q('4.6')
c=radius/Q('4.7')
R=Q('.00037')
lap=Q('.000067')
phi=Q('.00725')
assert c**4*R>emax
assert Q('2.8284')**2<8<Q('2.8285')**2
assert phi-I/Q('2.8284')>Q('.00123')
lo,hi=Q('3.18998'),Q('3.19000')
assert lo**2<2*Q('.01272')/Q('.0025')<hi**2
kinetic=I**2/(16*D**2*c**2)
for barrier in (lo,hi):
    V=Q('.00125')*(barrier-phi+Q('.001215'))**2
    e,p=V+kinetic+R,-V+kinetic+R/3
    assert 4+e-3*p>0  # derivative of the curvature term with respect to V
    geom=e-e*e-3*p-3*e*p-1/radius**2
    assert geom-Q('2.8285')*z*lap/(4*c**4*R)>Q('.00018')
    assert geom-Q('2.8284')*Q('.028')*lap/(4*c**4*R)<-Q('.00015')

# Direct analytic Fourier integrals for the constant input.
omega=(2*np.arange(16384)+1)*np.pi/6
weights=40000/(6*(omega**2+10000))
pairs=float(I/D)*np.sqrt(weights)*np.expm1(1j*omega*float(D))/(1j*omega)
turned=np.abs(pairs)
E=np.sum(turned**2)/2
Z,Zalign=np.sqrt(weights)@pairs.real,np.sqrt(weights)@turned
assert E<float(emax) and Z<float(z) and Zalign>float(aligned)
assert abs(E-.5*np.vdot(pairs,pairs).real)<1.e-18
print('Constant drive energy, response and aligned response',E,Z,Zalign)

# Orthogonal energy in a cluster of nearly equal frequencies, RELATED.md.
assert 101*Q('.02')**2*Q('3.25')**2*Q('1e-8')**2/2<Q('2.2e-17')
p,q=s.symbols('p q')
P=(p,q,1-p-q)
F=s.symbols('x0 x1 x2',real=True)
mean=sum(pi*fi for pi,fi in zip(P,F))
var=sum(pi*(fi-mean)**2 for pi,fi in zip(P,F))
assert s.expand(var-sum(P[i]*P[j]*(F[i]-F[j])**2
                        for i in range(3) for j in range(i)))==0
