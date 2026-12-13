"""Rational inequalities for FAST.md, including the filter heat."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import sys

from sympy import symbols, diff, expand

if not __debug__:
    raise RuntimeError('Keep assertions enabled')


def r(x):
    return Q(str(x))


def smooth(x):
    return x*x*(3-2*x)


def exp_lower(x, terms):
    return sum(x**j/factorial(j) for j in range(terms+1))


# Total energy excluding the two heat baths. The mismatch energy is included.
H,u,x,T,Vp,D,R,g,B,b,k,M,hp,hd,l,tau = symbols('H u x T Vp D R g B b k M hp hd l tau')
gap = B-b
J = 1-k*gap*hd/M
dD = l*x*x/J
dQ = -2*H*k*gap**2-k*gap**2/tau-k*gap*M*(hp*u+hd*dD/M**2)
dnet = Vp*u+u*(B*x-Vp-(g+3*H)*u+k*gap*M*hp)+x*(-B*u-(l+2*H)*x)+dQ
assert expand((dnet + H*(3*u*u+2*x*x+2*k*gap**2)+g*u*u+dD+k*gap**2/tau)*J).cancel()==0

# Scales and profile derivatives.
W,G,A,rise = r(4e-5),r(.04),r(.161),r(2e-7)
L = W*(1-G)
K,tau,U,M,E = r(5e-14),r(1e-6),r(.162),r(1.0043),r(.013089)
X0,X1 = r(.16088),r(.16144)
lam = r(.01)
hd, hp = r(3.75e8),r(8.3e8)
assert 30*A/(16*L)+50 < 7912 and 75/rise==hd
# v(1-v)|1-2v| <= 1/8 by 2 sqrt(v(1-v)) |1-2v| <= 1/2
# and sqrt(v(1-v)) <= 1/2.
assert 60*A/(8*L**2)+75/W < hp
assert 1-K*7912*hd>r(.85)
assert hp*U+hd*lam*U**2/r(.85) < 135000000
err = tau*135000000
assert err==135 and K*err*hd<r(.003)
assert K*err*M*M*hp<r(.006)
heat = K*M**2*err*2*7912
Qmax = K*M**2*err**2/2
assert heat+Qmax<r(1.2e-7)
loss = r(.001282)
assert U*tau*7912 < loss

# Onset and first part of the climb.
assert lam*X0**2/M**2*r(.0094)>r(2.4e-6)
z = Q(1,8)
q1 = G+(1-G)*z
a1 = A*z**3*(10-15*z+6*z**2)
assert q1==r(.16) and X0-M*(a1+50*W*q1+loss)>r(.156)
assert lam*r(.156)**2/(M**2*r(1.003))>r(.00024)
t0 = r(.0006)
assert t0+53000*t0*t0<Q(1,2) and U*t0<r(.0012)
assert r(.156)>K*M*75/W
assert 50*M*U+r(.006)<r(8.2)
assert r(8.2)*t0*t0/2<G*W
assert exp_lower(Q(10),4)>100
assert 50*smooth(r(.00059)*r(.00024)/rise)*(1-smooth(q1))*r(.99)>36
acc=36*r(.156)-53000*q1*W-U-r(.006)
assert acc>r(4.8) and r(4.8)*r(.0017)**2/2>q1*W

# Passage and shoulder. The old integral comparisons use the same E.
T,T1 = r(.044),r(.0165)
assert X1*(1/(1-2*r(.017)*T1)-1)<r(.000091)
d = r(.0012)
assert a1-loss-r(.000091)>d
assert X0-M*(A+50*W/2+loss)>-r(.004)
assert X1/(1-2*r(.017)*T)-A+loss<r(.004)
vb,w = r(.01272),r(.0012)
assert X0*d-d*d/2-U*W-lam*U**2*T1/r(.997)-r(1.2e-7)-3*vb*(W/w)**2>r(.016)**2/2
assert r(.0094)+t0+r(.0017)+W*(1-q1)/r(.016)<T1
ix = U**2*T1+r(.004)**2*T
assert r(.9955)*r(.013)-r(.000135)-lam*ix/r(.997)-r(1.2e-7)-r(.004)**2/2>r(.01277)
assert T1+r(.0231)+r(.004)<T
# Tiny tail from W to the crest. It only decreases until the turn.
assert (w-W)/U > 100*tau
assert 7912*M/(2**100)<r(1e-25)
assert r(.01)*(1-8*r(.004))*r(.004)-r(1e-25)>r(.00003)
assert 2*vb*r(.0025)<(r(.008)-r(1e-24))**2
assert r(.0025)*r(3.17)>r(1e-24)
I = r(.000135)+8*r(.028)*r(.00003)
bath = (r(.0045)*r(.01303)+I+lam*ix/r(.997)+r(1.2e-7))/(1-4*r(.017)*T)
assert bath<r(.00022)
assert r(.01348)+(1+E)*(3*I+2*ix+4*r(.00022)*T)<r(.0149)
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'checkpoint_2026_12_12'/'autonomous'))
from check_return import turn
turn('.0149',228,'4.604','4.54965','.00242')
print('Normalized relaxation through the first turn including mismatch, heat and force bounds passed')
