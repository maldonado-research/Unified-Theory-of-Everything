"""Exact rational endpoint bounds and symbolic identities in MASS.md."""
from fractions import Fraction as F

import sympy as sy

if not __debug__:
    raise RuntimeError("Enable assertions")

V, u, R, H, x, M, c, g, D = sy.symbols("V u R H x M c g D")
e = V + R + u**2/2
p = -V + u**2/2 + R/3
L = e-e**2-3*(1+e)*p
mass_eq = H**2+x-M*x**2-e*(2+e)
assert sy.expand(L-(1+e)*(4*V-u**2)+2*e**2) == 0
assert sy.expand(L.diff(R)+3*u**2+4*R) == 0
assert sy.expand(mass_eq.subs(x,L).diff(R)
                 +(3*u**2+4*R)*(1-2*M*L)+2*(1+e)) == 0
assert sy.expand(L-x-2*H**2-(x-2*M*x**2-(1+e)*(3*u**2+4*R))
                 +2*mass_eq) == 0
W = c**4*(D-V)+V
dot_W = W.diff(c)*H*c+W.diff(D)*(-H*(3*u**2+4*R))+W.diff(V)*g*u
assert sy.expand(dot_W.subs(D,e)+c**4*H*u**2-(1-c**4)*g*u) == 0

crest, m, speed = map(F, ('.01272','.0025','.001'))
r, s = map(F, ('3.18998432','3.18998433'))
assert r*r < 2*crest/m < s*s
vlo,vhi = [m*(i+F('.001215')-F('.006'))**2/2 for i in (r,s)]
def critical(data):
    lo = vlo+speed**2/2+data
    hi = vhi+speed**2/2+data
    kl = (1+lo)*(4*vlo-speed**2)-2*hi**2
    kh = (1+hi)*(4*vhi-speed**2)-2*lo**2
    assert 0 < kl <= kh
    return kl,kh,(kl-hi*(2+hi))/kh**2,(kh-lo*(2+lo))/kl**2
kl,kh,ml,mh=critical(F('.00037'))
print("Original critical mass interval", float(ml), float(mh))
assert F('9.50646') < ml <= mh < F('9.50648')
left,right = F('.000504'),F('.000519')
a,b = critical(left),critical(right)
assert a[2] > F('9.402') and b[3] < F('9.391')
assert F('4.4259')**2*a[1] < 1 < F('4.4261')**2*b[0]
assert 2*F('9.402')*a[1]<1 and 2*(1+vlo)>F('2.02')
print("Retuned R interval",float(left),float(right))

# Bound the contraction work from cutoff through the shoulder.
I=F('.000135')+8*F('.028')*F('.00003')
Ix=F('.162')**2*F('.0165')+F('.004')**2*F('.044')
start=F('.01303')-crest+F('.017')*(3*I+2*Ix+4*F('.00022')*F('.044'))
assert start < F('.000333')
vmin=crest-F('.008')*F('.00903')
assert vmin > F('.0126')
A=F('4.7')
x0,x1=1/A**2,F('.0496')
cap=F('.000344')
k=cap+crest-vmin
def energy(y):
    return vmin+A**4*y**2*k
def barrier(y):
    return F('9.402')*y**2-y+energy(y)*(2+energy(y))
assert barrier(x1)<0 and barrier(x0)<F('.0173')**2
assert max(y+2*barrier(y) for y in [x0,x1]) < x1
assert energy(x1)<F('.01315') and 2*k<F('.029')**2
assert 2*k*A**4*x1**2<F('.032')**2 and 1-1/(A**4*x1**2)<F('.167')
limit=F('.000333')+F('.0173')*F('.029')*F('.014')+F('.167')*F('.008')*F('.0025')
assert limit<cap
lower=(1+F('.0126'))*(4*vmin-F('.032')**2)-2*F('.01315')**2-x1
assert lower>F('.00024')
assert F('.0173')/lower<73 and F('4.49')**2*x1<1
print("Work upper bound, barrier at x1, acceleration floor",float(limit),float(barrier(x1)),float(lower))
