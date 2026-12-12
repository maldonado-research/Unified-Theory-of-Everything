"""Rational bounds for the autonomous trigger and transfer proof."""
from fractions import Fraction as Q
from math import isqrt
from sympy import integrate, symbols, expand, diff

if not __debug__:
    raise RuntimeError('Keep assertions enabled')

def r(value):
    return Q(str(value))

def root(z):
    return Q(isqrt(int(z*10**24))+1, 10**12)

# Comoving switch, overlap and source cancellation.
a,H,e,j,x,D,rho,u,V,Vp,g,b,f,decay,L = symbols("a H e j x D rho u V Vp g b f decay L")
dx=2*f*j-f*f*x-2*H*x-decay*x-b*u
dD=decay*x*x-4*H*D-L
drho=(j-f*x)**2-4*H*rho+g*u*u+L
du=b*x-(3*H+g)*u-Vp
assert expand(x*dx+u*du+Vp*u+dD+drho-j*j+H*(3*u*u+2*x*x+4*(D+rho)))==0
assert expand(diff(D*a**4,a)*a*H+a**4*dD-a**4*(decay*x*x-L))==0
q=symbols("q")
h=30*q**2*(1-q)**2
s=q*q*(3-2*q)
assert integrate(h,(q,0,1))==1 and integrate(1-s,(q,0,1))==Q(1,2)
assert integrate(h,(q,0,Q(1,10)))==r(.00856)
assert 1-s.subs(q,r(.136))>r(.949)
assert r(.04)+r(.96)/10==r(.136)

# During loading and up to the shoulder.
lam=r(.01)
eta,emin,emax=r(.9955),r(.013),r(.01303)
assert (2*lam+r(.19)*(1-eta))*r(.00882)*emax < r(2.40e-6)
assert 2*lam*r(.00882)*emax < r(2.30e-6)
assert 2*eta*emin>r(.16088)**2 and 2*emax<r(.16144)**2
T,Hlim,E = r(.044),r(.017),r(.013089)
assert r(4.699)*(1-T*Hlim) > r(4.69)
assert r(4.69)**2>2*r(9.402)
assert emax/(1-6*T*Hlim)<E and 2*E<r(.162)**2
assert r(.01348)+6*(1+E)*E*T < Hlim
assert r(.01340)-T/r(4.69)**2 > lam/2
assert (r(4.7)/r(4.69))**2 < r(1.0043) and r(1.0043)**2 < r(1.009)

# Uniform bounds on the waiting, activation and transfer intervals.
W, max_t, c = r(.00004),r(.0165),r(.161)
assert (lam*r(.16088)**2/r(1.009)-r(.19)*r(2.75e-6))*r(.0108)>r(2.75e-6)
stretch = 1/(1-2*Hlim*max_t)
assert r(1.0043)*stretch < r(1.006)
assert r(.16088)-r(1.006)*(c*r(.00856)+100*W*r(.136))>r(.1589)
assert (lam*r(.1589)**2/r(1.009)-r(.19)*r(3.05e-6))*r(.00125)>r(3e-7)
assert r(.00125)+53000*r(.00125)**2 < Q(1,2)
assert r(.162)*r(.00125)<r(.0012)
acc = 20*r(.949)*r(.1589)-53000*W*r(.136)-r(.162)
assert acc>r(2.56) and r(2.56)*r(.0021)**2/2>W*r(.136)
assert r(.16144)*(stretch-1) < r(.000091)
loss = r(.00127)
assert c*r(.00856)-r(.000091)>loss
assert r(.16088)-r(1.006)*(c+100*W/2)>-r(.0032)
assert r(.16144)*stretch-c<r(.0032)
assert r(.0032)/(1-2*Hlim*T)<r(.004)
Vb,width = r(.01272),r(.0012)
assert 6*Vb/width**2==53000
smallV=3*Vb*(W/width)**2
net = r(.16088)*loss-loss**2/2-r(.162)*W-lam*r(.162)**2*max_t-smallV
assert net>r(.016)**2/2
assert r(.0108)+r(.00125)+r(.0021)+Q(9,10)*W/r(.016)<max_t

# Remaining climb, shoulder and contraction budget.
def potential(i):
    w=Q(i,16)
    return Vb*w*w*(3-2*w)

x2=r(.162)**2*max_t+r(.004)**2*T
heat=r(.000135)
assert width/16*sum(root(2*(E-potential(i))) for i in range(16)) < heat
floor=r(.01277)
assert eta*emin-heat-lam*x2-r(.004)**2/2 > floor
remaining = width/16*sum(root(1/(2*(floor-potential(i)))) for i in range(1,17))
assert remaining<r(.0231) and max_t+remaining+r(.004)<T
assert 2*(floor-Vb)==r(.01)**2
shoulder=r(.00003)
assert r(.01)*(1-8*r(.004))*r(.004)>shoulder
assert r(.0025)*2*Vb<r(.008)**2
assert E-Vb+r(.008)*shoulder<r(.00037) and 2*r(.00037)<r(.028)**2
I=heat+8*r(.028)*shoulder
bath=((1-eta)*emax+I+lam*x2)/(1-4*Hlim*T)
assert bath<r(.00022)
assert r(.01348)+(1+E)*(3*I+2*x2+4*r(.00022)*T)<r(.0149)
print('Both triggers, finite transfer and handoff to first-turn comparison passed')
