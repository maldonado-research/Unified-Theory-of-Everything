"""Exact outward comparisons for POLE.md, using model units."""
from fractions import Fraction as Q
from math import isqrt
import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def r(x):
    return Q(str(x))


def up(x):
    return Q(-((-x*10**12)//1), 10**12)


def root(x):
    return Q(isqrt(int(x*10**24))+1, 10**12)


# Traced Gauss polynomial, effective mass derivative and scalar work.
e, p, w, u, v, R, G, a, h, B, M, x, F, b = s.symbols('e p w u V R G a h B M x F b')
E = v + u**2/2 + R
P = -v + u**2/2 + R/3 - w/6
L = (E+w/2)*(1-E-w/2)-3*(1+E+w/2)*P+3*u**2*w-w**2
L0 = 4*v+2*v**2-2*(E-v)**2-(1+E)*u**2
assert s.expand(L-L0-(1+v+2*u**2-R)*w+w**2)==0
edot = h*(3*u**2+4*R)+u*G
udot = b*x+F+G+3*h*u-p
assert s.expand(p*u+u*udot+4*h*R-(b*x+F)*u-edot)==0
hdot = a**-2+2*h**2-L0+B
mass = a**4*(h**2+a**-2-e*(2+e))
rate = -h*a*mass.diff(a)+mass.diff(e)*edot+mass.diff(h)*hdot
assert s.expand(rate.subs(e,E)-2*a**4*(h*B-(1+E)*u*G))==0
assert s.expand(hdot+a**-2-2*mass.subs(e,E)/a**4-(1+E)*(3*u**2+4*R)-B)==0

# From cutoff through the shoulder.
t, H, emax, U, gap = r(.044), r(.017), r(.0131), r(.162), r(.001)
ep, late = r(.0002), r(.0006)
Vb, W, crest, g = r(.01272), r(.00004), r(.0012), r(2.829)
assert g*g>8
assert r(4.699)*(1-H*t)>r(4.69)
assert (r(.01303)+gap*U*t)/(1-6*H*t)<emax and 2*emax<U**2
assert r(.01348)+ep+t*(1/r(4.69)**2+2*H**2+2*emax**2+r(1.014)*U**2)<H
assert 4*Vb+2*Vb**2-1/r(4.7)**2<r(.006)
assert r(.0134)-ep-r(.006)*t>r(.005)
c0, c1 = r(.994), r(1.0035)
assert c0**3*r(1.01)<(r(4.69)/r(4.7))**3 and c1**3*r(.99)>1
assert r(.993)<c1**-2 and c0**-2<r(1.013)
cap=r(1.03)
assert c1*r(1.001)/c0**4<cap and c1*U<r(.163)

# Starter and guarded profile area.
pre, ramp, launch, out = r(.0096), r(.00082), r(.00135), r(.0141)
xmin, xmax = r(.16088), r(.16144)
assert r(.01)*c0**4*xmin**2*pre>r(2.4e-6)
assert r(.01)*c0**4*r(.1589)**2*ramp>r(2e-7)
stretch=1/(1-(2*H-r(.01))*out)
scale=stretch/c0**2
assert scale<r(1.013) and xmax*(stretch-1)<r(.00006)
assert xmin-scale*(r(.00856)*r(.161)+50*r(.136)*W)>r(.1589)
assert (3*H+cap)*ramp+53000*ramp**2<Q(1,4) and ramp*U<crest
assert 50*r(.993)*r(.949)*r(.1589)-53000*W*r(.136)-cap*U-gap>7
assert 7*launch**2/2>W*r(.136)
loss=r(.00126)
assert r(.993)*r(.00856)*r(.161)-r(.00006)>loss
assert xmin-scale*r(.162)>-r(.0033) and stretch*xmax-r(.993)*r(.161)<r(.0033)
assert r(.0033)/(1-2*H*t)<r(.004)
assert xmin*loss-loss**2/2-(cap*U+gap)*W-3*Vb*(W/crest)**2>r(.016)**2/2
assert pre+ramp+launch+r(.9)*W/r(.016)<out

# Monotone upper sums and shoulder.
def pot(i):
    y=Q(i,16)
    return Vb*y*y*(3-2*y)


floor, work=r(.01277), r(.000135)
assert crest/16*sum(root(2*(emax-pot(i))) for i in range(16))<work
assert r(.9955)*r(.013)-cap*work-r(.004)**2/2-gap*crest>floor
assert crest/16*sum(root(1/(2*(floor-pot(i)))) for i in range(1,17))<r(.0231)
assert 2*(floor-Vb)==r(.01)**2
assert emax-Vb+r(.008)*r(.00003)<r(.0004)
assert 2*(emax-Vb+r(.008)*r(.00003))<r(.028)**2
assert g*r(.028)<U and gap+g*cap*U<r(.5)
assert (r(.01)-r(.004)*r(.5))*r(.004)>r(.00003)
assert 22*c0**3*r(.008)>r(.163)
assert out+r(.0231)+r(.004)<t
assert r(9.402)+2*r(4.7)**4*(H*ep+r(1.014)*gap*U*t)<r(9.42)
assert (2*r(9.42)/r(4.69)**2-1)/r(4.7)**2<-r(.006)
heat=work+8*r(.028)*r(.00003)
ix=U**2*out+r(.004)**2*t
bath=(r(.0045)*r(.01303)+r(.01)*ix)/(1-4*H*t)+cap*heat
assert bath<r(.00022)
assert r(.01348)+ep+r(1.014)*(3*heat+2*ix+4*bath*t)-r(.006)*out<r(.0149)

# Envelope throughout the first five units.
lo, hi, ca = r(.95),r(1.07),r(1.011)
assert (r(4.53)/r(4.7))**3>lo**3*r(1.01)
assert (5/r(4.7))**3<hi**3*r(.99)
assert 5/lo<r(5.5)
assert 4*Vb+2*Vb**2-Q(1,25)<r(.01121)
assert r(.0134)-ep-late-r(.006)*r(2.1)==0
assert r(4.7)/(1-2*late*3-r(.01121)*9/2)<5
assert r(4.7)/(1-2*late*5)<r(4.73)
assert (r(4.73)/r(4.7))**3<ca**3*r(.99)
err=r(.000163)
assert g*hi*r(.038)<r(.163)
assert 100*(g/lo**2-22)+g*22**2<0
assert lo**4*(r(.007925)-gap)>g*err
assert (1-g*22/100)*lo**3>r(.32)
for c,pump,decay in [(ca,r(.0099),r(7.7)),(hi,r(.0116),r(6.5))]:
    assert c**3*r(.009)+g*err/lo<pump and 8/c**3>decay
assert c1**3*r(.028)<r(.029)
assert (r(.029)+5*r(.0116))/8<r(.011)
assert r(.0025)*(r(3.17)+r(.011)+r(.00003))**2<2*Vb<r(.008)**2/r(.0025)
A=r(.00065)
assert (r(4.73)/r(4.53))**4*(r(.0004)+(r(.009)+r(.016)*r(.038))*r(.011))<A
assert 2*A<r(.038)**2 and Vb+A<r(.014)
assert Vb-r(.008)*r(.00003)>r(.0127196)

# Positive upper comparison, rounded outward at every step.
b, j, l, dt = r(4.69), r(.0149)+late, r(.029), r(.01)
for i in range(490):
    assert 0<j<=r(.0155)
    end=dt*(i+1)
    b=-up(-b*(1-j*dt))
    assert b>r(4.537)
    V=r(.0127196)-r(.008)*(r(.029)+r(.0099)*end)/8
    speed=min(r(.038),l/r(.32))
    d=4*V+2*V**2-b**-2-2*max(j,2*late)**2-2*A**2-r(1.014)*speed**2
    assert d>r(.0023)
    assert l>=r(.0099)/r(7.7)
    l=up((l+dt*r(.0099))/(1+dt*r(7.7)))
    j=up(j-dt*d)
    if j<0:
        break
assert i+1==487 and j<0 and end+t<=r(4.914)
assert r(4.914)+r(.00015)/r(.002)<5
assert r(.029)/(1+r(6.5)*dt)**205+r(.0116)/r(6.5)<r(.006)*r(.32)
V=r(.01263)
assert r(.0127196)-r(.008)*r(.011)>V
assert 4*V+2*V**2-r(4.53)**-2-2*r(.00135)**2-2*A**2-r(1.014)*r(.006)**2>r(.002)
print('Comparison cells',i+1,'effective length floor',float(b),'time ceiling',float(end+t))
print('Worldline launch, curvature residual, work and expansion comparisons passed')
