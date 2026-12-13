"""Exact sufficient bounds on the kernel and nonlinear turn in TURN.md."""
from fractions import Fraction as Q
from math import factorial,isqrt
from sympy import symbols, expand

if not __debug__:
    raise RuntimeError('Keep assertions enabled')


def r(x):
    return Q(str(x))


def up(x):
    return Q(-((-x*10**12)//1),10**12)


def exp_lb(x,k):
    return sum(x**i/factorial(i) for i in range(k+1))


def root(x):
    return Q(isqrt(int(x*10**24))+1,10**12)


# Coordinate conventions for the continuum and the comoving momentum.
c,u,Z,Y,F,g,L,B,P,err,drive=symbols('c u Z Y F g L B P err drive')
assert expand(Z*(drive-Z)-(Z/L)*L*(drive-Z))==0
Pprime=c**4*F-g*(Z+err)
Zprime=L*(g*P/c**2-Z)
assert expand(Pprime-g/L*Zprime-c**4*F+g*err+g*g*P/c**2)==0
assert expand(Y*(drive-B*P)+P*B*Y-Y*drive)==0

# Dirichlet test on the positive half-integer cosine sum and image errors.
T,N,rate=6,16384,100
C=r(6)*rate**2/r(3.14)**2
assert C/(N-Q(1,2))<r(.372)
assert C/N**2<r(2.27e-5)
assert exp_lb(Q(13),20)>180000
trunc=r(.372)*r(.0001)+3*r(2.27e-5)*13
# First images at least 0.5 away, both tails including geometric denominator.
image=4*r(5.5)*rate*Q(1,2**50)
tol=r(.001)
assert trunc+image<tol

# Trigger through W, corresponding to guarded, instantaneous transfer.
M,T0,E,H,w,Vb,W = r(1.0043),r(.044),r(.013089),r(.017),r(.0012),r(.01272),r(4e-5)
U=r(.162)
cap=M*M*(1+tol)
assert cap<r(1.011)
assert ((r(4.7)/r(4.69))**4)*(1+tol)<cap
assert (3*H+cap)*r(.00125)+53000*r(.00125)**2<Q(1,2)
acc=50*r(.949)*r(.1589)-53000*W*r(.136)-cap*U
assert acc>r(2.56)
assert r(2.56)*r(.0021)**2/2>W*r(.136)
loss=r(.00127)
assert r(.16088)*loss-loss**2/2-cap*U*W-3*Vb*(W/w)**2>r(.016)**2/2
assert r(.0108)+r(.00125)+r(.0021)+r(.9)*W/r(.016)<r(.0165)

# Upper Riemann bounds for dissipation and crossing time.
def V(i):
    s=Q(i,16)
    return Vb*s*s*(3-2*s)


floor=r(.01277)
I=r(.000135)
assert w/16*sum(root(2*(E-V(i))) for i in range(16))<I
assert r(.9955)*r(.013)-cap*I-r(.004)**2/2>floor
assert w/16*sum(root(1/(2*(floor-V(i)))) for i in range(1,17))<r(.0231)
assert 2*(floor-Vb)==r(.01)**2
G=r(2.829)
assert G**2>8 and G*r(.028)<U
assert cap*U*G<r(.47)
assert (r(.01)-r(.004)*r(.47))*r(.004)>r(.00003)
assert (r(.01)-r(.004)*r(.47))*(r(4.69)/r(4.7))**3>r(.008)
assert r(.0165)+r(.0231)+r(.004)<T0
assert 2*Vb*r(.0025)<r(.008)**2
assert E-Vb+r(.008)*r(.00003)<r(.00037)
assert 2*r(.00037)<r(.028)**2
heat=I+8*r(.028)*r(.00003)
ix=U**2*r(.0165)+r(.004)**2*T0
bath=(r(.0045)*r(.01303)+r(.01)*ix)/(1-4*H*T0)+cap*heat
assert bath<r(.00022)
assert r(.01348)+(1+E)*(3*heat+2*ix+4*bath*T0)<r(.0149)

# Cone for the auxiliary Drude variable, including finite kernel errors.
cmin=r(.95)
assert r(4.54)/r(4.7)>cmin and r(4.844)/cmin<r(5.5)
assert G*r(.035)<U and U*r(.001)*G/cmin**4<r(.0006)
s=22
assert s*r(.008)>U
assert rate*(G/cmin**2-s)+G*s*s<0
assert cmin**4*r(.0025)*r(3.17)>G*U*tol
assert (1-G*s/rate)*cmin**3>r(.32)
assert r(.008)+G*U*tol/cmin<r(.0086)
assert (r(3.17)+r(.009)+r(.000015))**2<2*Vb/r(.0025)
assert r(4.7)**2<4*r(9.391)
# Contraction until the first zero. Round toward weaker bounds.
b,h,delta=r(4.69),r(.0149),r(.02)
accum=Q(0)
Wbar=r(.028)
for i in range(240):
    assert 0<h<=r(.0149)
    end=delta*(i+1)
    b=-up(-b+delta*r(4.7)*h)
    disp=(r(.028)+r(.0086)*end)/8
    assert disp<r(.009) and b>r(4.542)
    A=up((r(.00037)+(r(.008)+r(.016)*r(.035))*disp+4*accum)/(1-4*h*delta))
    assert A<r(.00051) and A+Vb<r(.016) and 2*A<r(.035)**2
    assert Wbar>=r(.0086)/8
    upper=min(r(.035),Wbar/r(.32))
    lower=b**-2-2*r(9.402)*b**-4-r(1.016)*(4*A+upper**2)
    assert lower>r(.00226)
    accum=up(accum+delta*h*A)
    Wbar=up((Wbar+delta*r(.0086))/(1+8*delta))
    h=up(h-delta*lower)
    if h<0:
        break
assert h<0 and end+T0<=r(4.824)
print('Turn cells',i+1,'radius floor',float(b),'time ceiling',float(end+T0))
print('Finite kernel, impulse, radiation work and first-turn inequalities passed')
