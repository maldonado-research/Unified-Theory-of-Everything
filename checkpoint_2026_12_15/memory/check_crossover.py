"""Uniform fixed-field onset and spectral crossover, CROSSOVER.md."""
import numpy as np
from scipy.special import sici
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
import sympy as sy

if not __debug__:
    raise RuntimeError("Enable assertions")

m,X,Y,z,t = sy.symbols('m X Y z t',positive=True)
Xi2 = (X**2+2*Y)*m**(-sy.Rational(4,3))-2*Y
assert sy.simplify((-5*Xi2.diff(m)/(8*Xi2)).subs(m,1)
                   -5*(1+2*Y/X**2)/6)==0
def moment(n):
    return sy.integrate(4*t**n*(1-t)**3,(t,0,1))

assert moment(1)==sy.Rational(1,5)
assert moment(2)==sy.Rational(1,15)
assert moment(4)==sy.Rational(1,70)
# Check the elementary sine integral that gives the crossover derivative.
p = t*(1-t)**3
primitive = sum([(-1)**j*p.diff(t,2*j+1)*sy.sin(z*t)/z**(2*j+2)
                 -(-1)**j*p.diff(t,2*j)*sy.cos(z*t)/z**(2*j+1) for j in range(3)])
N = z*z+z*sy.sin(z)-4*(1-sy.cos(z))
assert sy.simplify(primitive.diff(t)-p*sy.sin(z*t))==0
assert sy.simplify(primitive.subs(t,1)-primitive.subs(t,0)-6*N/z**5)==0
assert all(N.diff(z,j).subs(z,0)==0 for j in range(4))
assert sy.simplify(N.diff(z,4)-z*sy.sin(z))==0
assert sy.simplify(N.diff(z)-(2*z+z*sy.cos(z)-3*sy.sin(z)))==0


def ratio(a,n=48):
    u,w = leggauss(n)
    v = (u+1)/2
    return 20/np.pi*(sici(a*v)[0]*v*(1-v)**3)@w


def energy(a):
    u,w = leggauss(48)
    y = (u+1)/2
    return 4.5*w@(y**8*ratio(a*y[:,None]))


def discrete(a,count):
    # Leading clock only. Compare directly to a finite K derivative.
    u,w = leggauss(48)
    v = (u+1)/2
    omega = 2*np.pi/6*(np.arange(count)+.5)
    weights = 4*100**2/(6*(100**2+omega**2))
    lag = a*v[:,None]/(2*np.pi*count/6)
    kernel = np.sin(omega*lag)@(weights*omega)
    return 10*w@(v*(1-v)**3*kernel)/100**2


for a in (.1,1,3,6,12,30):
    r,g = ratio(a),energy(a)
    assert 0<g<r<1 and abs(r-ratio(a,72))<1.e-12
    print("Scaled argument, response and energy",a,r,g)
    for count in (4096,16384):
        b = a*6*100/(6*np.pi*count)+a**3/(504*np.pi*count**2)
        assert abs(r-discrete(a,count))<b
for f in (ratio,energy):
    for level in (.5,.9,.99):
        root = brentq(lambda a:f(a)-level,.1,30.)
        print(f.__name__,level,root)
