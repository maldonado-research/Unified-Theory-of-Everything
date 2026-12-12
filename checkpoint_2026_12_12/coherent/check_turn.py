"""Outward rational comparisons for a full-circle finite first turn."""
from fractions import Fraction as Q
from math import isqrt
from sympy import symbols, expand

if not __debug__:
    raise RuntimeError('Keep assertions enabled')

def r(s):
    return Q(str(s))

def up(x):
    return -((-x*10**12)//1)/Q(10**12)

def root(x):
    return Q(isqrt(int(x*10**24))+1, 10**12)

# All inequalities use decimal inputs, without floating-point arithmetic.
a,H,e,mu,j,x,u,rho,V,D,g,w = symbols('a H e mu j x u rho V D g w')
energy = V + (x*x+u*u)/2 + rho
work = 3*u*u + 2*x*x + 4*rho
de = D*u+x*(-2*H*x-w*u)+u*(w*x-D-(3*H+g)*u)+g*u*u-4*H*rho
assert expand(de + H*work) == 0
assert expand(work-4*(energy-V)-u*u) == 0
for k in (work, 4*e):
    dH = a**-2 - 2*mu*a**-4 - (1+e)*k - j*j
    dm = -2*a**4*(1+e+H)*j*j
    assert expand(2*H*dH-2*H/a**2-2*(1+e)*(j*j-H*k)-dm/a**4+4*H*mu/a**4)==0

# ANGLES, CONTROL and TWO bounds.
V, width, sh = r(.01272), r(.0012), r(.00003)
lo, hi, h0 = r(.01300), r(.01303), r(.01348)
assert 1/(1+(r(107.64)/250)**6) > r(.9936)
assert 1-r(.079258)*5600000**2/200**6/r(6.2) > r(.9936)
assert 2*lo*r(.9936) > r(.16)**2
T, h, E = r(.029), r(.017), r(.01308)
assert r(4.699)*(1-T*h) > r(4.69)
assert hi/(1-6*h*T) < E
assert h0 + T*6*(1+E)*E < h and T/r(4.69)**2 < lo
assert r(4.69)**2 > 2*r(9.45)

dt, speed = r(.000629), r(.162)
assert Q(22,7)/5000 < dt and 2*E < speed**2
assert speed*dt < width and 6*V/width**2 == 53000
assert (1+2*h*dt*speed/r(.16))/(1-dt*(53000*dt+1)) < r(1.03)
assert r(1.03)*dt*(53000*dt+1)+2*h*dt*speed/r(.16) < 1
assert dt*(53000*dt + 1 + 2*h) < r(.023)
assert dt*(53000*dt + 1 + 2*h)*speed/(1-2*h*T) < r(.004)
# Integrate in field position, with left and right endpoint bounds.
def potential(i):
    v = Q(i,16)
    return V*v*v*(3-2*v)
loss = width/16*sum(root(2*(E-potential(i))) for i in range(16))
assert loss < r(.000135)
floor = r(.01277)
assert lo*r(.9936)-r(.000135)-r(.004)**2/2 > floor
climb = width/16*sum(root(1/(2*(floor-potential(i)))) for i in range(1,17))
assert dt + climb < r(.025)
assert 2*(floor-V) == r(.01)**2
assert r(.01)*(1-8*r(.004))*r(.004) > sh
assert r(.0025)*2*V < r(.008)**2

# Contracting to the far edge of the shoulder.
# A tighter shoulder heat bound uses integral u dphi instead of a time box.
heat = r(.000135) + 8*r(.028)*sh
bath = (r(.0064)*hi + heat)/(1-4*h*T)
assert bath < r(.00023)
assert h0 + (1+E)*(3*heat+2*(speed**2*dt+r(.004)**2*T)+4*bath*T) < r(.0141)
assert E-V+r(.008)*sh < r(.00037)
assert 2*r(.00037) < r(.028)**2

# Post-shoulder bounds. All updates use upper bounds over entire time cells.
a, h, A, u = r(4.69), r(.0141), r(.00037), r(.028)
step, force, drag = r(.02), r(.008), r(7.95)
assert 8-3*h > drag and r(.01)*(1-8*r(.004)) > force/drag
for i in range(250):
    assert 0 < h <= r(.0141) and u >= force/drag
    a = -up(-a + step*r(4.7)*h)
    assert a > r(4.5) and r(4.7)**2 < 4*r(9.45)
    A = up((A+step*(h*u*u+force*u))/(1-4*h*step))
    assert A+V < r(.016)
    rate = a**-2 - 2*r(9.45)*a**-4 - r(1.016)*(4*A+u*u)
    assert rate > r(.0019)
    h = up(h-step*rate)
    u = up((u+step*force)/(1+step*drag))
    if h < 0:
        break
assert h < 0
assert i+1 == 221 and (i+1)*step+T <= r(4.449) and a > r(4.56029)
assert speed*T + r(.028)*5 < 3 and r(.0025)*3**2 < 2*V
print('Finite first turn, steps, time upper, radius lower', i+1, float((i+1)*step+T), float(a))
