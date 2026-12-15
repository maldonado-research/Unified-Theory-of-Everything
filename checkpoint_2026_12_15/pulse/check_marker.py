"""Arithmetic and right-hand onset coefficients for MARKER.md."""
from fractions import Fraction as Q
import json
from math import exp, log1p
from pathlib import Path

import sympy as sp

if not __debug__:
    raise RuntimeError("Enable assertions")


def zero(expression):
    assert sp.cancel(expression) == 0, expression


# Uniform comparison on the dormant branch of all the guarded launches.
loss = Q("0.01")
threshold = Q("0.0000024")
e_upper = Q("0.01303")
a0_lower = Q("4.699")
a_top = Q("4.7")
d_hi = 2*loss*Q("0.00882")*e_upper
m_hi, m_lo = Q("1.01"), Q("0.99")
assert d_hi < Q("0.000002299") < threshold*m_lo**2
X0_sq_lo = (a0_lower/a_top)**4 * Q("0.16088")**2
Xi_sq_lo = X0_sq_lo - 2*threshold*m_hi**2
assert Xi_sq_lo > 0
assert threshold*m_hi**2/(loss*Xi_sq_lo) < Q("0.0095")
assert Q("0.01227") < 4*threshold/(3*loss*2*e_upper)
assert 4*threshold/(3*loss*(X0_sq_lo-2*threshold)) < Q("0.01238")
assert 4*threshold*m_hi/(3*loss*Xi_sq_lo) < Q("0.01251")

# Before onset, the post-cutoff wall is a dormant radiation shell.
a_lo = Q("4.698")
assert a0_lower*(1-Q("0.017")*Q("0.01")) > a_lo
f_lo = 1+a_lo**2-Q("9.402")/a_lo**2
static_rate = Q("0.22")
assert 0 < a_top*Q("1.016")/f_lo < static_rate
span = static_rate * (m_hi-m_lo)*Q("0.01251")
gap = (a_lo-Q("4.6966"))/(1+a_top**2)
assert span < Q("0.000056") < Q("0.0000606") < gap
angular_rate = Q("1.014")
assert 1+1/(4*Q("9.391")) < angular_rate**2
assert angular_rate*static_rate*Q("0.01251")*Q("0.01")*48 < Q("0.0014")

# Label dependence and passive threshold crossing derivative.
lam, X, d, m, z, a, scale, width, P, x = sp.symbols(
    'lambda X d m z a M width P x', positive=True)
rat = sp.Rational
arg = 1-2*(z*m**rat(4, 3)-d)/X**2
gate = -sp.log(arg)/(2*lam)
zero(d+X**2*(1-sp.exp(-2*lam*gate))/2-z*m**rat(4, 3))
zero(sp.diff(gate, m)-4*z*m**rat(1, 3)/(3*lam*X**2*arg))

# The background angular perturbation of D/M^2 is initially -4z/3.
# Compare the two leading powers of the smoothstep directly.
t, slope = sp.symbols('tau slope', positive=True)
r = ((z+slope*t)*m**(-rat(4, 3))-z)/width
starter = P*x*scale*m**rat(2, 3)*(3*r**2-2*r**3)
F2 = 3*P*x*scale*(slope/width)**2
delay = 4*z/(3*slope)
zero(sp.expand(starter.subs(m, 1)).coeff(t, 2)-F2)
zero(sp.expand(sp.diff(starter, m).subs(m, 1)).coeff(t, 1)+2*delay*F2)

# Right-hand series. Only the first surviving coefficients are retained.
A, T, H, beta, h, K, mu = sp.symbols('A T H beta h K mu', nonzero=True)
C = 2*A**2*T/9
u = sp.integrate(A*t**2, t)
du = sp.integrate(-2*A*T*t, t)
chi = sp.integrate(du, t)
dr = sp.integrate(-(A*t**2*du-2*A*T*t*u), t)
zero(dr-3*C*t**5/2)
zero(dr+u*du)
dp = dr/3+u*du
zero(dp+C*t**5)
de = sp.integrate(-3*H*dp, t)
J = sp.integrate(-dp, t)
mom = sp.integrate(-dr/3+A*t**2*chi, t)
zero(mom-J-u*chi)
zero(de-H*C*t**6/2)
zero(de-3*H*J)
zero(-3*beta*J-K*mom/(3*h)-C*t**6*(-beta/2+K/(9*h)))

# Comoving density uses its conservation equation to avoid subtracting
# the two order-six terms of the shifted-gauge density.
q = K*a**2-3+6*mu/a**2
dotH = (1-2*mu/a**2)/a**2+3*beta*h
Delta = sp.integrate((9*h*beta+K-3*dotH)*J, t)
zero(Delta-C*q*t**7/(42*a**2))
# Independent coefficient recursion in the original two conservation
# equations. Keep the unknown next pressure coefficient arbitrary.
pressure6 = sp.symbols('pressure6')
energy6, momentum6 = H*C/2, C/6
psi_t6 = 3*beta*momentum6
energy7 = (-3*H*(energy6+pressure6)+3*dotH*C+3*h*psi_t6+K*momentum6)/7
momentum7 = (-3*H*momentum6-pressure6)/7
zero((energy7-3*H*momentum7-3*dotH*momentum6)*t**7-Delta)
normal = sp.integrate(-6*a*q*J, t)
zero(normal+6*a**3*Delta)
Y = sp.integrate(-normal, t)
zero(Y-C*q*a*t**8/56)

# The numerical example uses only the previously recorded cutoff values.
root = Path(__file__).resolve().parents[2]
path = root/'checkpoint_2026_12_12'/'autonomous'/'AUTONOMOUS.json'
row = json.loads(path.read_text())['guarded'][0]
assert row['name'] == 'center'
c0 = row['a']/4.7
X0, d0 = c0**2*row['x'], c0**4*row['D']


def crossing(factor):
    return -50*log1p(-2*(2.4e-6*factor**(4/3)-d0)/X0**2)


for factor, ref in ((.99, .00124722262), (1., .00137004740), (1.01, .00149328258)):
    ti = crossing(factor)
    assert abs(ti-ref) < 6e-12
    assert abs(d0+X0**2*(1-exp(-.02*ti))/2-2.4e-6*factor**(4/3)) < 2e-18
eps = 1.e-5
fd = (crossing(1+eps)-crossing(1-eps))/(2*eps)
assert abs(fd-.0123030434) < 1e-10
print("Marker bounds, timing, pressure, comoving density and wave onset passed")
