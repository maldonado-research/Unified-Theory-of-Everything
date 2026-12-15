"""Compensated scalar velocity change and the Gauss trace in RELATED.md."""
from fractions import Fraction as Q

import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def zero(expr):
    assert s.expand(expr) == 0, expr


# The scalar momentum of matter is Q_m. The total momentum includes the field.
u, V, R, H, du, dV, dR, F, Q_m, T, xi = s.symbols(
    "u V R H du dV dR F Q_m T xi")
e = u**2/2 + V + R
p = u**2/2 - V + R/3
h = e+p
E = u*du + dV*F + dR
dp = u*du - dV*F + dR/3
q = Q_m - u*F

# A time shift of the total energy and momentum must follow from the
# component transformations even with exchange force f.
f = s.Symbol("f")
ut = f - 3*H*u - dV
Rt = -4*H*R - u*f
et = u*ut + dV*u + Rt
pt = u*ut - dV*u + Rt/3
shift = {F: F-u*T, du: du-ut*T, dR: dR-Rt*T, Q_m: Q_m+4*R*T/3}
zero(et+3*H*h)
zero(q.xreplace(shift) - q - h*T)
zero(E.xreplace(shift) - E + et*T)
zero(dp.xreplace(shift) - dp + pt*T)
zero((E-3*H*q).xreplace(shift) - (E-3*H*q))

# Mixed Israel condition in tension units. A shift of the metric can
# alter the opposite momentum component. Neither component enters at
# first order in the trace. Include a trace-free spatial test as well.
a, mu, eps, j, shear = s.symbols("a mu eps j shear")
S = s.diag(-1-e-eps*E, *([p-1+eps*dp]*3))
S[0, 1], S[1, 0] = eps*q, eps*j
S[1, 1] += eps*shear
S[2, 2] -= eps*shear
K = -3*S + s.trace(S)*s.eye(4)
ricci = s.expand(-12 + s.trace(K)**2 - s.trace(K*K))
background = -12 + 12*(1+e)**2 - 18*(1+e)*h
zero(ricci.coeff(eps, 0) - background)
H2 = e*(2+e) + mu/a**4 - 1/a**2
Ht = 1/a**2 - 2*mu/a**4 - 3*(1+e)*h
zero(background - 6*(Ht+2*H2+1/a**2))

dricci = ricci.coeff(eps, 1)
ricci_t = (6*(1+e)-18*h)*et - 18*(1+e)*pt
zero(dricci - ((6*(1+e)-18*h)*E - 18*(1+e)*dp))
zero(dricci.xreplace(shift) - dricci + ricci_t*T)
zero((h*dricci + ricci_t*q).xreplace(shift) - (h*dricci + ricci_t*q))
exchange = {F: 0, du: xi, dR: -u*xi, Q_m: 0}
zero(E.xreplace(exchange))
zero(q.xreplace(exchange))
zero(dp.xreplace(exchange) - 2*u*xi/3)
zero(dricci.xreplace(exchange) + 12*(1+e)*u*xi)
assert s.expand(E.xreplace({**exchange, dR: 0})) != 0

# First-turn interval, using the short-lag bounds in TURN.md,
# the cone in NET.md and the input errors in SPECTRA.md.
c = Q(".966")
D = Q(".8868")
rate = Q("9.7")
g = Q("2.829")
assert g*g > 8 and 1-4*g/100 > D
assert Q("4.542")/Q("4.7") > c
assert Q("4.824")/c < Q("5.5")
assert Q(".044")/c < Q(".046")
assert 8/(D*c**2) < rate
error = g*Q(".162")*Q(".001")
assert c**4*Q(".0025")*Q("3.13") - error > Q(".00635")
assert Q(".008") + error < Q(".00846")
assert rate*(Q("1.97")-Q(".41")) > 15
assert 8*(Q("1.97")-Q(".046")) > 15
decay = Q(1, 2**15)
lower = Q(".00635")*(1-decay)/rate
upper = (Q(".00846")/8 + Q(".028")*decay)/(D*c**3)
assert 12*lower > Q(".0078")
assert 12*Q("1.016")*upper < Q(".0162")
print("Comoving compensation and Gauss trace passed")
print("First minimum, 0.0078 < 12(1+e)u < 0.0162")
