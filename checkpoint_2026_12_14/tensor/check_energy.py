"""Energy, boundary terms and amplification constants for ENERGY.md."""
from fractions import Fraction
from math import factorial

import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def zero(expr):
    assert s.cancel(s.expand(expr)) == 0, expr


# Local balance laws, keeping the radial weights separate.
T, x = s.symbols("T x")
W, U = [s.Function(name)(x) for name in ("W", "U")]
h = s.Function("h")(T, x)
p, q = s.diff(h, T), s.diff(h, x)
E = (W*(p*p + q*q) + U*h*h)/2
P = W*p*q
S = E - U*h*h
wave = (s.diff(W*q, x) - U*h)/W
zero((s.diff(E, T) - s.diff(P, x)).subs(s.diff(p, T), wave))
zero((s.diff(P, T) - s.diff(S, x)).subs(s.diff(p, T), wave)
     - (s.diff(W, x)*(q*q-p*p) + s.diff(U, x)*h*h)/2)

# Wall flux, lower null flux and square identities for a Lorentz boost.
v, gamma = s.symbols("v gamma")
M, J = gamma*(E+v*P), gamma*(P+v*S)
zero(J+v*M - gamma*W*(q+v*p)*(p+v*q))
zero(J+M - gamma*((1+v)*W*(p+q)**2+(1-v)*U*h*h)/2)
zero((E+v*P)**2 - (P+v*E)**2 - (1-v*v)*(E*E-P*P))
zero((E-U*h*h/2)**2 - P**2 - W**2*(p*p-q*q)**2/4)

# Flux per unit proper time in the moving interface frame.
# u = (beta/F, Rdot/F) and n = (Rdot/F, beta/F) in (T,x).
beta, d, ht, hn, L, R = s.symbols("beta d ht hn L R")
F = beta**2-d**2
flux = (beta*J+d*M)/F
flux = flux.subs({p: beta*ht-d*hn, q: beta*hn-d*ht,
                  W: R**3, U: L*R*F})
zero(flux - gamma*R**3*((beta-v*d)*ht*hn
     +(v*beta-d)*(ht**2+hn**2-L*h*h/R**2)/2))

# Geometry and v = H/(1+e).
r, mu, e, H, Q, G = s.symbols("r mu e H Q G")
F = 1+r**2-mu/r**2
zero(F*s.diff(r**3, r)/r**3-3*F/r)
zero(F*s.diff(r*F, r)/(r*F)-(3*r+1/r+mu/r**3))
zero(s.diff(F/r, r)*r**4 - ((r*r-s.Rational(1,2))**2+3*mu-s.Rational(1,4)))
zero(1/(8*mu)-(r**-2-2*mu*r**-4) - (r*r-4*mu)**2/(8*mu*r**4))
zero((G-(1+e)*Q)/(1+e)+H*H*Q/(1+e)**2
     - G/(1+e)+Q*(1-H*H/(1+e)**2))


def f(x):
    return Fraction(str(x))


def exp_upper(x, m=16):
    assert 0 <= x < m+2
    return (sum(x**i/factorial(i) for i in range(m+1))
            + x**(m+1)/factorial(m+1)/(1-x/(m+2)))


def geom(a):
    return a**-2-2*mu_lo/a**4


mu_lo, mu_hi = f(9.391), f(9.402)
amin, amax, bound = f(4.542), f(4.7), f(.01332)
assert 1+1-mu_lo < 0 < 1+4-mu_hi/4
assert (amin**2 > 2*mu_hi and 3*(1+amin**2-mu_hi/amin**2)/amin > 10)
assert 1/(8*mu_lo) < bound
assert amax**2 < 4*mu_lo and geom(amax)*f(1.016) < f(.0069)
assert f(1.00015)**2*(1-f(.017)**2) > 1
# Integrate 1/(1-z²) to bound atanh. Bound log(1+x) by an
# alternating third-degree truncation.
x0 = amax/amin-1
assert 0 < x0 < 1
L0 = x0-x0*x0/2+x0**3/3
v0 = f(.0149)
B0 = 2*v0/(1-v0*v0) + 2*f(.044)*f(.0069) + 3*f(1.00015)*L0
assert exp_upper(B0) < f(1.143)
# Expansion intervals proved in ECHO.md.
for elapsed, a_top, gmax, cap in [
    (f(.48), f(4.708), f(1.00015), f(1.156)),
    (f(5.5), None, f(1.003), f(2.431)),
]:
    assert gmax*gmax*(1-(elapsed*bound)**2) > 1
    if a_top:
        assert exp_upper(bound*elapsed**2/2)*amax < a_top
        assert a_top**2 < 4*mu_lo and geom(a_top)*f(1.016) < f(.0072)
    rate = f(.0072) if a_top else bound*f(1.016)
    B = B0 + 2*rate*elapsed + 3*gmax*bound*elapsed**2/2
    assert exp_upper(B) < cap
    print("Proper time after turn", float(elapsed), "factor below", float(cap))
print("Current identities, signs and prefix estimates passed")
