"""Front coefficients and a finite, positive composition example."""
from fractions import Fraction as F
from math import comb, factorial

import sympy as s

if not __debug__:
    raise RuntimeError("Enable assertions")


def zero(x):
    assert s.cancel(x) == 0


def coefficient(k, j):
    return comb(2*k, k-j)-(comb(2*k, k-j-1) if j < k else 0)


# Finite kernel identities. Laurent coefficients after multiplication by
# 2*4^k*z^(2k+1), z=exp(i y), written in ascending powers of z^2.
k = 256
coeffs = [coefficient(k, j) for j in range(k+1)]
poly = [(-1)**(k+b)*comb(2*k,b) for b in range(2*k+1)]
both = [a+b for a,b in zip(poly+[0], [0]+poly)]
right = [(-1)**j*n for j,n in enumerate(coeffs)]
assert both == right[::-1]+right

# Moment annihilation and first surviving derivative in y.
p = right.copy()
for r in range(k+1):
    assert sum(p) == (0 if r<k else 4**k*factorial(2*k))
    p = [v*(2*j+1)**2 for j,v in enumerate(p)]
assert k%2 == 0  # sign of the order-2k cosine derivative in this example

# Rational relative weight bounds for N >= 16384, T=6.
pi_lo, pi_hi = F("3.14"), F(22,7)
eps = F("1e-6")
rel = []
for j,n in enumerate(coeffs):
    omega_hi = pi_hi*(2*j+1)/6
    weight_lo = 40000/(6*(10000+omega_hi**2))
    rel.append(eps*abs(F(n,4**k))/weight_lo)
assert max(rel)<F("2.9e-9")<F("1e-8")

# Charge only the explicit weight dependence on the original history.
# The hypotheses for f, c, the turn and the last radial trip are external.
f_bound = F("0.162")
early = F(".739")
assert F(".713")/F(".966") < early
assert (pi_hi*early/6)**2 < F(".15")
assert eps*f_bound*early*F(".15")**k < F("1.5e-218")
assert eps*f_bound*2*F(3,4)**k < F("3.4e-39")
zmin = pi_lo*(3-F("2.8"))/6
zmax = pi_hi*(3-F("2.8")+F(".046"))/6
assert 0 < zmin < zmax < F(".13")
assert zmin-zmin**3/6 > F(".104")
assert eps*F(".00123")*F(".104")*(1-F(".13")**2)**k > F("1.6e-12")
assert F("1.6e-12")/F("1.5e-218") > 10**206
assert F("2.001")*F("7.99e-13") < F("1.6e-12")

# Leading coefficient test. Integrate a monomial drive directly, then
# propagate pressure, conservation, junction and characteristic equations.
t, v = s.symbols('t v', positive=True)
A, g, c, D, a, q = s.symbols('A g c D a q', nonzero=True)
for k in (0,1,2,3):
    m=2*k
    u=A*t**3/3
    dK=D*((t-v)/c)**m/factorial(m)
    Z=s.integrate(dK*g*u.subs(t,v),(v,0,t))
    zero(Z-2*A*g*D*t**(m+4)/(factorial(m+4)*c**m))
    dF=-g*Z/c**4
    du=s.integrate(dF,t)
    dR=-s.integrate(A*t**2*du+dF*u,t)
    zero(dR+u*du)
    dp=u*du+dR/3
    n=m+8
    C=4*A**2*g**2*D/(9*c**(m+4)*factorial(m+5))
    zero(dp+C*t**n)
    J=-s.integrate(dp,t)
    Delta=s.integrate(q*J/a**2,t)
    z=-s.integrate(6*a*q*J,t)
    Y=-s.integrate(z,t)
    zero(Delta-q*C*t**(n+2)/(a**2*(n+1)*(n+2)))
    zero(z+6*a**3*Delta)
    zero(Y-6*a*q*C*t**(n+3)/((n+1)*(n+2)*(n+3)))
print("PASS composition onset, 256 vanishing moments and direct-input bounds")
