"""Exact checks for DIAGNOSTIC.md. The characteristic limit is analytic."""
from fractions import Fraction
import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def zero(expr):
    assert s.cancel(s.expand(expr)) == 0, expr


# Riemann variables for h_TT = h_xx + 2C h_x - V h.
p, q, pq, qx, C, V, h, Z = s.symbols('p q pq qx C V h Z')
pt = qx+2*C*q-V*h
qt = pq
A, G = Z*(p+q), Z*(p-q)
zero(Z*(pt+qt-pq-qx)-C*A+C*G+Z*V*h)
zero(Z*(pt-qt+pq-qx)+C*G-C*A+Z*V*h)
zero((A**2+G**2)/4-Z**2*(p**2+q**2)/2)

# Z=sqrt(W), V=F L/r^2. Positive endpoint flux adds to a left interval.
b, d, D, B, L, R, m = s.symbols('b d D B L R m')
F = b*b-d*d
at = {p:b*D-d*B, q:b*B-d*D, V:F*L/R**2}
zero(A.subs(at)-Z*(b-d)*(D+B))
zero(G.subs(at)-Z*(b+d)*(D-B))
E = Z**2*(p**2+q**2+V*h*h)/2
P = Z**2*p*q
flux = ((b*P+d*E)/F).subs(at)
zero(flux-Z**2*(b*D*B-d*(D*D+B*B-L*h*h/R**2)/2))
zero((flux-flux.subs(b,b-2*m/R**2)).subs(Z**2,R**3)-2*m*R*D*B)
for sign in [-1,1]:
    zero((b+sign*d)*(b-sign*d)/F-1)

# Clock bound primitive in the AdS interior.
k, r = s.symbols('k r', positive=True)
w = s.sqrt(k*k-1-r*r)
zero(s.diff(s.atan(k*r/w),r)-k/((1+r*r)*w))


def f(value):
    return Fraction(str(value))


# Upper and lower bounds after the last emission.
mu0, mu1 = f(9.391), f(9.402)
m0, m1 = f(.489), f(.49)
E0 = f('0.9781151496823585')
assert m0 < E0/2 < E0*(1+f('1e-6'))/2 < m1
r0, r1 = f(4.68), f(4.697)
horizon_floor = f(1.6)
assert horizon_floor**2*(1+horizon_floor**2) < mu0
assert 2**2*(1+2**2) > mu1
assert mu0/(4*m1)-m1/horizon_floor**2 > 0
assert mu0/(4*m1)+m0/r1**2 > f(4.81)
assert mu1/(4*m0)-m0/r1**2 < f(4.79)
assert f(4.81)**2-1-r1**2 > (f(.05)*f(4.79))**2
assert 2*m0/r1**2 > f(.0443)
assert (1+r1**2)/f(4.81) < f(4.80)
assert 1-f(.0443)/f(4.80) < f(.991)

# Interior clock advance < half the angular radius at the horizon.
rh, kb = f(1.613), f(4.81)
assert rh**2*(1+rh**2) < mu0
assert kb**2-1-rh**2 < (f(.570)*kb*rh)**2
assert kb**2-1-r1**2 > (f(.012)*kb*r1)**2
assert (f(.570)-f(.012))/(1+f(.570)*f(.012)) < f(.555)
assert rh/f(.555)>1 and (rh/f(.555)-1)**2 > 1+rh**2


# Only needed for the first 0.001 exterior time.
assert mu1/(4*m0)+m1/r0**2 < f(4.83)
assert mu0/(4*m1)-m1/r0**2 > f(4.76)
assert 2*m1/r0**2 < f(.0448)
assert f(4.83)**2-1-r0**2 < f(.67)**2
assert f(.67)/f(4.76) < f(.15)
assert 1+r0**2-mu1/r0**2 > 22
assert 1+f(4.7)**2-mu0/f(4.7)**2 < 23
lag = f(.000314)
stop = f(.001)
assert (f(4.7)-f(4.6931))/22 < lag
assert f(4.6931)-23*f(.15)*(lag+stop) > r0
assert 23/f(4.69) < 5
assert (f(.0134)-5*stop/f(4.69)**2)/f(1.013089) > f(.013)
hit = f(.00005)
gap = f(1.15)*lag+f(.15)*hit
wall = f(.00042)
assert hit+gap < wall
assert wall+(f(1.15)*lag+f(.15)*wall)/f(.85) < stop
gain = ((1-f(.0448)/(f(4.81)-f(.67))) * f(1.013)/f(.987)
        * (1+f(.0443)/(f(4.79)+f(.67))))
assert gain > f(1.023)

print('Static flux, transport, donor clock and ray comparisons passed')
print('Three-interaction limiting energy ratio exceeds', float(gain))
