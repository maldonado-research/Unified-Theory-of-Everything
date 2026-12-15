"""Tidal dependence of the cubic contrast, TIDES.md."""
from fractions import Fraction as Q
import sympy as s

if not __debug__:
    raise RuntimeError("Enable assertions")


def zero(a):
    assert s.simplify(a) == 0, a


# Angular gradient dependence of the junction trace and uniform marker jets.
u, V, R, w, B, ge = s.symbols("u V R w B e")
e = V+R+(u*u+w)/2
p = -V+R/3+u*u/2-w/6
ell = e-e**2-3*p-3*e*p+3*u*u*w-w*w
zero(ell.diff(w)-(1+V+2*u*u-R-2*w))
u2, R2 = -u*B, u*u*B
zero(u*u2+R2)
zero(-3*(1+ge)*(u*u2+R2/3)-2*(1+ge)*u**2*B)
lap = s.Symbol("lap")
zero((2*(1+ge)*u*u*B-u*u*lap/(12*R))/6-u*u*((1+ge)*B-lap/(24*R))/3)

# Unit sphere. The double divergence of TF Hessian equals
# 2/3 Delta^2 + 2 Delta from Ricci = 2h.
x = s.Symbol("x", real=True)
z = 1-x*x
def delta(f):
    return z*f.diff(x, 2)-3*x*f.diff(x)


def tracefree(f):
    return 2*delta(delta(f))/3+2*delta(f)


psi = s.Function("psi")(x)
zero(tracefree(psi)-2*(z**s.Rational(5, 2)*psi.diff(x, 2)).diff(x, 2)/(3*s.sqrt(z)))


def mean(f):
    # <x^(2k)> = Catalan(k)/4^k
    return s.expand(sum(t*s.catalan(i//2)/4**(i//2)
                        for (i,), t in s.Poly(f, x).terms() if i%2 == 0))


alpha = s.Symbol("alpha")
for l in range(2, 14):
    Y = s.chebyshevu(l, x)/(l+1)
    L = l*(l+2)
    zero(Y.subs(x, 1)-1)
    zero(mean(Y**2)-s.Rational(1, (l+1)**2))
    zero(delta(Y)+L*Y)
    norm = s.Rational(2, 3)*(alpha*z*Y.diff(x, 2))**2
    zero(mean(norm)-s.Rational(2*L*(L-3), 3*(l+1)**2)*alpha**2)
    dc = -(alpha*tracefree(Y)+norm-mean(norm))/18
    zero(dc.subs(x, 1)+L*(L-3)*alpha*(1-alpha/(l+1)**2)/27)
    if l%2 == 0:
        # Explicit inverse on a polynomial basis with both endpoint
        # conditions. Both integration constants vanish in z^(5/2)y.
        y = Y.diff(x, 2)/(L*(L-3))
        zero((z**s.Rational(5, 2)*y).diff(x, 2)/s.sqrt(z)-Y)
        zero(mean(Y))
        zero(mean(x*Y))

# A sufficient analytic radius and contraction for a single degree 2 mode.
rho = Q(11, 10)
M, C = Q(39, 100), Q(5)
assert (Q(4, 15))**2*(1+rho) < M*M and (1+rho**2)**2 < C
assert (4*rho**2+1)/3 < 2
eps = Q(1, 10000)
lo, hi = Q("4.4"), Q("4.5")
assert 8*101/(1-eps) < 810
signal = Q("0.001")**2/3*810*eps*2*(Q("1.02")+8/(24*Q("0.00037")*lo**2))
r = 54*M*hi**4*signal
assert r < Q(".024") and 4*M*C*r < Q(".19")
assert r**2/(27*lo**4) < Q("6e-8")
print("Tidal coefficients, 12 harmonics, radial inverse and analytic norm test passed.")
