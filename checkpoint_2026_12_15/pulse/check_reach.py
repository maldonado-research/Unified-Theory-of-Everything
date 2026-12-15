"""Exact bounds for the quiet oscillator moment test. Run without -O."""
from fractions import Fraction as Q
import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

N, K = 16384, 4096
a, d, end = Q(".01"), Q("5.6"), Q("5.5")
q = Q(10, K*K)
assert Q("4.824") / Q(".966") < end
assert Q("2.828")**2 < 8 < Q("2.829")**2
assert Q("2.828")*Q(".966")*Q(".00065")/4 > Q(".000443")
assert 2*Q("2.829")*(Q(".008")+Q(".01631")) < Q(".14")

# Endpoint derivative includes both the clock and force rescalings.
r, c, g, Fs, Fb = s.symbols("r c g Fs Fb", positive=True)
lag_difference = -g*(r*c)**2*(Fs+Fb/r**4) + g*c**2*(Fs+Fb)
assert s.simplify(lag_difference + g*c**2*((r**2-1)*Fs+(r**-2-1)*Fb)) == 0

# Half-shift span and a small-order polynomial identity for the Fejer factor.
assert 8*(K-1)+1 <= 2*N-1
w = s.symbols("w")
for k in (2, 3, 4, 7, 12):
    poly = k + 2*sum((k-j)*s.chebyshevt(j,w) for j in range(1,k))
    assert s.expand((1-w)*poly-(1-s.chebyshevt(k,w))) == 0
    assert poly.subs(w,1) == k*k
    assert s.diff(poly,w).subs(w,1)*6 == k*k*(k*k-1)
assert 2*sum((K-j)*j*j for j in range(1,K))*6 == K*K*(K*K-1)

tmin, tmax = Q("5.994"), Q("6.006")
lo, hi = Q(".522"), Q(".525")
assert lo < Q("3.14")/tmax and Q(22,7)/tmin < hi
assert a < d/2 < end < d-a and d < tmin
ymax = hi*(tmax-d+a)
assert ymax < 1
assert 2*(lo-hi**3*a**2/6)*(lo*(tmin-d)-ymax**3/6) > Q(".2")
assert 2*hi*ymax < Q(".23")
assert 1-(hi*a)**2/2 > Q(".99")
assert Q(".2")*q*K*K == 2 and Q(".23")*q*K*K == Q("2.3")
assert q < a
b = Q("2.3")/6
mass = Q(".99")*(1-(1-b)**5)/(5*b)
assert mass > Q(".47")

# Transfer each spectral pair by a backward inhomogeneous oscillator.
# The kernel is zero at coincidence with derivative -1 in x.
x, y = s.symbols("x y", real=True)
omega, shifted, other = s.symbols("omega shifted other", positive=True)
kernel = s.sin(shifted*(y-x))/shifted
assert kernel.subs(y,x) == 0 and s.diff(kernel,x).subs(y,x) == -1
assert s.simplify(s.diff(kernel,x,2)+shifted**2*kernel) == 0
for f in (s.cos,s.sin):
    old = f(omega*x)
    assert s.simplify(s.diff(old,x,2)+omega**2*old) == 0
    # New particular solution for an unchanged frequency.
    old = f(other*x)
    new = old*(omega**2-other**2)/(shifted**2-other**2)
    assert s.simplify(s.diff(new,x,2)+shifted**2*new-s.diff(old,x,2)-omega**2*old) == 0
shift = Q("1e-8")
step = Q("2.001e-8")
assert lo > shift and shift*(2+shift/(lo-shift)) < step
# Binomial terms are bounded by a geometric series.
growth = N*step*end
err = Q(".002")
assert growth < 1 and growth/(1-growth) < err
assert mass - Q(4,3)*err > Q(".46")
# Integrate x^m A over [0,a], bounding the power-law tail by its
# extension beyond a (only for this integral on the short interval).
for m, bound in enumerate([Q(4,3),1,Q(4,3)]):
    assert Q(1,m+1)+Q(1,3-m) == bound

factor = Q(2,3)*(1+err)*q**3
signal = (Q(".000443")*Q(".46")*q - Q(".14")*(1+err)*q**2)/factor
tail = (1+err)*(q/a)**4/factor
assert signal > 850_000_000 and tail < 90
assert 850_000_000*Q(".55")/440 - 90 > 1_000_000
assert Q(850_000_000,220) - 90 > 3_800_000
print("Quiet oscillator endpoint, finite Fourier filter, frequency shifts and rate bound passed")
