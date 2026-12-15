"""Check the coefficient and Gram estimates in CONDITION.md using rational bounds."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

N, K = 16384, 4096
lo, hi = Q("5.994"), Q("6.006")
p_lo, p_hi = Q(".522"), Q(".525")
assert p_lo < Q("3.14")/hi and Q(22,7)/lo < p_hi
assert 8*(K-1)+1 <= 2*N-1

shift = Q("1e-8")
step = Q("2.001e-8")
assert shift*(2+shift/(p_lo-shift)) < step
# (1+x)^N <= 1/(1-Nx) by comparison of each binomial term.
z, err = N*hi*step, Q(".002")
assert 0 < z < 1 and z/(1-z) < err


def upper_cos(x):
    assert 0 < x < 1
    return 1-x*x/2+x**4/24


d = Q("5.6")
a, b = p_lo*(lo-d), p_hi*(hi-d)
assert 0 < a < b < 1 and 1-b*b/2 > 0 and 1-b*b/8 > Q(1,2)
w0, z0 = Q("1.02"), Q("1.22")
assert 2-upper_cos(a) > w0
assert w0*w0-1 > (z0-w0)**2 and z0 > w0 > 1
assert z0**K > 4
assert (1-err)/2*(z0**K/(4*K*K))**4 > 10**1380

assert 2*N*(1+err)**2 * Q(1,10**2760) < Q(1,10**2755)

m = 2*N-1
for D, s, power in ((Q("5.5"), Q(".992"), 224), (d, Q(".995"), 138)):
    assert 0 < D < lo and p_hi*(hi-D)/2 < 1
    assert upper_cos(p_lo*(lo-D)/2) < s
    assert 2*N*((1+err)/(1-err))**2 * s**(2*m) < Q(1,10**power)

print("Endpoint coefficient norm and both short-interval Gram bounds passed")
