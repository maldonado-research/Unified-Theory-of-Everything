"""Bounds for the finite terminal mismatch test."""
from fractions import Fraction as Q
from math import comb

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

N, K = 16384, 4096
q, a, end = Q(".00047"), Q(".01"), Q("5.5")
lo, hi = Q(".522"), Q(".525")
tmin, tmax = Q("5.994"), Q("6.006")
assert lo < Q("3.14")/tmax and Q(22,7)/tmin < hi
assert 8*(K-1)+1 <= 2*N-1
assert lo-hi**3*a**2/6 > Q(".521") and end < tmin-a
assert K*Q(".521")*q > 1 and q < a
assert 1-(hi*q)**2/2 > Q(".999")
b = Q(".341")
assert (K*K-1)*(hi*q)**2/3 < b
mass = Q(".999")*sum(comb(4,j)*(-b)**j/(2*j+1) for j in range(5))
assert mass > Q(".66")
for m, upper in enumerate((Q(8,7),Q(2,3),Q(8,15))):
    assert Q(1,m+1)+Q(1,7-m) == upper

shift = Q("1e-8")
step = Q("2.001e-8")
assert 2*lo-2*shift > 1
assert shift/(lo-shift) < 2*shift
assert shift*(2+shift/(lo-shift)) < step
err = Q(".002")
for growth in (N*end*step, N*2*step):
    assert growth < 1 and growth/(1-growth) < err
assert mass-err*Q(8,7) > Q(".65")

# The derivative estimate for the single N-mode group uses the upper
# bound on the weight sum from the mixture test.
assert 1300**2 > 101*N
assert Q("2.829")*(Q(".008")+Q(".01631"))/219 + 8*1300*Q("1e-12")/Q(".966")**2 < Q(".0004")
assert Q(".000443")/220 > Q("2e-6")
signal = Q("2e-6")*Q(".65")*q
cost = Q(".0004")*Q(2,3)*q**2 + 5*Q(8,15)*q**3 + (q/a)**8
assert signal - (1+err)*cost > Q("2.4e-10")
wmin = (1-shift)*4*100**2/(tmax*(((2*N-1)*hi)**2+100**2))
assert wmin > Q(".0047")**2
assert Q("2.4e-10")*Q(".0047")/(1+err) > Q("1e-12")
# Parseval on a full period before shifting, then perturb the coefficient vectors.
assert 4/tmin*(Q(16,15)*q+tmax/2*(q/a)**16) < Q(".019")**2
assert Q(".019")+err == Q(".021")
assert Q("2.4e-10")*Q(".0047")/Q(".021") > Q("5e-11")
assert 101*Q("5e-11")**2 < (1300*Q("1e-12"))**2
print("Finite terminal mismatch, shifted coefficient norms and filter constants passed")
