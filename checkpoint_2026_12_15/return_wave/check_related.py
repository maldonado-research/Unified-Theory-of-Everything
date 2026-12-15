"""Exact comparisons for direct radial replies and iterated donor contacts."""
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

# Lower bound for the advanced coordinate of the launch cutoff on the receiver.
a = Q("4.7")
a_cut = Q("4.6994")
R_last = Q("4.6966")
assert Q("4.699999") - a*Q(".00882")*(Q(".01303")+Q(".00051")) > a_cut
offset = Q(".0002425")
assert offset < 2*(a_cut-R_last)/(1+a*a)

# Donor endpoint and monotone bounds through the exterior portion of its fall.
b = Q(".90356") * Q("1.000001")
k0 = Q(".487")
assert Q("4.7984")*(1/b-b)/2 > k0
mlo, mhi = Q(".489057"), Q(".489059")
mu_lo, mu_hi = Q("9.391"), Q("9.402")
B, Bi, Bo = Q("4.79"), Q("4.82"), Q("4.59")
assert mu_hi/(4*mlo) - mlo/R_last**2 < B
assert mu_lo/(4*mhi) + mlo/R_last**2 > Bi
assert mu_lo/(4*mhi) - mhi/Q("1.61")**2 > Bo
assert Q("1.61")**2*(1+Q("1.61")**2) < mu_lo
assert Q("4.542")*Q(".983")*(B+k0) > Q("1.1277")*a*Q("1.033")*(B-k0)

# Lower bound for dk/dy up to k=3. No extension of this slope to the horizon.
for start, stop, radius in [(k0, 1, Q("4.60")), (1, 2, Q("4.26")), (2, 3, Q("3.63"))]:
    assert Bi**2 - 1 - stop**2 > radius**2
    assert radius*(Bo+start) > 23

# Integrate a lower polynomial, round down, and stop when the horizon excludes
# the next contact. Prior iterates are below the threshold for using the slope.
s = offset
precision = 10**10
for trip in range(1, 20):
    assert k0 + 23*s < 3
    z = 23*s/(B-k0)
    assert 0 < z < 1
    integral = 2*B/23 * sum(z**j/j for j in range(1, 5)) - s
    s_next = offset + Q(983, 1017)*integral
    s = Q((precision*s_next)//1, precision)
    if trip == 18:
        assert s == Q(".0899341534")
assert s == Q(".1736439191") > Q(".1625")

# Independent upper sum for the available advanced time. K is rounded down.
step = (R_last-Q("1.61"))/256
total = Q(0)
for i in range(1, 257):
    r = Q("1.61")+i*step
    K = Q(isqrt(((Bi**2-1-r**2)*precision**2)//1), precision)
    total += step/(K*(Bo+K))
assert total < Q(".1625")
print("Direct radial time stretch and upper bound of 19 complete donor trips passed")
