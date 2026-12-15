"""Examples for the ray bandwidth bounds. Run with assertions enabled."""
from math import comb
import numpy as np
from numpy.polynomial.legendre import leggauss

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

# The third difference isolates the quadratic join.
w = np.array([-1, 3, -3, 1])
t = np.arange(-1., 3.)
assert all(w @ (t**m) == 0 for m in range(3))
assert w @ (np.maximum(t, 0)**2/2) == 0.5
for phase in np.linspace(0, np.pi, 61):
    value = abs(w @ np.exp(1j*phase*t))
    assert abs(value - 8*np.sin(phase/2)**3) < 1e-13

# Take phi=cos(2x) sinc(x/16)^12, sinc(z)=sin(z)/z.
# Its fourth derivative is a concrete integrable test. Its slower decay
# than that of the smooth spectral cutoff in the proof suffices here.
assert 2 - 12/16 > 1
nodes, weights = leggauss(20)
x = (np.arange(400)[:, None] + (nodes+1)/2).ravel()
weights = np.tile(weights/2, 400)
# Derivatives of sinc as a uniform average of exponentials.
s, mass = leggauss(52)
phase = np.exp(1j*(s[:, None]/16)*x)
d = np.array([((mass/2)*(1j*s/16)**j @ phase).real for j in range(5)])
p = np.array([((2j)**n*np.exp(2j*x)).real for n in range(5)])
for _ in range(12):
    p = np.array([sum(comb(n,j)*p[n-j]*d[j] for j in range(n+1))
                  for n in range(5)])
q = p[4]
# The cubic corner survives while low frequencies and a polynomial vanish.
signal = weights @ (q*x**3/6)
assert abs(signal - 1) < 1e-7
for freq in [0., 0.4, 0.9, 1.]:
    assert abs(2*weights @ (q*np.cos(freq*x))) < 1e-10
assert abs(2*weights @ (q*x*x)) < 1e-8
print(f"Third difference coefficient 0.5, cubic test {signal:.9f}")

# The one-sided cubic after the sine substitution. Combine +/- x using
# even q and the odd inner sine. Two decades of convergence are sampled.
for degree in [20, 40, 80, 160, 320]:
    corner = weights @ (q*np.abs(degree*np.sin(x/degree))**3/6)
    assert 2.4 < degree**2*(corner-1) < 2.7
    # Trigonometric degree at most degree even after taking this power.
    assert abs(2*weights @ (q*(1+np.sin(x/degree)**degree))) < 1e-9

# Fixed-band construction for one high-frequency test tone on [0,1].
# Evaluate the polynomial in the sine directly to avoid loss of precision
# from the very large coefficients of individual cancelling tones.
grid = np.linspace(0, 1, 151)
for angular in (8., 12., 16.):
    degree = int(6*angular)
    eta = angular**-2
    assert degree*eta < 1
    arg = 1j*angular*np.sin(eta*grid)/eta
    poly = np.ones_like(arg)
    for j in range(degree, 0, -1):
        poly = 1 + arg*poly/j
    assert np.max(abs(poly - np.exp(1j*angular*grid))) < 0.17/angular**3
print(f"Scaled sine corner {corner:.9f}, three fixed-band tone tests")
