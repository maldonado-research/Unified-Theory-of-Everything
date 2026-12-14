"""Exact kernel bounds followed by finite-spectrum FFT comparisons."""
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def exp_lower(x):
    assert x >= 0
    return sum(x**i / factorial(i) for i in range(31))


def perturbation(length):
    # Integrate |cos((omega+d)t)-cos(omega*t)| <= |d|t.
    return 101 * Q('1e-8') * (length + length**2 / 2)


n = 16384
early, full = Q('5.5'), Q('10.69')
small, large = Q('5.994'), Q('6.006')
half = large / 2
C = large * 100**2 / Q('3.14')**2
absolute, numerator = Q('.373'), Q('.0000228')
assert C/(n-Q('.5')) < absolute and C/n**2 < numerator
cut = Q('.0001')
assert small/2 > cut
assert exp_lower(Q('10.5')) > half/cut
assert exp_lower(Q('2.5')) > half/(small-early)
assert exp_lower(Q(1)) > half/(2*small-full)
assert large/2 < early < small and 3*large/2 < full < 2*small
assert (small-early)*100 > 49 and (2*small-full)*100 > 129
assert Q(100) < 101 and small * 100 > 2
for length, zeros, logs, power, target in (
    (early, 1, Q(13), 49, Q('.001')),
    (full, 3, Q('32.5'), 129, Q('.0025')),
):
    tail = zeros*absolute*cut + numerator*half*logs
    omitted_images = 4*length*100 / 2**power
    total = tail + omitted_images + perturbation(length)
    assert total < target
    print("Lag", length, "upper bound in billionths", 1 + int(total*10**9))

assert (small-Q('5.7'))*100 > 29
assert Q('.162')*Q('5.7')/2**29 < Q('1e-8')
assert (small-Q('5.9'))*100 >= Q('9.4')
assert exp_lower(Q('9.4')) > 10000
assert small-Q('5.9') == Q('.094')
assert large-Q('5.9')+Q('.046') == Q('.152')
print("Mixed spectra and independent detuning bounds passed")


# Numerical cross-check only. An inverse real FFT over two return intervals
# recovers the undetuned finite kernel at uniformly spaced points.
def sampled_errors(tau, points):
    import numpy as np

    omega = (np.arange(n) + .5)*2*np.pi/tau
    w = 4*100**2/(tau*(omega**2+100**2))
    coeff = np.zeros(points+1)
    coeff[1:2*n:2] = w/2
    values = np.fft.irfft(coeff, norm='forward')
    assert abs(values[0]-sum(w)) < 1e-9
    assert abs(values[points]+values[0]) < 1e-9
    z = np.arange(2*points)*(tau/points)
    # Include one grid point beyond each integration endpoint.
    def distance(length, target):
        stop = np.searchsorted(z, float(length))+1
        return np.trapezoid(abs(values[:stop]-target[:stop]), z[:stop])
    prompt = 100*np.exp(-100*z)
    return np.array([distance(early, prompt),
                     distance(full, prompt-100*np.exp(-100*abs(z-tau)))])


for tau in (5.994, 6., 6.+2**.5/250, 6.006):
    coarse, fine = (sampled_errors(tau, 2**power) for power in (18, 19))
    print(f"T = {tau:.8f}, numerical integrals {fine[0]:.9f} {fine[1]:.9f}",
          f"grid change {max(abs(fine-coarse)):.3g}")
    assert 0 < fine[0] < .001 and 0 < fine[1] < .0025
    assert max(abs(fine-coarse)) < 3e-6
