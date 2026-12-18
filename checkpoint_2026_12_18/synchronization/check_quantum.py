"""One finite phase reference. Loss is integrated relative squared stress error."""
from fractions import Fraction
from math import comb
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh, toeplitz

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "emitter"))
from check_clocks import initial, spectrum

if not __debug__:
    raise RuntimeError("Enable checks")


def top(column):
    last = len(column) - 1
    values, vectors = eigh(toeplitz(column), subset_by_index=[last, last])
    return values[0], vectors[:, 0]


def optimal(d, n, p):
    column = np.zeros(d)
    column[n[n < d]] = p[n < d] / 2
    return top(column)


def brackets(d, n, p):
    """Lower RMS even for arbitrary outputs, upper RMS using one gain."""
    a = np.pi / (d + 1)
    paths = (d + n - 1) // n
    caps = np.cos(np.pi / (1 + paths))
    trial = ((d - n) * np.cos(n * a) + np.sin((n + 1) * a) / np.sin(a)) / (d + 1)
    trial[n >= d] = 0
    assert np.all(trial <= caps + 1e-13)
    return np.sqrt(1 - p @ (caps**2)), np.sqrt(1 - (p @ trial)**2)


def posterior_test():
    # Twofold degeneracy, mixed input, a general three-outcome measurement.
    rng = np.random.default_rng(421)
    d = 9
    j = np.repeat(np.arange(d), 2)
    n = np.array([1, 3, 7, 13])
    p = np.array([.14, .5, .19, .17])
    lam, _ = optimal(d, n, p)

    def draw(shape):
        return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)

    v = draw((2*d, 4))
    v /= np.linalg.norm(v)
    m = np.linalg.qr(draw((6*d, 2*d)))[0]
    angle = 2*np.pi * np.arange(64) / 64
    shifted = np.exp(-1j * np.outer(angle, j))[:, :, None] * v
    weights = np.sum(abs(m @ shifted)**2, axis=2).reshape(len(angle), 3, -1).sum(axis=2)
    np.testing.assert_allclose(weights.sum(axis=1), 1, atol=1e-13)
    for guess, likelihood in zip([.7, .2, -.3], weights.T):
        posterior = likelihood / likelihood.sum()
        coefficients = posterior @ np.exp(1j * np.outer(angle - guess, n))
        assert abs(coefficients.real @ p) <= lam
        assert abs(coefficients[-1]) < 1e-13
        cap = np.cos(np.pi / (1 + (d + n - 1) // n))
        assert np.all(abs(coefficients) <= cap + 1e-13)

    # Closed form for one harmonic, including separated paths and n >= d.
    for k in [1, 3, 7, 9, 13]:
        best, _ = optimal(d, np.array([k]), np.ones(1))
        assert abs(best - np.cos(np.pi / (1 + (d + k - 1) // k))) < 1e-14


def window(d, width):
    # width is the fraction of a full period. Check a maximizing clock by
    # integrating the likelihood on the chosen arc centered at zero.
    j = np.arange(d)
    best, v = top(width * np.sinc(j * width))
    x, w = np.polynomial.legendre.leggauss(64)
    density = abs(np.exp(1j * np.pi * width * np.outer(x, j)) @ v)**2
    assert abs(width * (density @ w) / 2 - best) < 1e-12
    assert 0 < best < min(1, d * width)
    return best


def benchmark(steps, data):
    _, tones, power, _, _, radius = spectrum(data, steps)
    kept = 256
    n = np.arange(1, 2*kept, 2)
    p = power[:kept] / power[:kept].sum()
    constant = np.pi * np.sqrt(p @ (n**2))
    omitted = np.sqrt(power[kept:].sum() / power.sum())
    print("steps, radius, omitted RMS, large-D constant", steps, radius, omitted, constant)
    assert 3.85e-5 < omitted < 3.87e-5 and abs(constant - 320.4954) < .00001

    # Direct quadrature of the optimal phase likelihood and shifted waveform.
    # The grid resolves every frequency through max(n) + d - 1.
    angle = np.arange(2048) * (2*np.pi/2048)
    signal = np.exp(1j * np.outer(angle, n)) @ tones[:kept]
    signal = signal.real / np.linalg.norm(signal.real)
    for offset in [1, 9, 55, 1003]:
        corr = np.sum(signal * np.roll(signal, offset, axis=0))
        assert abs(corr - p @ np.cos(n * angle[offset])) < 2e-13
    corr = np.cos(np.outer(angle, n)) @ p
    errors = []
    for d in [32, 64, 128, 256, 512]:
        lam, state = optimal(d, n, p)
        likelihood = abs(np.fft.fft(state, len(angle)))**2
        assert abs(likelihood.mean() - 1) < 1e-13
        for gain in [1, lam]:
            loss = np.mean(likelihood * (1 + gain**2 - 2*gain*corr))
            assert abs(loss - (1 + gain**2 - 2*gain*lam)) < 2e-13
        rms = np.sqrt(1 - lam**2)
        lo, hi = brackets(d, n, p)
        assert lo < rms < hi
        print("D, correlation, RMS", d, lam, rms)
        errors.append(rms)
    np.testing.assert_allclose(errors, [.9999245, .9973406, .9521841, .7649825, .4965648],
                               rtol=0, atol=2e-7)
    low = brackets(31800, n, p)[0]
    high = brackets(32768, n, p)[1]
    print("RMS lower at 31800, upper at 32768", low, high)
    assert .010021 < low < .010022 and .009767 < high < .009769
    assert abs(10**6 * brackets(10**6, n, p)[1] / constant - 1) < .001
    return errors


def switch_test():
    # Q' proportional to s^k (1-s)^k, with exact polynomial norms.
    for k, ratio in [(3, 44), (8, Fraction(1302, 13))]:
        coeff = [0]*k + [(-1)**j * comb(k, j) for j in range(k+1)]
        area = sum(Fraction(x, j+1) for j, x in enumerate(coeff))
        norms = []
        for _ in range(3):
            coeff = [j*x for j, x in enumerate(coeff) if j]
            norms.append(sum(Fraction(x*y, i+j+1)
                             for i, x in enumerate(coeff)
                             for j, y in enumerate(coeff)) / area**2)
        assert norms[1] / norms[0] == ratio
        if k == 3:
            assert norms[2] == 100800

    # Finite monotone approximants to the sharp timing-energy tradeoff.
    kappa = 2*np.pi
    for m in [8, 16, 64, 256, 1024]:
        n = np.arange(2, m*m+1, dtype=float)
        weights = 1/(1+(n/m)**2)
        total = weights.sum()
        scale = 1/(total - (weights/n**2).sum())
        delta = ((1-n**-2)*weights**2).sum() / (total**2+((weights/n)**2).sum())
        cost = kappa**6*scale**2*(total**2+((n*weights)**2).sum())/2
        ratio = delta*cost/(32*np.pi**4)
        print("switch m, delta, J, normalized product", m, delta, cost, ratio)
        if m <= 16:
            # Uniform grid exactly integrates the squared trigonometric polynomials.
            counts = np.arange(1, m*m+1)
            coeff = scale*np.r_[-total, weights/n**2]
            waves = np.exp(1j*kappa*np.outer(np.arange(4*m*m)/(4*m*m), counts))
            rate = 1+(waves @ coeff).real
            derivs = [(waves @ (coeff*(1j*kappa*counts)**k)).real for k in [1, 2, 3]]
            assert abs(rate.mean()-1) < 1e-13 and rate.min() > -1e-13
            assert max(abs(x[0]) for x in [rate, *derivs[:2]]) < 1e-10
            a, b, c = [np.mean(x*x) for x in derivs]
            assert abs(b/(kappa**2*a)-1-delta) < 1e-12
            assert abs(c/cost-1) < 1e-12
    assert abs(ratio-1) < .007


if __name__ == "__main__":
    switch_test()
    posterior_test()
    chance = window(512, .01 / 64)
    print("512 levels, optimal probability in one window of width b/100", chance)
    assert abs(chance - .0798598591) < 1e-10
    data = initial(800)
    np.testing.assert_allclose(benchmark(256, data), benchmark(512, data), atol=1e-8, rtol=0)
