"""Prove positivity of the isolated donor waveform with rational bounds."""
from fractions import Fraction as Q
from math import factorial, lcm
import drive as d


def certify():
    """Check two extreme slopes and use linearity for the entire launch arc."""
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    w, g, h, alpha, beta = (Q(str(c)) for c in (d.s.OMEGA, d.s.G1, d.s.G2,
                                                d.s.ANGLE0, d.s.ANGLE1))
    lo, hi = alpha - 3*(beta-alpha)/2, alpha + 5*(beta-alpha)/2
    slopes = [Q('-0.12'), Q('0.23')]
    assert 0 < alpha < beta and -1 < lo < 0 < hi < 1
    assert slopes[0] < lo/(1-lo*lo/2) and hi/(1-hi*hi/2) < slopes[1]
    assert 0 < g < h and w > 0

    # The constants below define an integer matrix A/D for a step in
    # donor phase. A/D plus its transpose is negative semidefinite.
    n, count, order = 64, 805, 15
    assert Q(count, n) > 4*Q(22, 7)
    M = [[0, 0, 1, 0], [0, 0, 0, 4],
         [-1, 0, -g*g/(2*w), -g*h/(2*w)],
         [0, -4, -g*h/(2*w), -h*h/(2*w)]]
    M = [[Q(v)/n for v in row] for row in M]
    D = lcm(*(v.denominator for row in M for v in row))
    A = [[int(D*v) for v in row] for row in M]
    assert all(4*sum(map(abs, row)) <= D for row in A)
    scale = 10**25
    weights = [factorial(order)//factorial(k)*D**(order-k) for k in range(order+1)]
    denom = weights[0]*scale
    # Each input component to a step has modulus <= 2. For fractional
    # step v in [0,1], the componentwise Taylor remainder is <= tail*v.
    tail = 4*Q(1, 4)**(order+1)/factorial(order+1)
    accumulated = count*(2*tail+Q(2, scale))
    assert accumulated < Q(1, 10**16)
    assert all(1+t*t < Q(3, 2)**2 for t in slopes)
    signal_error = (g+h)*(accumulated+tail)
    assert signal_error < Q(1, 10**12)
    certified = []
    for t in slopes:
        assert (t*scale).denominator == 1
        z = [scale, int(scale*t), 0, 0]
        smallest = None
        for i in range(count):
            assert max(map(abs, z)) <= 2*scale
            total = [0]*4
            coeff = []
            v = z
            for weight in weights:
                coeff.append(-weight*(g*v[2]+h*v[3]))
                total = [a+weight*b for a, b in zip(total, v)]
                v = [sum(a*b for a, b in zip(row, v)) for row in A]
            # Bound the polynomial from below on [0,1]. On the first
            # interval the constant is zero, so divide first by phase fraction.
            if i == 0:
                assert coeff.pop(0) == 0
            lower = (coeff[0]+sum(min(0, e) for e in coeff[1:]))/denom
            if smallest is None or lower < smallest:
                smallest = lower
            assert lower - signal_error > Q(1, 100000)
            z = [v//weights[0] for v in total]
        certified.append(float(smallest-signal_error))
    return certified


if __name__ == '__main__':
    print(certify())
