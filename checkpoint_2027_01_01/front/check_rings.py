"""Exact local speed-measure examples and two quadrature bounds in BOUNDS.md."""
from fractions import Fraction as F
from math import comb

B = F(3, 8)
K = F(1, 10)


def average(law, g):
    return sum(w*g(t) for t, w in law)


def moments(law, n):
    return tuple(average(law, lambda t: t**i) for i in range(n+1))


def law(a, middle, left, right):
    # Input held in the same order as the angular-law table.
    z = [(B*x, p/(x*(1+x))) for x, p in
         ((a, left), (middle, 1-left-right), (F(1), right))]
    total = sum(w for _, w in z)
    assert total == F(1775, 2496)
    return [(t, w/total) for t, w in z]


def quadrature(a):
    a0, a1, a2, a3 = a
    lo, hi = F(9, 80), F(69, 200)
    assert a2-(lo+hi)*a1+lo*hi*a0 == a3-(lo+hi)*a2+lo*hi*a1 == 0
    gauss = [(lo, (hi*a0-a1)/(hi-lo)), (hi, (a1-lo*a0)/(hi-lo))]
    c = (B*a2-a3)/(B*a1-a2)
    assert c == F(177, 776)
    wc, wb = (B*a1-a2)/(c*(B-c)), (a2-c*a1)/(B*(B-c))
    lobatto = [(F(0), a0-wc-wb), (c, wc), (B, wb)]
    for q in gauss, lobatto:
        assert all(0 <= t <= B and w > 0 for t, w in q)
        assert moments(q, 3) == a
    return gauss, lobatto


def readout(rings):
    assert all(t >= 0 and u >= 0 and t+u < 1 and w > 0 for t, u, w in rings)
    rho = sum(w for t, u, w in rings)
    pr = sum(w*t for t, u, w in rings)
    pt = sum(w*u/2 for t, u, w in rings)
    assert (rho, pr, pt) == (1, K, K)
    return moments([(t, w*u*u) for t, u, w in rings], 5)


def run():
    c = law(F(1, 10), F(493, 755), F(77, 10020), F(1025, 1572))
    d = law(F(1, 4), F(139, 173), F(35, 766), F(67, 136))
    a = (F(1), F(807, 2840), F(10359, 113600), F(27891, 908800))
    g, l = quadrature(a)
    for q in c, d, g, l:
        assert all(0 <= t <= B and w > 0 for t, w in q)
        assert moments(q, 3) == a
        # Constant transverse speed squared gives isotropic pressure.
        assert 2*a[1]+B < 1
        assert sum(w*t for t, w in q) == sum(w*2*a[1]/2 for _, w in q)
        print('Normalized fourth moment / response at z = 1/2',
              float(moments(q, 4)[4]),
              float(average(q, lambda t: (1+t/2)/(1-t/2)**2)))
    for fn in (lambda t: t**4, lambda t: (1+t/2)/(1-t/2)**2):
        lo, x, y, hi = [average(q, fn) for q in (g, d, c, l)]
        assert lo < x < y < hi
    assert moments(g, 4)[4] == F(9543663, 908800000)
    assert moments(l, 4)[4] == F(7552359, 705228800)

    results = []
    for q in c, d:
        rings = [(t, F(1, 3), K*w/t) for t, w in q]
        mass = sum(w for _, _, w in rings)
        rings.append((F(0), (2*K-mass/3)/(1-mass), 1-mass))
        m = readout(rings)
        assert m[1:5] == tuple(x/90 for x in a)
        assert m[5] == moments(q, 4)[4]/90
        lower = max((2*K)**2, average(g, lambda t: 1/t)/90)
        upper = 2*K-average(g, lambda t: 1/(1-t))/90
        assert lower < m[0] < upper
        # Uniform approximation of the nonzero-speed mass by known moments.
        for n in range(1, 5):
            s = sum((-1)**(i+1)*comb(n, i)*m[i] for i in range(1, n+1))
            assert s == sum(w*u*u*(1-(1-t)**n) for t, u, w in rings)
        results.append(m)
    x, y = results
    assert x[0] == F(648293, 10271565) and y[0] == F(4957787, 89868915)
    assert x[1:5] == y[1:5] and x[5] > y[5]
    print('Odd-probe example, lower bound / D / C / upper bound',
          *map(float, (lower, y[0], x[0], upper)))

    # The common mixed ring accounts for every strictly positive moment.
    shared = [(F(1, 4), F(1, 8), F(2, 5))]
    x = readout(shared + [(F(0), F(1, 4), F(3, 5))])
    y = readout(shared + [(F(0), F(1, 8), F(3, 10)), (F(0), F(3, 8), F(3, 10))])
    assert x[1:] == y[1:] and (x[0], y[0]) == (F(7, 160), F(17, 320))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for this check')
    run()
    print('Local ring examples and quadrature checks passed.')
