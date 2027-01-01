"""Enclose selected front contrasts from analytic barriers, without an ODE solve."""
import csv
from pathlib import Path

from mpmath import iv


# Outward decimal envelopes in NUMERICS.md, in order Δm1, Δm2, Δratio, ΔI.
PUBLISHED = {
    1: [('2.17e-13', '4.35e-13'), ('9.90e-15', '1.96e-14'),
        ('-1.54e-11', '-7.29e-12'), ('7.56e-12', '1.73e-11')],
    5: [('-2.04e-13', '-4.16e-14'), ('-5.87e-15', '-3.37e-16'),
        ('2.40e-12', '1.01e-11'), ('-1.29e-11', '-2.81e-12')],
    36: [('3.04e-22', '1.52e-21'), ('6.26e-25', '3.51e-24'),
         ('-3.18e-19', '-6.17e-20'), ('4.67e-19', '1.62e-18')],
}
q = iv.mpf


def bounds(n):
    """Enclose Y and its increments on the core x in [1,6/5]."""
    assert n % 200 == 0
    boxes = []
    y = q(0)
    for i in range(n//5):
        t = 1+q([i, i+1])/n
        p = (2-t)**4/(11*t**2)
        rho = 3*p+8*(2-t)**3/(11*t)
        # D lies in [rho/6,1/6], Y is increasing and F >= t^-2.
        den = t*(q(1)/6+p/2)
        low = 1/(t**2*den)
        high = (1-y.a*rho/3)/(t*(rho/6+p/2))
        # Y <= y_right throughout this cell, hence F >= 1-y_right/3.
        y_right = y.b+high.b/n
        better = (1-y_right/3)/den
        delta = q([max(low.a, better.a), high.b])/n
        assert delta > 0
        boxes.append((t, y, delta))
        y += delta
    return boxes


def certify(row, n, boxes):
    x = 1+q(row)/200
    a = q(6)/5
    first = row*n//200
    y = boxes[first][1]
    base = num = q(0)
    for i in range(first, n):
        t = 1+q([i, i+1])/n
        f = 1-x/t
        weight = (2-t)**4/(11*t**3*iv.sqrt(t))*f
        base += weight
        num += weight*f
    assert base > 0
    c = 3*num/(4*base)
    diff = change2 = matched = geometric = travel = q(0)
    for t, _, delta in boxes[first:]:
        gap = q([travel.a, (travel+delta).b])
        travel += delta
        f = 1-x/t
        # 6y²-6ys+s² = y(y-4 gap)+gap², with gap = s-y integrated directly.
        projected = (a-t)**8/(44*t**4)*(y*(y-4*gap)+gap**2)
        geometric += projected
        weight = projected*f/(t*iv.sqrt(t))
        diff += weight
        change2 += weight*3*f/4
        matched += weight*(3*f/4-c)
    diff *= iv.sqrt(x)/n
    change2 *= iv.sqrt(x)/n
    geometric *= 2/(x*n)
    matched *= iv.sqrt(x)/n
    denominator = 2*iv.sqrt(x)*base/n+diff
    assert denominator > 0
    return diff, change2, matched/denominator, geometric


def run():
    iv.dps = 32
    n = 2000
    boxes = bounds(n)
    results = {row: certify(row, n, boxes) for row in PUBLISHED}
    # Only now read the floating-point tables to check consistency.
    folder = Path(__file__).parent
    with (folder/'front.csv').open(encoding='utf-8') as src:
        signals = list(csv.DictReader(src))
    with (folder/'geometry.csv').open(encoding='utf-8') as src:
        geometry = list(csv.DictReader(src))
    for row, values in results.items():
        saved = [signals[row-1][k] for k in ('change1', 'change2', 'ratio_change')]
        saved.append(geometry[row-1]['change_I'])
        for v, (lo, hi), sample in zip(values, PUBLISHED[row], saved, strict=True):
            assert q(lo) < v and v < q(hi)
            assert q(lo) > 0 or q(hi) < 0
            assert q(sample) in v
        print('Row', row, 'enclosed Δm1, Δm2, Δratio, ΔI:', *PUBLISHED[row])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run()
