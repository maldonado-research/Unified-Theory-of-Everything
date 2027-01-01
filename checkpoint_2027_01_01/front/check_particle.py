"""Integrate the actual distributions in local momentum coordinates."""
import csv
from functools import lru_cache
from pathlib import Path

import mpmath as mp

from signals import phase  # Adds the archived phase directory to the import path.
from check_replay import build, center


@lru_cache(None)
def angles(n, precision):
    nodes, weights = mp.gauss_quadrature(n, 'legendre')
    # Pair opposite radial velocities. The mean of (1-v)^(-2) at ±v is
    # (1+v²)/(1-v²)², sufficient because the gas is even.
    assert n % 2 == 0
    return [(nodes[j]**2, 2*weights[j]) for j in range(n//2, n)]


def integrate(x, y, distribution, cutoff, count, order):
    """Return m1, m2, I before any alpha factor. Use I only at high angular order."""
    out = [mp.mpf(0)]*3
    if x == cutoff:
        return out
    rule = angles(order, mp.mp.dps)
    for j in range(1, count+1):
        theta = mp.pi*j/(count+1)
        # Chebyshev U on [0,1], dividing out the square-root weight.
        q = x+(cutoff-x)*(1+mp.cos(theta))/2
        dq = (cutoff-x)*mp.pi*mp.sin(theta)/(2*(count+1))
        p2 = q/x-1
        W = mp.sqrt(1+p2)
        coeffs = distribution(q)[::-1]
        common = mp.pi*mp.sqrt(p2)*dq*mp.sqrt(q)/(x*W**3)
        for mu2, weight in rule:
            transverse = p2*(1-mu2)
            v2 = p2*mu2/(1+p2)
            share = common*weight*transverse**2*mp.polyval(coeffs, y*transverse)
            out[0] += share*v2
            out[1] += share*v2**2
            if order > 8:
                out[2] += share*(1+v2)/(1-v2)**2
    return out


def replay():
    with Path(__file__).with_name('front.csv').open(encoding='utf-8') as src:
        rows = list(csv.DictReader(src))
    with Path(__file__).with_name('geometry.csv').open(encoding='utf-8') as src:
        geo = list(csv.DictReader(src))
    assert len(rows) == len(geo) == 40
    assert Path(center.__code__.co_filename).resolve() == phase/'check_replay.py'
    Y, _ = center(64)
    delta, uniform = build(Y, 23)
    a = mp.mpf(6)/5
    errors = [mp.mpf(0)]*6
    for i, row in enumerate(rows, 1):
        x = mp.mpf(200+i)/200
        assert abs(mp.mpf(row['x'])-x) < mp.mpf('1e-15')
        assert row['x'] == geo[i-1]['x']
        y = mp.polyval(Y[::-1], x-1)
        assert abs(y-mp.mpf(row['r'])**2) < mp.mpf('1e-13')
        base = integrate(x, y, uniform, mp.mpf(2), 48, 8)
        change = integrate(x, y, delta, a, 48, 8)
        for j, value in enumerate([base[0], base[1], change[0]/8, change[1]/8]):
            saved = mp.mpf(row[('base1', 'base2', 'change1', 'change2')[j]])
            if i == 40 and j >= 2:
                assert saved == value == 0
            else:
                assert saved and value
                errors[j] = max(errors[j], abs(value/saved-1))
        results = []
        checks = ((48, 48), (64, 64)) if i in (1, 5, 36) else ((48, 32),)
        for count, order in checks:
            b = integrate(x, y, uniform, mp.mpf(2), count, order)
            d = integrate(x, y, delta, a, count, order)
            assert all(abs(b[j]/base[j]-1) < mp.mpf('1e-45') for j in (0, 1))
            assert i == 40 or all(abs(d[j]/change[j]-1) < mp.mpf('1e-45') for j in (0, 1))
            results.append([b[2], d[2]/8])
        for j, name in enumerate(('baseline_I', 'change_I')):
            saved = mp.mpf(geo[i-1][name])
            if i == 40 and j == 1:
                assert saved == results[-1][j] == 0
            else:
                errors[4+j] = max(errors[4+j], abs(results[-1][j]/saved-1))
        if len(results) == 2:
            mismatch = max(abs(s/t-1) for s, t in zip(*results))
            print('Row', i, 'I base, change, relative refinement',
                  *[mp.nstr(v, 22) for v in results[-1]], mp.nstr(mismatch, 5))
            assert mismatch < mp.mpf('1e-27')
    print('Particle integrals, maximum relative table errors in m1, m2, changes, I and its change',
          *[mp.nstr(v, 7) for v in errors])
    assert max(errors[0], errors[1], errors[4]) < mp.mpf('1e-12')
    assert max(errors) < mp.mpf('1e-10')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    with mp.workdps(72):
        replay()
