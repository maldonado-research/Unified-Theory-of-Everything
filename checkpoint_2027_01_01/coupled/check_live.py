"""Recompile the orbit kernel and replay three archived runs at both receivers."""
from math import isclose, isfinite

from campaign import centers, zeros
from evolve import compile_stream, evolve
from summary import rows


def check():
    # The same-grid tolerances allow floating-point and compiler differences.
    # Compare the tiny signed signals on a fixed absolute scale. For F and R
    # divide by an order-dependent scale, never by a measured leading zero.
    tests = [(centers[1], .005, 8, 0), (zeros[0], .0025, 12, 6),
             (centers[2], .00125, 16, 0)]
    with compile_stream() as dll:
        for x, delay, res, terms in tests:
            settings = (x, delay, res, 12, 12, 6, 6, 4, 1/4096)
            archived = rows('orders.csv' if terms else 'results.csv')
            names = 'x D res ne nm nl order steps dz'.split()
            expected = [r for r in archived if tuple(r[k] for k in names) == settings]
            assert len(expected) == 2 and expected[0]['radius'] < expected[1]['radius']
            live = evolve(dll, *settings, terms=terms)
            for r, saved in zip(live, expected, strict=True):
                assert r.keys() == saved.keys() and all(map(isfinite, r.values()))
                assert all(r[k] == saved[k] for k in names + ['nt'])
                assert 0 < r['iterations'] < 60 and 0 <= r['residual'] < 3e-13
                for k in ('radius', 'time', 'common', 'frozen'):
                    assert isclose(r[k], saved[k], rel_tol=1e-10), k
                for k in ('constraint', 'common_constraint'):
                    assert abs(r[k] - saved[k]) < 1e-6, k
                assert r['full']-r['first'] == r['feedback']
                for k in ('full', 'first'):
                    assert abs(r[k] - saved[k]) < 1e-20, k
                assert abs(r['feedback'] - saved['feedback']) < 1e-22
                for j in range(1, terms+1):
                    for key, scale in [('R', 1e-2), ('F', 1e-12)]:
                        name = key + str(j)
                        # Independent absolute floors by order, scaled down
                        # by 100 per passage from representative first terms.
                        tol = 1e-8 * scale * .01**(j-1)
                        assert abs(r[name] - saved[name]) < tol, name
            print('Fresh integration at both receivers passed', x, delay, res, terms)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    check()
