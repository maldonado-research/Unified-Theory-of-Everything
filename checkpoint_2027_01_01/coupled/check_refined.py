"""Compare simultaneous refinements at all four delays with the res=24 grid."""
from math import isclose, isfinite

import campaign
import numpy as np
from summary import rows, zeros, centers, delays, intercept, predict


def check():
    fine = rows('refined.csv')
    base = rows('results.csv')
    jobs = list(campaign.refined())
    assert len(fine) == 2*len(jobs) == 40
    names = 'x D res ne nm nl order steps dz'.split()
    pairs = []
    for i, job in enumerate(jobs):
        x, d = job[:2]
        assert job == (x, d, 32, 16, 16, 8, 6, 8, 1/8192)
        coarse = (x, d, 24, 12, 12, 6, 6, 4, 1/4096)
        earlier = [r for r in base if tuple(r[k] for k in names) == coarse]
        assert len(earlier) == 2 and earlier[0]['radius'] < earlier[1]['radius']
        for r, old in zip(fine[2*i:2*i+2], earlier, strict=True):
            assert tuple(r[k] for k in names) == job
            assert all(map(isfinite, r.values()))
            assert 0 <= r['residual'] < 3e-13 and 0 < r['iterations'] < 60
            assert r['nt'] > old['nt']
            for k in ('time','radius'):
                assert isclose(r[k], old[k], rel_tol=1e-12)
            assert r['full'] - r['first'] == r['feedback']
            assert r['full'] * old['full'] > 0 and r['feedback'] * old['feedback'] > 0
            pairs.append((r, old))

    # Empirical regression envelopes, not a truncation bound. Use 1e-5 on
    # ordinary full signals of scale 1e-11. Near a leading zero use an
    # absolute comparison to avoid division by a vanishing static target.
    # Feedback changes are tested after dividing by delay, in slope units.
    for x in centers + zeros:
        group = [r for r in fine if r['x'] == x]
        assert [r['D'] for r in group] == [d for d in delays for _ in range(2)]
        full = np.array([r['full'] for r in group]).reshape(4, 2)
        response = np.array([r['feedback']/r['D'] for r in group]).reshape(4, 2)
        lead, _, _, target = predict(x)
        diff = max(abs(intercept(full)-lead))
        err = max(abs(intercept(response)/target-1))
        print('Launch', x, 'absolute intercept and relative slope discrepancies', diff, err)
        assert diff < (5.e-17 if x in zeros else 2.2e-6*abs(lead))
        assert err < 1.2e-5
        if x == centers[1]:
            assert 1.30e-19 < abs(group[-2]['full']/group[-2]['common']) < 1.34e-19

    for at_zero in (False, True):
        group = [(r, old) for r, old in pairs if (r['x'] in zeros) == at_zero]
        assert len(group) == (16 if at_zero else 24)
        for k in ('full','first'):
            peak = max(abs(r[k]-old[k]) for r, old in group)
            print('Nominal zero', at_zero, k, 'peak absolute change', f'{peak:.6g}')
            assert peak < 1e-16
            if not at_zero:
                relative = max(abs(old[k]/r[k]-1) for r, old in group)
                print(k, 'peak relative change', f'{relative:.6g}')
                assert relative < 1e-5
        # The normalized difference constraint has a small denominator
        # at a leading zero. Track both envelopes without assuming that
        # successive meshes lower the residual point by point.
        worst = max(abs(r['constraint']) for r, _ in group)
        print('Nominal zero', at_zero, 'peak refined constraint', f'{worst:.6g}')
        assert worst < (1.5e-4 if at_zero else 3e-6)

    feedback = max(abs(r['feedback']-old['feedback']) for r, old in pairs)
    slope = max(abs(r['feedback']-old['feedback'])/r['D'] for r, old in pairs)
    print('Peak changes in feedback and feedback per delay', f'{feedback:.6g}', f'{slope:.6g}')
    # The respective signal scales in this grid are 1e-15 and 1e-13.
    assert feedback < 1e-20 and slope < 1e-18
    assert max(abs(r['common_constraint']) for r in fine) < 3e-7
    for key in ('common','frozen'):
        assert max(abs(old[key]/r[key]-1) for r, old in pairs) < 2e-8


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    check()
