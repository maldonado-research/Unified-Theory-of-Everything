"""Check the four saved grids without running or importing either solver."""
import json
from math import isfinite, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
CORE = ('center', 'offset', 'orthogonal')
NAMES = (*CORE, 'cubic', 'antipode', *(f'sector{i}' for i in range(8)))
RATES = (.01, .05, .055, .06, .1, 1., 10., 100., 1000., 10000., 1e6)
WEIGHTS = (0., .05, .055, .06, .1, .3, 10.)
LIMIT = dict(crest=1e-10, recross=1e-8, end=1e-6, radius=1e-8,
             H=1e-9, slope=1e-9, phi=1e-8, u=1e-8, bath=1e-9)


def grid(names, params):
    return {(name, p) for name in names for p in params}


def load(file, param, expected, masses):
    entries = json.loads((HERE / (file+'.json')).read_text())
    rows = {(r['name'], r[param]): r for r in entries}
    assert len(rows) == len(entries) and rows.keys() == expected, file
    for (name, p), r in rows.items():
        if file == 'RADAU':
            r['recross'] = [r[key] for key in ('down_time', 'up_time') if key in r]
            assert r['recrossings'] == r['upward'] == len(r['recross'])/2
        if param == 'rate':
            turns = p >= .06 or (p == .055 and name in (
                'orthogonal', 'sector2', 'sector3', 'sector4', 'sector5'))
            crossings = 2 if p in (.05, .055, .06, .1) else 0
        else:
            turns = .055 <= p <= .3
            crossings = 2 if p in (.1, .3) else 0
            if p == 10:
                crossings = 39 if name == 'orthogonal' else 38
        assert r['event'] == ('turn' if turns else 'contracts')
        times = [0., r['crest'], *r['recross'], r['end']]
        assert len(r['recross']) == crossings and all(a < b for a,b in zip(times, times[1:]))
        floor = sqrt(2*masses[name])
        if turns:
            assert abs(r['H']) < 1e-10 and r['slope'] > 0 and r['radius'] > floor
        else:
            assert r['H'] < 0 and abs(r['radius']-floor) < 1e-10
        assert r['bath'] >= 0
        for key in ('constraint', 'work', 'balance'):
            if key in r:
                assert 0 <= r[key] < 1e-9
    print(file, sum(r['event']=='turn' for r in entries), 'turns in', len(rows))
    return rows


def match(main, other, **extra):
    for key, limit in {**LIMIT, **extra}.items():
        if key == 'recross':
            errors = [abs(t-u) for label, r in other.items()
                      for t,u in zip(main[label][key], r[key], strict=True)]
        else:
            errors = [abs(main[label][key]-r[key]) for label,r in other.items()]
        assert all(isfinite(e) and e < limit for e in errors), key
        print(f'  {key:12} {max(errors):.6g} < {limit:g}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    src = HERE.parents[1]/'checkpoint_2026_12_12/autonomous/AUTONOMOUS.json'
    mu = {r['name']:r['mu'] for r in json.loads(src.read_text())['guarded']}
    full = grid(CORE, RATES)
    bath = load('BATH', 'rate', full | grid(NAMES, (.05, .055, .06, .1, 100.)), mu)
    radau = load('RADAU', 'rate', full, mu)
    match(bath, radau, start=1e-12, exit=1e-10, shoulder=1e-10, Z=1e-8, dissipated=1e-9)
    single = load('SINGLE', 'weight', grid(CORE, WEIGHTS) | grid(NAMES, (.05,.055,.1)), mu)
    direct = load('DIRECT', 'weight', grid(('center','orthogonal'), WEIGHTS[:5]), mu)
    match(single, direct, eta=1e-6)
    late = {k for k,r in single.items() if 'later' in r}
    assert late == grid(('center',), (.055,.1,.3))
    for label in sorted(late):
        r = single[label]
        assert r['late_time'] > r['end'] and r['late_radius'] > r['radius']
        if label[1] == .055:
            assert r['later'] == 'maximum' and abs(r['late_H']) < 1e-10
        else:
            assert r['later'] == 'radius100' and abs(r['late_radius']-100) < 1e-9
            assert r['late_H'] > 0
        print(label, r['later'], r['late_time'], r['late_radius'])
