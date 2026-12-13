"""Independent one-mode check in conformal time with canonical position and momentum."""
import json
from math import exp, log, log1p, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
CUTOFF = HERE.parents[1] / 'checkpoint_2026_12_12/autonomous/AUTONOMOUS.json'
W, GUARD = 4e-5, .04
Z0, RISE, PILOT = 2.4e-6, 2e-7, 50.
TOP, WIDTH, BARRIER, M2 = .0012, 3e-5, .01272, .0025
OMEGA, LEAK = 1/4.7, .01


def scalar(phi):
    """Return V, V_phi, G, G_phi, including both sides of every join."""
    if phi <= TOP:
        z = phi/TOP
        return BARRIER*z*z*(3-2*z), (6*BARRIER/TOP)*z*(1-z), phi, 1.
    z = (phi-TOP)/WIDTH
    distance = sqrt(2*BARRIER/M2)
    if z < 1.:
        g = sqrt(1+7*z)
        G = TOP+(2*WIDTH/21)*(g**3-1)
        distance -= WIDTH*z**3*(1-z/2)
        slope = -M2*distance*z*z*(3-2*z)
    else:
        g = sqrt(8.)
        G = TOP+(2*WIDTH/21)*(g**3-1)+g*(phi-TOP-WIDTH)
        distance -= phi-TOP-WIDTH/2
        slope = -M2*distance
    return M2*distance**2/2, slope, G, g


def transfer(phi, d):
    """Primitive I and partials in phi and d, with d = c^4 D."""
    h = min(1., max(0., (d-Z0)/RISE))
    start = PILOT*h*h*(3-2*h)
    ds = 6*PILOT*h*(1-h)/RISE
    if phi <= 0:
        return start*phi, start, ds*phi
    if phi >= W:
        return .161+start*W/2, 0., ds*W/2
    z = phi/W
    v = max(0., (z-GUARD)/(1-GUARD))
    main = .161*v**3*(10-15*v+6*v*v)
    dm = (.161*30/(W*(1-GUARD)))*v*v*(1-v)**2
    seed = phi*(1-z*z+z**3/2)
    return main+start*seed, dm+start*(1-z*z*(3-2*z)), ds*seed


def hit(index, target, direction, stop=True):
    def event(eta, y):
        return y[index]-target
    event.terminal = stop
    event.direction = direction
    return event


def trajectory(row, weight, fine):
    assert (row['cap'], row['gap'], row['start_density'], row['rise'], row['seed']) == (
        220., GUARD, Z0, RISE, PILOT)
    mu, coupling = row['mu'], sqrt(weight)
    c0 = row['a']/4.7
    X0, d0, r = c0**2*row['x'], c0**4*row['D'], c0**4*row['rho']
    start = -log1p(-2*(Z0-d0)/X0**2)/(2*LEAK)
    N_min = log(sqrt(2*mu)/4.7)
    eta = 0.
    state = [0., log(c0), row['H'], 0., 0., X0, d0, 0., 0., 0., c0**4*row['e'], 0.]
    limits = [hit(2, 0., 1), hit(1, N_min, -1)]
    residuals = np.zeros(3)

    def system(eta, y, audit=False):
        t, N, H, phi, U, A, d, q, p, work, total, _ = y
        c = exp(N)
        a, u = 4.7*c, U/c**3
        V, slope, G, g = scalar(phi)
        I, I_phi, I_d = transfer(phi, d)
        X = A-I
        Y = coupling*G-OMEGA*q
        E = (Y*Y+p*p)/2
        R = (X*X/2+d+r+E)/c**4
        e = V+u*u/2+R
        if audit:
            return H*H+1/a**2-mu/a**4-e*(2+e), E-work, c**4*e-total
        dH = 1/a**2-2*mu/a**4-(1+e)*(3*u*u+4*R)
        dd = LEAK*X*X
        power = c*coupling*g*Y*u
        return (c, c*H, c*dH, c*u, I_phi*X-coupling*g*Y-c**4*slope,
                c*(I_d*dd-LEAK*X), c*dd, p, OMEGA*Y, power,
                c**5*H*(4*V-u*u), max(0., -power))

    def solve(step, events):
        nonlocal eta, state
        sol = solve_ivp(system, (eta, 50.), state, method='Radau', events=events,
                        max_step=step if fine else step*2,
                        rtol=2e-11 if fine else 1e-9, atol=2e-15 if fine else 1e-13)
        assert sol.status == 1, sol.message
        assert np.min(sol.y[6]) > 0 and r > 0
        for time, y in zip(sol.t, sol.y.T, strict=True):
            np.maximum(residuals, np.abs(system(time, y, True)), out=residuals)
        eta, state = sol.t[-1], sol.y[:, -1]
        return sol

    for index, value, step in [(6, Z0, 1e-4), (3, W, 1e-5), (3, TOP, 1e-4),
                               (3, TOP+WIDTH, 1e-5)]:
        segment = solve(step, [hit(index, value, 1), *limits])
        assert len(segment.t_events[0]) == 1
        if index == 6:
            assert abs(state[0]-start) < 1e-11
        if value == TOP:
            crest = state[0]
    last = solve(.01, [*limits, hit(3, TOP, 0, False), hit(3, W, -1, False),
                       hit(4, 0., 1, False)])
    turn = bool(len(last.t_events[0]))
    t, N, H, phi, U, A, d, q, p, _, _, returned = state
    c = exp(N)
    slope = system(eta, state)[2]/c
    assert slope > 0 if turn else H < 0
    E = ((coupling*scalar(phi)[2]-OMEGA*q)**2+p*p)/2
    assert max(residuals) < 1e-8, residuals
    return dict(name=row['name'], weight=weight, event='turn' if turn else 'contracts',
                crest=crest, recross=[v[0] for v in last.y_events[2]],
                W_down=[v[0] for v in last.y_events[3]], end=t, radius=4.7*c,
                slope=slope, H=H, phi=phi, u=U/c**3, q=q, p=p, bath=E, eta=eta,
                returned=returned, minima=[v[3] for v in last.y_events[4]],
                constraint=residuals[0], work=residuals[1], balance=residuals[2])


def grid(fine):
    for row in json.loads(CUTOFF.read_text())['guarded']:
        if row['name'] in ('center', 'orthogonal'):
            for weight in (0., .05, .055, .06, .1):
                result = trajectory(row, weight, fine)
                print(result['name'], weight, result['event'], result['end'],
                      result['recross'], result['W_down'], flush=True)
                yield result


def compare(rows, reference, external=False):
    index = {(r['name'], r['weight']): r for r in reference}
    assert len(index) == len(reference)
    if not external:
        assert len(index) == len(rows)
    for r in rows:
        other = index[r['name'], r['weight']]
        assert r['event'] == other['event']
        keys = ['crest', 'recross', 'end', 'radius', 'slope', 'H', 'phi', 'u', 'bath', 'eta']
        if not external:
            keys += ['q', 'p', 'W_down', 'returned', 'minima']
        for k in keys:
            np.testing.assert_allclose(r[k], other[k], rtol=2e-5, atol=1e-9,
                                       err_msg=str((r['name'], r['weight'], k)))
        assert abs(r['end']-other['end']) < 1e-5
        assert abs(r['radius']-other['radius']) < 1e-8
        assert max(other[k] for k in ('constraint', 'work')) < 1e-8


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    a = list(grid(False))
    b = list(grid(True))
    assert len(b) == 10
    compare(a, b)
    for row in b:
        assert (row['event'] == 'turn') == (row['weight'] >= .055)
        if row['weight'] == .1:
            down, up = row['recross']
            assert down < row['W_down'][0] < up < row['end']
            assert any(v < W for v in row['minima'])
        else:
            assert not row['recross'] and not row['W_down']
        if row['weight']:
            assert row['returned'] > 0.
    path = HERE/'DIRECT.json'
    if sys.argv[1:] == ['--write']:
        path.write_text(json.dumps(b, indent=2, allow_nan=False)+'\n')
    elif not sys.argv[1:]:
        compare(b, json.loads(path.read_text()))
        compare(b, json.loads((HERE/'SINGLE.json').read_text()), external=True)
    else:
        raise SystemExit('usage: direct.py [--write]')
    print('Canonical one-mode Radau checks passed for ten cases.')
