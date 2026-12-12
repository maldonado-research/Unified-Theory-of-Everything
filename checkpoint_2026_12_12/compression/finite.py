"""A finite response constitutive example with zero incident drive.

Start on the first heat-line solution at a specified transfer time, keep
the total material energy, and initialize three additional states at zero.
Integrate total r. This is not an evolution of the previous mirror.
"""
from pathlib import Path
import json
import sys
import numpy as np
from scipy.integrate import solve_ivp
from modes import m, HERE

TIMES = (1, 2, 3, 4, 5, 8)
R = np.array([[1., 0., 0.], [0., 1., 1.], [0., -1., 0.]])


def coefficients(z, adjusted, epsilon, delta):
    a, H, phi, u, r, B, D, A, M = z[:9]
    x = z[9:]
    g, gp = m.source.adjustment(phi, adjusted)
    b = m.source.coupling(phi)
    Y, d = D-B, D-g
    C = (B+D)/2-g
    G = b*Y/2-gp*(A+Y)+M/2
    h = np.array([C, G, 0.])
    q = np.array([b, 0., 1.])
    v = d*np.array([.5, b/2-gp, 0.])
    w = np.array([0., M/4, 0.])
    norm2 = delta**2 + h@h + v@v + w@w
    f = epsilon*np.sqrt(r/norm2)
    ell = f*h
    s = ell@x/r
    Jlog = (h@(v+w)+v@v+w@w/2)/norm2
    t = f*(v+w-h*Jlog)@x/r
    sound2 = (4/9-5*s/3+s*s/2+ell@ell/r-t)/(4/3-s)
    return f, ell, f*q, d, r/3-ell@x, -f*(q@x), sound2


def derivative(z, adjusted, epsilon, delta):
    a, H, phi, u, r, B, D, A, M = z[:9]
    x = z[9:]
    v, slope = m.source.potential(phi)
    f, ell, fq, d, p, F, _ = coefficients(z, adjusted, epsilon, delta)
    return (v+u*u/2+r, p, F, ell*3*H+fq*u-f*f*(R@x)-2*H*x, d, slope)


def evolve(end, mu, adjusted, fine, start, seed=(0., 0., 0.), first_attempt=False):
    epsilon, delta = 1/32, .001
    def rhs(t, z):
        a, H, phi, u, r, B, D, A, M = z[:9]
        e, p, F, dx, d, slope = derivative(z, adjusted, epsilon, delta)
        return np.array([a*H, a**-2-2*mu*a**-4-3*(1+e)*(u*u+r+p), u,
                         F-slope-3*H*u, -3*H*(r+p)-F*u, m.source.coupling(phi)*u,
                         -3*H*d, 0., u-1.5*H*M, *dx])
    def turn(t, z):
        return z[1]
    def reverse(t, z):
        return z[3]
    def inner(t, z):
        return z[0]-np.sqrt(2*mu)
    inner.terminal = True
    reverse.terminal = first_attempt
    reverse.direction = -1
    z0 = [*end[:8], end[11], *(np.sqrt(end[4])*np.asarray(seed))]
    sol = solve_ivp(rhs, (start, 40.), z0, method="DOP853", max_step=.025 if fine else .08,
                    atol=1e-15 if fine else 2e-13, rtol=3e-12 if fine else 2e-10,
                    events=(turn, reverse, inner), dense_output=True)
    return sol


def measure(z, t, mu, adjusted):
    a, H, phi, u, r, B, D, A, M = z[:9]
    x = z[9:]
    c2 = coefficients(z, adjusted, 1/32, .001)[-1]
    return dict(time=t, a=a, H=H, phi=phi, u=u, r=r, D=D, M=M, x=list(x), c2=c2)


def record(end, mu, adjusted, fine, start, seed=(0., 0., 0.), first_attempt=False):
    from scipy.optimize import minimize_scalar
    sol = evolve(end, mu, adjusted, fine, start, seed, first_attempt)
    assert sol.success and sol.status == 1
    a, H, phi, u, r = sol.y[:5]
    remainder = r-.5*np.sum(sol.y[9:]**2, axis=0)
    assert min(remainder) > 0 and min(np.diff(a**4*remainder)) > -1e-10
    e = np.array([m.source.energy(z) for z in sol.y.T])
    error = np.max(np.abs(H**2+a**-2-e*(2+e)-mu*a**-4))
    assert error < 5e-9
    c2 = [coefficients(z, adjusted, 1/32, .001)[-1] for z in sol.y.T]
    assert min(c2) > .20 and max(c2) < .47
    i = np.argmax(H)
    if 0 < i < H.size-1:
        mt = minimize_scalar(lambda t: -sol.sol(t)[1], method='bounded',
                             bounds=(sol.t[i-1],sol.t[i+1]), options=dict(xatol=1e-11))
        assert mt.success
        peak_time, peak = mt.x, -mt.fun
    else:
        peak_time, peak = sol.t[i], H[i]
    boundary = bool(len(sol.t_events[2]))
    assert boundary or first_attempt
    if boundary:
        assert H[-1] < 0 and abs(a[-1]**2-2*mu) < 2e-12
    else:
        assert phi[-1] < m.source.WIDTH
    assert (peak > 0) == bool(len(sol.t_events[0]))
    return sol, dict(adjusted=adjusted, start=start, stop=sol.t[-1], stop_H=H[-1],
                     peak_H=peak, peak_time=peak_time, zeros=list(sol.t_events[0]),
                     boundary=boundary, constraint=error)


def calculate(fine):
    runs, early, sensitivity = [], [], []
    for i in range(-6, 11):
        factor = i/4
        old, pulse, climb, mu, opts, _ = m.launch(factor, True, fine)
        _, first = record(pulse.y[:12, -1], mu, False, fine, 0., first_attempt=True)
        early.append(dict(factor=factor, original_turn=old['passed'], **first))
        if i not in (0, 4):
            continue
        name = 'center' if i == 0 else 'offset'
        background = m.after(climb, mu, opts, True, False, fine)
        for adjusted in (False, True):
            sol, row = record(background.sol(1.), mu, adjusted, fine, 1.)
            assert sol.t[-1] > 8. and row['peak_H'] < -.002
            samples = [measure(sol.sol(t), t, mu, adjusted) for t in TIMES]
            runs.append(dict(pulse=name, samples=samples, **row))
            for start in (1., 2., 2.5):
                z = background.sol(start)
                assert z[2] < .08 and z[1] < 0
                seeds = [np.zeros(3), *np.eye(3), *(-np.eye(3))]
                for seed in seeds:
                    if start == 1 and not any(seed):
                        item = row
                    else:
                        _, item = record(z, mu, adjusted, fine, start, seed)
                    sensitivity.append(dict(pulse=name, seed=list(seed), **item))
    assert len(early) == 17 and sum(row['boundary'] for row in early) == 12
    assert all(row['original_turn'] == row['boundary'] and not row['zeros'] for row in early)
    assert len(sensitivity) == 84 and all(row['boundary'] for row in sensitivity)
    for t, expected in [(1., (0, 0)), (2., (2, 10)), (2.5, (14, 14))]:
        for pulse, count in zip(('center', 'offset'), expected):
            rows = [z for z in sensitivity if z['start'] == t and z['pulse'] == pulse]
            assert len(rows) == 14 and all(len(z['zeros']) in (0, 2) for z in rows)
            assert sum(bool(z['zeros']) for z in rows) == count
    return dict(runs=runs, initial=early, sensitivity=sensitivity)


def compare(x, ref, key=''):
    if isinstance(x, dict):
        assert x.keys() == ref.keys()
        for k in x:
            compare(x[k], ref[k], k)
    elif isinstance(x, list):
        assert len(x) == len(ref)
        for a, b in zip(x, ref):
            compare(a, b, key)
    elif key == 'constraint':
        assert x < 5e-9 and ref < 5e-9
    elif isinstance(x, (int, str)):
        assert x == ref
    else:
        assert np.isclose(x, ref, rtol=2e-6, atol=2e-10), (key, x, ref)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    coarse, data = calculate(False), calculate(True)
    compare(data, coarse)
    if len(sys.argv) == 3 and sys.argv[1] == '--output':
        Path(sys.argv[2]).write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    else:
        compare(data, json.loads((HERE/'FINITE.json').read_text()))
    print('PASS  17 early classifications, 84 post-pulse preparations and cone checks')
