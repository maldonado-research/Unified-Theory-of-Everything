"""Material inertia and a heat line on the same donor inputs as wave_capture.

Use the sibling launch equations and geometry. Independent donor coordinates
and energy integration appear in kinetic_independent.py. Times on the pulse
are donor proper times. Reset the wall clock at the end of illumination.
"""
import json
from math import asinh, cos, sin, pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "wave_capture"))
import simulate as source


def parts(z, j, line, adjusted):
    a, H, phi, u, r, B, D, A = z[:8]
    g, gp = source.adjustment(phi, adjusted)
    beta, C, Y = B-g, (B+D)/2-g, D-B
    Z = source.coupling(phi)*u + 3*H*C
    P = C*(2*j-Z)+Y*source.coupling(phi)*u/2-gp*u*(A+Y)
    pressure = P + line*z[11]*u/2
    bare = 4*z[9]/3 + P
    combined = 4*r/3 + pressure
    fraction = -3*bare/(4*z[10]) if z[10] > 0 else 0.
    return bare, combined, fraction, pressure, Z


def rhs(z, mu, j, line, adjusted=False):
    # First nine coordinates match simulate.wall. The others are the wave
    # and heat densities and the signed heat endpoint m=-w_heat/Q.
    a, H, phi, u, r = z[:5]
    out = source.wall(z, mu, j, adjusted)
    if line:
        out[1] -= 1.5*(1+source.energy(z))*u*z[11]
        out[3] -= 1.5*H*z[11]
    j_out = j-parts(z, j, line, adjusted)[4]
    out[9] = j_out*j_out-4*H*z[9]
    out[10] = u*u-4*H*z[10]
    out[11] = u-1.5*H*z[11]
    return out


def incoming(z):
    ds = source.geometry(z)[-1]
    return ds*sqrt(source.E0/z[0]**3)*(-source.G1*z[16]-source.G2*z[17])


def donor(s, z, line):
    R, _, x1, x2, v1, v2 = z[12:18]
    rest, v, beta, mu, bs, ds = source.geometry(z)
    signal = -source.G1*v1-source.G2*v2
    w = source.OMEGA
    return [*(rhs(z, mu, incoming(z), line)/ds), v,
            -R*beta/(1+R*R)-2*rest/R**3, w*v1, 4*w*v2,
            -w*x1+source.G1*signal/2, -4*w*x2+source.G2*signal/2,
            -2*source.E0*signal**2*bs]


def check(sol, mu=None):
    assert sol.success
    z = sol.y
    a, H, _, _, r = z[:5]
    e = np.array([source.energy(u) for u in z.T])
    if mu is None:
        mu = np.array([source.geometry(u)[3] for u in z.T])
        assert max(abs(mu-z[18])) < 2e-8 and min(a-z[12]) > 0
    err = max(abs(H*H+1/a**2-e*(2+e)-mu/a**4))
    assert err < 2e-9 and max(abs(r-z[9]-z[10])) < 2e-10
    assert min(r) > -1e-12 and max(z[8]) <= 5+1e-12
    return err


def launch(factor, line, fine):
    angle = source.ANGLE0 + factor*(source.ANGLE1-source.ANGLE0)
    R, M, E = source.R0, source.MU0, source.E0
    beta = M/(4*E)+E/R**2
    alpha = asinh(sqrt(beta**2-1-R**2)/sqrt(1+R**2))
    z0 = [*source.arrive(), *([0.]*10), R, alpha, cos(angle), sin(angle), 0., 0., M]
    stop = 4*pi/source.OMEGA
    opts = dict(method="DOP853", rtol=5e-13 if fine else 4e-11,
                atol=4e-16 if fine else 3e-14, dense_output=True)
    pulse = solve_ivp(donor, (0., stop), z0, args=(line,), **opts,
                      max_step=stop/(512 if fine else 160))
    error = check(pulse)
    assert max(pulse.y[1]) < 0 and max(pulse.y[2]) < source.WIDTH
    tail = pulse.y[:12, -1]
    mu = source.geometry(pulse.y[:, -1])[3]
    def gate(t, z):
        return z[2] - (source.WIDTH+source.SHOULDER)
    def reverse(t, z):
        return z[3]
    gate.terminal = reverse.terminal = True
    reverse.direction = -1
    climb = solve_ivp(lambda t, z: rhs(z, mu, 0., line), (0., .2), tail, **opts,
                      max_step=.00007 if fine else .00022, events=(gate, reverse))
    error = max(error, check(climb, mu))
    assert climb.status == 1 and max(climb.y[1]) < 0
    passed = len(climb.t_events[0]) == 1
    if not passed:
        assert climb.y[2, -1] < source.WIDTH
    row = dict(factor=factor, passed=passed, gate_time=climb.t[-1],
               gate_phi=climb.y[2, -1], gate_speed=climb.y[3, -1])
    if passed:
        def turn(t, z):
            return z[1]
        turn.direction = 1
        turn.terminal = True
        result = solve_ivp(lambda t, z: rhs(z, mu, 0., line), (climb.t[-1], 25.),
                           climb.y[:, -1], events=turn, max_step=.045, **opts)
        error = max(error, check(result, mu))
        assert result.status == 1 and max(result.y[2]) < .08
        row.update(turn_time=result.t[-1], turn_radius=result.y[0, -1],
                   turn_phi=result.y[2, -1])
    return row, pulse, climb, mu, opts, error


def after(climb, mu, opts, line, adjusted, fine):
    # Stop the retarded solution at the first possible reflection.
    def echo(t, z):
        return z[8]-5
    echo.terminal = True
    result = solve_ivp(lambda t, z: rhs(z, mu, 0., line, adjusted),
                       (climb.t[-1], 40.), climb.y[:, -1], **opts, events=echo,
                       max_step=.035 if fine else .10)
    assert result.status == int(line)
    return result


def minimum(fn, left, right):
    result = minimize_scalar(fn, bounds=(left, right), method='bounded',
                             options=dict(xatol=1e-14))
    assert result.success
    return float(result.x), float(result.fun)


def pressure_test(pulse, line):
    def probe(s):
        z = pulse.sol(s)
        return parts(z, incoming(z), line, False)
    t = np.linspace(0., pulse.t[-1], 2501)
    values = np.array([probe(s)[:3] for s in t])
    # Independent of any minimum search, s=.0044 tests both trajectories.
    witness = probe(.0044)
    assert witness[0] < -4e-5 and witness[1] > 0
    assert np.all(values[1:, 1] > 0)
    crossings = np.where(values[:-1, 0]*values[1:, 0] < 0)[0]
    assert len(crossings) == 2
    start, stop = (brentq(lambda s: probe(s)[0], t[k], t[k+1]) for k in crossings)
    k = np.argmin(values[:, 0])
    time, low = minimum(lambda s: probe(s)[0], t[k-1], t[k+1])
    record = dict(witness_bare=witness[0], witness_total=witness[1],
                  start=start, stop=stop, bare_low=low, low_time=time)
    if not line:
        k = np.argmax(values[:, 2])
        when, neg = minimum(lambda s: -probe(s)[2], t[k-1], t[k+1])
        record.update(fraction=-neg, fraction_time=when)
        assert .4 < -neg < .75
    return record


def sample(sol, line, adjusted):
    t = np.linspace(sol.t[0], sol.t[-1], 2401)
    states = sol.sol(t).T
    values = np.array([parts(z, 0., line, adjusted)[:2] for z in states])
    assert min(values[:, 1]) > 0
    end = states[-1]
    rec = dict(t=t[-1], eta=end[8], radius=end[0], H=end[1], phi=end[2],
               memory=end[11], minimum_total_sample=min(values[:, 1]))
    if line:
        assert .08 < end[2] < .16 and abs(end[8]-5) < 1e-12
        assert end[1] > .14 and min(states[:, 3]) < 0
    else:
        assert end[8] < 5
        if not adjusted:
            tm, low = minimum(lambda s: parts(sol.sol(s), 0., False, False)[0], 29., 36.)
            rec.update(bare_dip=low, dip_time=tm)
    return rec


def calculate(fine):
    previous = json.loads((HERE.parent/'wave_capture'/'RESULTS.json').read_text())['mixtures']
    runs, detail, errors = [], {}, []
    for old in previous:
        factor = old['factor']
        row, pulse, climb, mu, opts, err = launch(factor, True, fine)
        assert row['passed'] == old['turned']
        runs.append(row)
        errors.append(err)
        if factor not in (0., 1.):
            continue
        for line in (True, False):
            if not line:
                row, pulse, climb, mu, opts, err = launch(factor, False, fine)
                errors.append(err)
                assert abs(row['turn_time']-old['turn_time']) < 2e-6
            d = dict(turn=row['turn_time'], pulse=pressure_test(pulse, line))
            assert min(parts(z, 0., line, False)[1] for z in climb.y.T) > 0
            for adjusted in (False, True):
                sol = after(climb, mu, opts, line, adjusted, fine)
                errors.append(check(sol, mu))
                rec = sample(sol, line, adjusted)
                if not line and not adjusted:
                    assert (rec['bare_dip'] < 0) == (factor == 0)
                d['adjusted' if adjusted else 'base'] = rec
            key = ('center' if factor == 0 else 'offset')+('_line' if line else '_old')
            detail[key] = d
    assert len(runs) == 17 and sum(r['passed'] for r in runs) == 12
    return dict(heat_line=runs, reference=detail, max_constraint_error=max(errors))


def compare(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for key in a:
            if key != 'max_constraint_error':
                compare(a[key], b[key])
    elif isinstance(a, list):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            compare(x, y)
    else:
        assert np.isclose(a, b, rtol=2e-5, atol=2e-12), (a, b)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    rough, full = calculate(False), calculate(True)
    compare(rough, full)
    if len(sys.argv) == 3 and sys.argv[1] == '--output':
        Path(sys.argv[2]).write_text(json.dumps(full, indent=2, allow_nan=False)+'\n')
    else:
        compare(full, json.loads((HERE/'RESULTS.json').read_text()))
    print('PASS  17 mixtures, two heat laws, two pressure choices, friction and kinetic checks')
