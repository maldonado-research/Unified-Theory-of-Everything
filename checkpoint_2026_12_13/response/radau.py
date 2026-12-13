"""Independent full-filter replay in comoving variables, starting at cutoff."""
from math import exp, factorial, log, log1p, sqrt
from pathlib import Path
from fractions import Fraction as Q
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp


HERE = Path(__file__).resolve().parent
INPUT = HERE.parents[1]/'checkpoint_2026_12_12'/'autonomous'/'AUTONOMOUS.json'
NAMES = ('center', 'offset', 'orthogonal', 'cubic')
TIMES = (1e-7, 1e-6, 3e-6, 1e-5, 1e-4, 1e-3)
W = 4e-5
CREST = .0012
SHOULDER = .00003
A0 = 4.7
LEAK = .01
START = 2.4e-6


def loads():
    data = json.loads(INPUT.read_text())['guarded']
    subset = {r['name']: r for r in data if r['name'] in NAMES}
    for row in subset.values():
        assert (row['cap'], row['start_density'], row['rise'], row['seed'],
                row['gap']) == (220., START, 2e-7, 50., .04)
    return subset


def material(phi):
    """Return V, V' and damping. Evaluate the positive-field potential."""
    r = phi/CREST
    if r <= 1:
        return .01272*r*r*(3-2*r), 63.6*r*(1-r), 1.
    r = (phi-CREST)/SHOULDER
    h = sqrt(2*.01272/.0025)
    if r <= 1:
        d = h-SHOULDER*r**3*(1-r/2)
        return .00125*d*d, -.0025*d*r*r*(3-2*r), 1+7*r
    d = h-(phi-CREST)+SHOULDER/2
    return .00125*d*d, -.0025*d, 8.


def target(q, z):
    """Return c² b with q=phi/W and z=c^4 D."""
    v = min(1., max(0., (q-.04)/.96))
    r = min(1., max(0., (z-START)/2e-7))
    s = 1-min(1., max(0., q))
    main = (.161*30/(W*.96))*(v*(1-v))**2
    return main + 50.*r*r*(3-2*r)*s*s*(3-2*s)


def prelude(row, fine):
    """Coast to the analytic gate time with fixed total comoving energy."""
    c = row['a']/A0
    X = row['x']*c**2
    z = row['D']*c**4
    heat = row['rho']*c**4
    E = row['e']*c**4
    assert abs(.5*X*X+z+heat-E) < 1e-11 and 0 < z < START
    t = -log1p(-2*(START-z)/X**2)/(2*LEAK)
    assert abs(t-row['start']) < 1e-11

    def coast(t, y):
        N, H = y
        inv = exp(-2*N)
        K, e = inv/A0**2, E*inv**2
        return H, K-2*row['mu']*K**2-4*e*(1+e)

    sol = solve_ivp(coast, (0., t), (log(c), row['H']), method='Radau',
                    rtol=1e-11, atol=1e-15, max_step=t/(12 if fine else 6))
    assert sol.success and max(sol.y[1]) < 0.
    N, H = sol.y[:, -1]
    return t, np.array([N, H, 0., 0., X*exp(-LEAK*t), START, heat, 0., E, 0., 0.])


def run(row, tau, fine):
    assert tau > 0.
    t, initial = prelude(row, fine)
    mu = row['mu']
    out = dict(name=row['name'], tau=tau, start=t)
    maxima = np.zeros(3)

    def rhs(time, y):
        N, H, q, U, X, z, heat, B, E, delta, parts = y
        c = exp(N)
        u, x = U/c**3, X/c**2
        V, slope, gamma = material(W*q)
        R = (.5*X*X+z+heat)/c**4
        K = 1/(A0*c)**2
        command = target(q, z)
        drive = B*x-slope-gamma*u
        # E=c^4 e from the integrated work equation drives the geometry.
        return (H, K-2*mu*K*K-(1+E/c**4)*(3*u*u+4*R), u/W,
                c**3*drive, -LEAK*X-B*c*c*u, LEAK*X*X, c**4*gamma*u*u,
                (command/c**2-B)/tau, H*c**4*(4*V-u*u),
                (B*c**2-command)*u, tau*B*c*c*(drive-H*u))

    def check(sol):
        N, H, q, U, X, z, heat, B, E, delta, parts = sol.y
        c = np.exp(N)
        V = np.array([material(W*r)[0] for r in q])
        energy = c**4*V+.5*(U/c)**2+.5*X**2+z+heat
        K, e = (A0*c)**-2, energy/c**4
        errs = [max(abs(energy-E)), max(abs(H*H+K-mu*K*K-e*(2+e))),
                max(abs(delta+tau*B*U/c-parts))]
        maxima[:] = np.maximum(maxima, errs)
        assert min(z) > 0. and min(heat) > 0. and min(B) > -1e-9
        assert min(np.diff(z)) > -1e-14 and min(np.diff(heat)) > -1e-14
        assert max(H) < 1e-12 and min(U) > -1e-12

    def reach(index, level, direction):
        def event(time, y):
            return y[index]-level
        event.terminal = True
        event.direction = direction
        return event

    def segment(end, step, index, level, monitor=True):
        nonlocal t, initial
        events = [reach(index, level, 1)]
        if monitor:
            events.append(reach(3, 0., -1))
        sol = solve_ivp(rhs, (t, end), initial, method='Radau', events=events,
                        max_step=step if fine else 2*step,
                        rtol=1e-10 if fine else 3e-9,
                        atol=np.array([1e-14, 1e-14, 1e-12, 1e-14, 1e-14,
                                       1e-18, 1e-18, 1e-10, 1e-14, 1e-14,
                                       1e-14])*(1. if fine else 10.))
        assert sol.success and sol.status == 1
        check(sol)
        t, initial = sol.t[-1], sol.y[:, -1]
        return bool(len(sol.t_events[0]))

    # Avoid a false zero-velocity event at the instant the starter engages.
    segment(.05, 2e-5, 2, .04, monitor=False)
    assert initial[3] > 0.
    if segment(.05, 1e-5, 2, 1.):
        out.update(exit=t, x_exit=initial[4]*exp(-2*initial[0]), B_exit=initial[7])
        assert segment(.05, 2e-5, 2, .00018/W)
        out.update(probe_time=t, probe_x=initial[4]*exp(-2*initial[0]))
        crossed = segment(.1, .0001, 2, CREST/W)
    else:
        crossed = False
    N, H, q, U, X, z, heat, B, E, lag, parts = initial
    out.update(event=t, phi=W*q, u=U*exp(-3*N), x=X*exp(-2*N), lag=lag)
    if crossed:
        assert out['u'] > 0.
        out.update(status='turn', crest=t)
        assert segment(.2, 4e-5, 2, (CREST+SHOULDER)/W)
        out.update(shoulder=t)
        assert segment(10., .02, 1, 0.)
        out.update(turn=t, radius=A0*exp(initial[0]), slope=rhs(t, initial)[1])
        assert out['slope'] > 0. and out['radius'] > sqrt(2*mu)
    else:
        assert 0 < out['phi'] < CREST and rhs(t, initial)[3] < 0.
        out.update(status='stall')
    return out, maxima


def compare(actual, reference):
    assert actual.keys() == reference.keys()
    differences = {}
    for key, value in actual.items():
        if isinstance(value, str):
            assert value == reference[key]
        else:
            error = abs(value-reference[key])
            assert error < 2e-10+2e-7*abs(value), (key, error, value, reference[key])
            differences[key] = error
    return differences


def check_stall_box():
    """Endpoint bounds in the sufficient stall criterion in RADAU.md."""
    lo, hi = Q('.00018')/Q('.0012'), Q('.0011')/Q('.0012')
    height = Q('.01272')
    slope_scale = 6*height/Q('.0012')
    assert 0 < lo < hi < 1
    assert height*hi**2*(3-2*hi)+Q('.036')**2/2 > Q('.013089')
    assert min(slope_scale*q*(1-q) for q in (lo, hi)) > Q('4.858')
    assert Q('.01')+Q('.162')/Q('4.858') < Q('.044')
    assert 2*Q('.005') == Q('.01')
    assert 3*Q('.017') < 1


def check_rotation():
    """Exit boxes, integral angles, and a uniform rotation error."""
    crest, Wq, width = Q('.01272'), Q('.00004'), Q('.0012')
    duration = Q('.0008')
    q = Wq/width
    V = crest*q*q*(3-2*q)
    kinetic = Q('.9955')*Q('.013')-Q('.162')*Wq-Q('.01')*Q('.162')**2*Q('.005')-V
    # Alternating bounds for exp(-.8). For exp(-8), invert a positive sum.
    lo = sum(Q('-.8')**k/factorial(k) for k in range(8))
    hi = lo+Q('.8')**8/factorial(8)
    assert sum(Q(8)**k/factorial(k) for k in range(6)) > 400
    assert Q('.39')*(1-Q(1,400)) > Q('.38')
    assert Q('2.29')*(1-hi) > Q('1.25')
    assert Q('2.31')*(1-lo) < Q('1.28')
    assert Q('1.28')**2 < 2
    upper = (Wq+Q('.162')*duration)/width
    assert upper < Q('.5')
    assert Q('63.6')*upper*(1-upper) + Q('.162')*(1+Q('.024')) < 9
    for x, u, angle, sine, cosine in (('.007', '.16', '.38', '.37', '1'),
                                      ('.103', '.12', '1.25', '.92', '.33')):
        x, u, angle, sine, cosine = map(Q, (x, u, angle, sine, cosine))
        assert 2*kinetic-x*x > u*u
        assert angle-angle**3/6 > sine
        assert 1-angle**2/2+angle**4/24 < cosine
        assert x*cosine-u*sine+9*duration < -Q('.036')
    assert Q('63.6')*q*(1-q) > Q('2.04')
    assert Q('.07')*Q('.002') >= Q('.00018')-Wq
    assert Q('.005')+duration+Q('.002') < Q('.01')
    assert Q('.005')+duration+Q('.002')+Q('.07')/Q('2.04') < Q('.044')


def check_exit(row):
    if row['tau'] == 1e-4:
        assert 0 < row['x_exit'] < .007 and 3900 < row['B_exit'] < 4000
    elif row['tau'] == 1e-3:
        assert 0 < row['x_exit'] < .103 and 2290 < row['B_exit'] < 2310
    else:
        return
    assert row['exit'] < .005


def calculate():
    check_stall_box()
    check_rotation()
    rows, errors = [], {}
    maxima = np.zeros((2, 3))
    starts = loads()
    for name in NAMES:
        for tau in TIMES:
            lo, err_lo = run(starts[name], tau, False)
            hi, err_hi = run(starts[name], tau, True)
            maxima = np.maximum(maxima, [err_lo, err_hi])
            for field, delta in compare(hi, lo).items():
                errors[field] = max(errors.get(field, 0.), delta)
            assert hi['lag'] > 0.
            for r in (lo, hi):
                check_exit(r)
                assert 0 < r['probe_time'] < .01
                assert (r['probe_x'] <= -.036) == (r['status'] == 'stall')
            assert hi['status'] == ('turn' if tau <= 1e-5 else 'stall')
            rows.append(hi)
            print(name, tau, hi['status'], hi['event'], hi['lag'])
    print('Resolution differences', {k: float(v) for k, v in errors.items()})
    print('Energy, geometry, lag residuals by resolution', maxima)
    assert maxima.max() < 2e-10
    return rows


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    path = HERE/'RADAU.json'
    if sys.argv[1:] == ['--write']:
        path.write_text(json.dumps(calculate(), indent=2, allow_nan=False)+'\n')
    elif not sys.argv[1:]:
        for actual, reference in zip(calculate(), json.loads(path.read_text()), strict=True):
            compare(actual, reference)
        print('PASS 24 finite response runs in two resolutions')
    else:
        raise SystemExit('usage: radau.py [--write]')
