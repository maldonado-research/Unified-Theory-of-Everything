"""Comoving Radau reproduction of autonomous release, including long continuations.

Use donor velocity, integrated mass and receiver time during illumination.
Receiver variables through first turn are N=log(a/A0), H, phi, U, X, L, B
and a separate energy integral. With c=a/A0 the four comoving components
are U=c^3 u, X=c^2 x, L=c^4 D, B=c^4 rho.
"""
import json
from math import atan2, cos, exp, log, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'material'))
import kinetic_independent as k

CENTER = k.CASES[0][1]
CASES = dict(center=CENTER, offset=k.CASES[1][1], orthogonal=CENTER+pi/2,
             cubic=atan2(-k.G1, 4*k.G2), antipode=CENTER+pi)
CASES.update({f'sector{i}': i*pi/8 for i in range(8)})
LIMIT, WIDTH, LEAK = 2.4e-6, .00004, .01


def arrival(angle):
    delay = quad(lambda r: 1/(1+r*r-k.MU0/r**2), k.R0, k.A0)[0]
    light = brentq(lambda t: quad(lambda z: sqrt(k.MU0-z*z)/(k.MU0-z*z-z),
                                  0., t)[0]-delay, 0., .1, xtol=1e-16)
    a = sqrt(k.MU0-light*light)
    beta = k.MU0/(4*k.E0)+k.E0/k.R0**2
    v = sqrt(beta*beta-1-k.R0**2)
    return np.array([k.R0, v, cos(angle), sin(angle), 0., 0., k.MU0, 0.,
                     log(a/k.A0), -light/a**2, 0., 0., 0., 0., 0., 0.])


def physical(z):
    N, H, phi, U, X, L, B, _ = z
    d = exp(-N)
    a, u, x, D, rho = k.A0/d, d**3*U, d**2*X, d**4*L, d**4*B
    R = x*x/2+D+rho
    e = k.potential(phi)[0]+u*u/2+R
    return a, H, phi, u, x, D, rho, R, e


def step(s):
    return s*s*(3-2*s)


def wall(z, mu, j=0., stage='write', law='standard'):
    a, H, phi, u, x, D, rho, R, e = physical(z)
    c = a/k.A0
    q = min(1., max(0., phi/WIDTH))
    volume = law != 'standard'
    marker = 1/c**2 if volume else 1.
    readout = z[5] if volume else D  # L = D / marker² for the volume law.
    chi = step(min(1., max(0., (readout-LIMIT)/2e-7)))
    # The guard delays only the main transfer. The starter still sees q.
    guard = .04 if law == 'guarded' else 0.
    r = min(1., max(0., (q-guard)/(1-guard)))
    main = 30*.161/(WIDTH*(1-guard))*(r*(1-r))**2
    b = marker*(main+50*chi*(1-step(q)))
    # Evaluate f with a scaled 32-norm. Its sign matches the incident j.
    scale = max(abs(x), .0001, abs(j)/220)
    norm = ((x/scale)**32+(.0001/scale)**32+(j/(220*scale))**32)**(1/32)
    f = (j/scale)/norm
    V, slope = k.potential(phi)
    gamma = 1+7*min(1., max(0., (phi-k.WIDTH)/k.SHOULDER))
    # Continue each smooth branch through the terminal event only for
    # internal trial states, to avoid integrating across a derivative jump.
    if stage == 'coast':
        b = 0.
    elif stage == 'climb':
        r = phi/k.WIDTH
        slope = 6*k.HEIGHT*r*(1-r)/k.WIDTH
        gamma = 1.
    elif stage == 'ridge':
        r = (phi-k.WIDTH)/k.SHOULDER
        delta = sqrt(2*k.HEIGHT/k.M2)-k.SHOULDER*r**3*(1-r/2)
        slope = -k.M2*delta*r*r*(3-2*r)
        gamma = 1+7*r
    return np.array([H, 1/a**2-2*mu/a**4-(1+e)*(3*u*u+4*R)-j*j, u,
                     c**3*(b*x-slope-gamma*u), c*c*(f*(2*j-f*x)-LEAK*x-b*u),
                     LEAK*z[4]**2, c**4*((j-f*x)**2+gamma*u*u),
                     c**4*(j*j+H*(4*V-u*u))])


def donor(s, z):
    r, v, y, w, p, q, mu, time = z[:8]
    beta = sqrt(1+r*r+v*v)
    mass = k.E0*(1+y*y+w*w+p*p+q*q)/2
    signal = -k.G1*p-k.G2*q
    bs = beta+v-2*mass/r**2
    a, H, *_, e = physical(z[8:])
    dt = a*(1+e+H)/bs
    assert dt > 0
    j = signal*sqrt(k.E0/a**3)/dt
    dv = -r-2*beta*mass/r**3-beta*k.E0*signal**2/(2*mass)
    return np.array([v, dv, k.OMEGA*p, 4*k.OMEGA*q,
                     -k.OMEGA*y+k.G1*signal/2, -4*k.OMEGA*w+k.G2*signal/2,
                     -2*k.E0*signal**2*bs, dt, *(dt*wall(z[8:], mu, j))])


def check(z, mu):
    N, H, phi, U, X, L, B, energy = z
    # The cubic launch has a very high-order zero of L at first light.
    # Allow sub-roundoff absolute integration artifacts without clipping.
    assert min(L) > -1e-30 and min(B) > -1e-30
    assert min(np.diff(L)) > -1e-14 and min(np.diff(B)) > -1e-14
    d = np.exp(-N)
    y = (d/k.A0)**2
    e = np.array([k.potential(v)[0] for v in phi])+.5*(U*d**3)**2+(L+B+.5*X*X)*d**4
    assert max(abs(e/d**4-energy)) < 1e-10
    assert max(abs(H**2+y-mu*y*y-e*(2+e))) < 1e-10


def solve(fine, rhs, start, end, initial, step, event=None):
    sol = solve_ivp(rhs, (start, end), initial, method='Radau', events=event,
                    max_step=step if fine else 2*step,
                    rtol=5e-11 if fine else 1e-9, atol=1e-16 if fine else 1e-15)
    assert sol.success and (event is None or sol.status == 1)
    return sol


def launch(name, fine):
    duration = 4*pi/k.OMEGA
    sol = solve(fine, donor, 0., duration, arrival(CASES[name]), duration/400)
    r, v, y, w, p, q, bulk, time = sol.y[:8]
    mass = k.E0*(1+y*y+w*w+p*p+q*q)/2
    assert max(abs(bulk-4*mass*(np.sqrt(1+r*r+v*v)-mass/r**2))) < 1e-8
    assert min(k.A0*np.exp(sol.y[8])-r) > 0 and min(np.diff(time)) > 0
    check(sol.y[8:], bulk)
    mu, z = bulk[-1], sol.y[8:, -1]
    a, H, phi, u, x, D, rho, R, e = physical(z)
    assert x > 0 and max(sol.y[9]) < 0 and D < LIMIT and phi == u == 0
    row = dict(name=name, a=a, H=H, mu=mu, e=e, eta=x*x/(2*e), D=D, rho=rho,
               x=x, elapsed=time[-1])

    # All three readout laws are inactive throughout illumination.
    assert max(sol.y[13]) < LIMIT and max(sol.y[13]*np.exp(-4*sol.y[8])) < LIMIT
    return row, z, fine


def trajectory(launched, law):
    assert law in ('standard', 'volume', 'guarded')
    volume = law != 'standard'
    base, z, fine = launched
    row = dict(base)
    mu = row['mu']

    def start(t, z):
        return z[5]*(1. if volume else exp(-4*z[0]))-LIMIT

    def exit_gate(t, z):
        return z[2]-WIDTH

    def crest(t, z):
        return z[2]-k.WIDTH

    def shoulder(t, z):
        return z[2]-k.WIDTH-k.SHOULDER

    def turn(t, z):
        return z[1]

    t = 0.
    for stage, label, event, step in (
            ('coast', 'start', start, .0001), ('gate', 'exit', exit_gate, .00001),
            ('climb', 'crest', crest, .0001), ('ridge', 'shoulder', shoulder, .00003),
            ('roll', 'turn', turn, .02)):
        event.terminal = True
        event.direction = 1
        sol = solve(fine, lambda t, z: wall(z, mu, stage=stage, law=law),
                    t, 10., z, step, event)
        check(sol.y, mu)
        assert min(sol.y[3]) > -1e-13 and max(sol.y[1]) < 1e-12
        t, z = sol.t[-1], sol.y[:, -1]
        row[label] = t
        if label == 'exit':
            row['remainder'] = physical(z)[4]
        elif label == 'shoulder':
            row['inward'] = -z[1]
    row['radius'] = k.A0*exp(z[0])
    row['slope'] = wall(z, mu, law=law)[1]
    assert row['slope'] > 0 and row['radius'] > sqrt(2*mu)
    return row, z


def continuation(row, z, fine):
    """From the first zero, evolve log(a/a_turn) to t=18000 from cutoff."""
    mu, amin = row['mu'], row['radius']
    a, H, phi, u, x, D, rho, R, e = physical(z)
    # Now phi is beyond the shoulder and b=0. The loss from x contributes exactly
    # the heat entering D, so all three radiation terms close on R.
    assert phi > k.WIDTH+k.SHOULDER and u > 0 and abs(H) < 1e-12
    initial = [0., H, phi, u, R]

    def rhs(t, state):
        N, H, p, u, R = state
        y = exp(-2*N)/amin**2
        V, slope = k.potential(p)
        e = V+u*u/2+R
        return (H, y-2*mu*y*y-(1+e)*(3*u*u+4*R), u,
                -slope-(3*H+8)*u, 8*u*u-4*H*R)

    def down(t, state):
        return state[1]

    down.direction = -1

    def integrate(equation, start, stop, state, step, events=None):
        sol = solve_ivp(equation, (start, stop), state, method='Radau', events=events,
                        max_step=step if fine else 2*step, rtol=1e-11 if fine else 3e-10,
                        atol=1e-16 if fine else 3e-15)
        assert sol.success
        return sol

    first = integrate(rhs, row['turn'], 20., initial, .1, down)
    late = integrate(rhs, 20., 18000., first.y[:, -1], 40., down)
    residual = 0.
    for arc in (first, late):
        N, H, p, u, R = arc.y
        assert len(arc.t_events[0]) == 0 and min(H[1:]) > 0
        assert min(p) > k.WIDTH+k.SHOULDER and max(p) < k.STAR and min(u) > 0 and min(R) > 0
        e = np.array([k.potential(v)[0] for v in p])+u*u/2+R
        y = np.exp(-2*N)/amin**2
        residual = max(residual, max(abs(H*H+y-mu*y*y-e*(2+e))))
        assert min(rhs(t, v)[1]+v[1]**2 for t, v in zip(arc.t, arc.y.T)) > 0
    assert residual < 1e-10 and late.t[-1] == 18000.
    N, H, p, u, R = late.y[:, -1]

    if fine:
        def rate(v):
            N, p, u, R = v
            y = exp(-2*N)/amin**2
            e = k.potential(p)[0]+.5*u*u+R
            return sqrt(e*(2+e)+mu*y*y-y)

        def reduced(t, v):
            N, p, u, R = v
            h = rate(v)
            return h, u, -k.potential(p)[1]-(3*h+8)*u, 8*u*u-4*h*R

        projected = integrate(reduced, 20., 18000., first.y[[0, 2, 3, 4], -1], 40.)
        test = projected.y[:, -1]
        print(row['name'], 'late differences N H and residual',
              abs(N-test[0]), abs(H-rate(test)), residual)
        assert abs(N-test[0]) < 1e-5 and abs(H-rate(test)) < 1e-8
    return np.array([N, H, p, u, R])


def verify(reference):
    cases = ('standard', 'volume', 'guarded')
    columns = ('a', 'H', 'mu', 'e', 'eta', 'D', 'rho', 'x', 'elapsed', 'start',
               'exit', 'crest', 'shoulder', 'turn', 'radius', 'remainder', 'inward', 'slope')
    center = {}
    errors = np.zeros(len(columns))
    internal = np.zeros(len(columns))

    def vector(row):
        return np.array([row[key] for key in columns])

    for name in CASES:
        coarse, fine = launch(name, False), launch(name, True)
        for law in cases:
            ref, = [r for r in reference[law] if r['name'] == name]
            assert ref['status'] == 'turn'
            first, initial = trajectory(coarse, law)
            second, state = trajectory(fine, law)
            a, b, c = map(vector, (first, second, ref))
            errors = np.maximum(errors, abs(b-c))
            internal = np.maximum(internal, abs(a-b))
            np.testing.assert_allclose(a, b, rtol=1e-6, atol=1e-13)
            np.testing.assert_allclose(b, c, rtol=1e-6, atol=1e-13)
            if name == 'center':
                center[law] = b
            if name == 'antipode':
                np.testing.assert_allclose(b, center[law], rtol=1e-10, atol=1e-14)
            if law != 'guarded' and name in ('center', 'offset', 'orthogonal'):
                late = continuation(first, initial, False)
                target = continuation(second, state, True)
                print(name, law, 'e-folds and H', target[0], target[1],
                      'resolution differences', abs(target[0]-late[0]), abs(target[1]-late[1]))
                np.testing.assert_allclose(target, late, rtol=1e-5)
                assert abs(target[0]-late[0]) < 1e-4
    print('Maximum absolute differences for', *columns)
    print('Radau resolutions', internal)
    print('Radau vs reference', errors)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    verify(json.loads((HERE/'AUTONOMOUS.json').read_text()))
    print('PASS  thirteen launches, thirty-nine autonomous turns and six runs to t=18000')
