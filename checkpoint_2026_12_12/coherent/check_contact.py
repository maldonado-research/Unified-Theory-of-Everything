"""Local thermal grazing test at fixed launch geometry and total energy.

q is the imposed residual bath fraction in parts per million. These
preparations probe the release model independently of the capture control.
The temperature proxy T=rho**(1/4) starts positive throughout the scan.
"""
import json
from math import pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from receiver_independent import k, release


def peak(row, q, fine):
    a, H, e, mu = (row[name] for name in ('a', 'H', 'e', 'mu'))
    loss, omega = 1e-6*q, 5000.
    initial = [a, H, 0., 0., sqrt(2*(1-loss)*e), (loss*e)**.25]

    def rhs(t, z, mode):
        a, H, p, u, x, T = z
        if mode == 'climb':
            # Extend the cubic for trial evaluations up to the crest event.
            b = p/k.WIDTH
            V = k.HEIGHT*b*b*(3-2*b)
            slope = 6*k.HEIGHT*b*(1-b)/k.WIDTH
        else:
            V, slope = k.potential(p)
        h = 3*u*u+2*x*x+4*T**4
        energy = V+.5*(u*u+x*x)+T**4
        w = omega*sin(omega*t)**2 if mode == 'rotate' else 0.
        return (a*H, 1/a**2-2*mu/a**4-(1+energy)*h,
                u, w*x-slope-(3*H+500*T**3)*u, -w*u-2*H*x, 125*u*u-H*T)

    def crest(t, z, mode):
        return z[2]-k.WIDTH

    def maximum(t, z, mode):
        return rhs(t, z, mode)[1]

    def crossing(t, z, mode):
        return z[1]

    def inner(t, z, mode):
        return z[0]-sqrt(2*mu)

    inner.direction = -1
    crest.terminal = inner.terminal = True
    maximum.direction = -1

    def arc(mode, t, state, stop, step, events=None):
        sol = solve_ivp(rhs, (t, stop), state, args=(mode,), method='DOP853',
                        max_step=step if fine else 2*step, events=events,
                        rtol=2e-12 if fine else 1e-10, atol=1e-16 if fine else 1e-14,
                        dense_output=True)
        assert sol.success
        a, H, p, u, x, T = sol.y
        E = np.array([k.potential(v)[0] for v in p])+.5*(u*u+x*x)+T**4
        assert min(T) > 0 and min(a) >= sqrt(2*mu)-1e-12
        assert max(abs(H**2+1/a**2-mu/a**4-E*(2+E))) < 1e-10
        return sol

    rotation = arc('rotate', 0., initial, pi/omega, .025/omega)
    climb = arc('climb', rotation.t[-1], rotation.y[:, -1], .2, .00005, crest)
    assert climb.status == 1 and max(climb.y[1]) < 0 and min(climb.y[3]) > 0
    ridge = arc('ridge', climb.t[-1], climb.y[:, -1], climb.t[-1]+.005, .000025)
    assert ridge.y[2,-1] > k.WIDTH+k.SHOULDER and max(ridge.y[1]) < 0
    post = arc('post', ridge.t[-1], ridge.y[:, -1], 45., .04, (maximum, crossing, inner))
    assert post.status == 1 and post.y[1, -1] < 0.
    assert len(post.t_events[0]) == 1 and 10. < post.t_events[0][0] < 12.
    t = post.t_events[0][0]
    a, H, p, u, x, T = post.y_events[0][0]
    assert abs(rhs(t, post.y_events[0][0], 'post')[1]) < 1e-12
    V, slope = k.potential(p)
    energy = V+.5*(u*u+x*x)+T**4
    # At H=0 the exact curvature simplifies to this expression.
    at_contact = 2*(1+energy)*u*(3*slope+500*T**3*u)
    return t, H, at_contact, post


def contact(row, fine):
    q = brentq(lambda r: peak(row, r, fine)[1], .70, .76, xtol=1e-10)
    t, H, curvature, sol = peak(row, q, fine)
    assert abs(H) < 1e-11 and curvature < 0
    step = .003
    numerical = (sol.sol(t+step)[1]+sol.sol(t-step)[1]-2*H)/step**2
    np.testing.assert_allclose(numerical, curvature, rtol=1e-5)
    widths = []
    for dq in (.001, .00025):
        _, below, _, left = peak(row, q-dq, fine)
        _, above, _, right = peak(row, q+dq, fine)
        assert below < 0 < above
        assert len(left.t_events[1]) == 0 and len(right.t_events[1]) == 2
        enter, leave = right.t_events[1]
        assert enter < t < leave
        derivative = (above-below)/(2*dq)
        widths.append(leave-enter)
        # Quadratic normal form for the two H=0 times, to leading order.
        estimate = sqrt(-8*derivative*dq/curvature)
        np.testing.assert_allclose(widths[-1], estimate, rtol=.005)
    np.testing.assert_allclose(widths[0]/widths[1], 2., rtol=.005)
    if fine:
        # Recheck both inner probes with Radau in comoving variables.
        E = row['e']*row['a']**4
        for offset, expected in ((-.00025, 'failed'), (.00025, 'temporary')):
            S = E*1e-6*(q+offset)
            probe = release(dict(row, X=sqrt(2*(E-S)), S=S), 'thermal')
            assert probe['status'] == expected
            if expected == 'temporary':
                np.testing.assert_allclose(probe['stop']-probe['turn'], widths[-1], rtol=1e-4)
    return np.array([q, t, curvature, derivative, *widths])


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    data = json.loads(Path(__file__).with_name('RECEIVER.json').read_text())
    for factor in (0, 1):
        row = next(v for v in data['launches'] if v['factor'] == factor)
        coarse, fine = contact(row, False), contact(row, True)
        print(factor, 'q, t, curvature, dH_peak/dq and widths', fine)
        np.testing.assert_allclose(coarse, fine, rtol=1e-5)
    print('PASS  two local thermal contacts')
