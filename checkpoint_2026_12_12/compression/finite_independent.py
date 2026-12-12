"""Independent homogeneous evolution of the finite post-pulse closure.

At elapsed proper time t=1 or a later test time, keep the prepared
heat-line background and set three new internal coordinates to zero. No mirror condition is imposed on
the new equations. Evolve the comoving remainder S=a^4(r-|x|^2/2)
and X=a^2 x alongside a redundant total comoving energy integral.
"""

import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"material"))
import kinetic_independent as k


def prepared(angle, method):
    pulse = k.illuminate(angle, method, True)
    mu = pulse.y[-1, -1]
    # Both interactions coincide while phi is below .08.
    wall = solve_ivp(lambda t, z: k.wall(z, mu, 0., False, True),
                     (0., 2.5), pulse.y[:11, -1], method=method,
                     rtol=1e-12, atol=2e-16, max_step=.005, dense_output=True)
    assert wall.success and max(wall.y[2]) < .08
    k.check_constraint(wall.y, mu)
    return wall.sol, mu


def handoff(wall, t):
    a, H, phi, u, W, Q, B, D, A, eta, M = wall(t)
    return np.array([a, H, phi, u, W+Q, B, D, A, M, 0., 0., 0., W+Q])


def local(z, adjusted):
    a, H, phi, u, S, B, D, A, M = z[:9]
    X = z[9:12]
    r = (S+X.dot(X)/2)/a**4
    t = min(1., max(0., (phi.real-.08)/.08)) if adjusted else 0.
    g = k.B_STAR*t*t*(3-2*t)
    gp = k.B_STAR*6*t*(1-t)/.08
    b, d, Y = k.coupling(phi), D-g, D-B
    h = np.array([(B+D)/2-g, .5*b*Y-gp*(A+Y)+M/2, 0.])
    q = np.array([b, 0., 1.])
    N2 = 1e-6+h.dot(h)+d*d*(.25+(.5*b-gp)**2)+M*M/16
    f = np.sqrt(r/N2)/32
    p = r/3-f*h.dot(X)/a**2
    F = -f*q.dot(X)/a**2
    return r, p, F, b, d, h, q, f


def rhs(t, z, adjusted, mu):
    a, H, phi, u, S, B, D, A, M = z[:9]
    X = z[9:12]
    r, p, F, b, d, h, q, f = local(z, adjusted)
    V, slope = k.potential(phi)
    e = V+u*u/2+r
    theta = 3*H
    RX = np.array([X[0], X[1]+X[2], -X[1]])
    Xdot = a*a*f*(h*theta+q*u)-f*f*RX
    Sdot = f*f*(X[0]**2+X[1]**2)
    total = a**4*(-theta*(p-r/3)-F*u)
    return np.array([a*H, 1/a**2-2*mu/a**4-3*(1+e)*(u*u+r+p),
                     u, F-theta*u-slope, Sdot, b*u, -theta*d, 0., u-theta*M/2,
                     *Xdot, total])


def sound2(z, adjusted):
    """Differentiate p along the compression direction delta(log n) = 1.

    Fixed phi, u and a. The directions are delta r = K, delta D = d,
    delta M = M/2, delta x = 2 x/3 - ell. Convert to S and X first.
    Only D, M, S and X vary. Local normalization uses unconjugated dots.
    """
    a, M = z[0], z[8]
    x = z[9:12]/a**2
    r, p, F, b, d, h, q, f = local(z, adjusted)
    K = r+p
    delta = np.zeros_like(z)
    dx = 2*x/3-f*h
    delta[4] = a**4*(K-x.dot(dx))
    delta[6], delta[8] = d, M/2
    delta[9:12] = a*a*dx
    step = 1e-25
    dp = local(z+1j*step*delta, adjusted)[1].imag/step
    return dp/K


def arc(wall, mu, adjusted, t0, method):
    def peak(t, z):
        return rhs(t, z, adjusted, mu)[1]

    peak.direction = -1

    def threshold(t, z):
        return z[0]-sqrt(2*mu)

    threshold.direction = -1
    threshold.terminal = True
    sol = solve_ivp(lambda t, z: rhs(t, z, adjusted, mu), (t0, 40.), handoff(wall, t0),
                    method=method, rtol=3e-12 if method == "DOP853" else 3e-11,
                    atol=3e-16, max_step=.035, dense_output=True,
                    events=(peak, threshold, lambda t, z: z[1], lambda t, z: z[3]))
    assert sol.status == 1
    assert len(sol.t_events[0]) == 1 and not len(sol.t_events[3])
    a, H, phi, u, S = sol.y[:5]
    E = S+np.sum(sol.y[9:12]**2, axis=0)/2
    assert max(abs(E-sol.y[12])) < 1e-10
    assert min(S) > 0. and min(np.diff(S)) > -1e-13
    assert min(u) > 0. and H[-1] < 0.
    assert abs(a[-1]-sqrt(2*mu)) < 1e-12
    energy = E/a**4+u*u/2+np.array([k.potential(x)[0] for x in phi])
    assert max(abs(H**2+1/a**2-mu/a**4-energy*(2+energy))) < 5e-10
    return sol


def landmarks(sol):
    return np.array([sol.t[-1], sol.y[1, -1], sol.y_events[0][0, 1], sol.t_events[0][0]])


def sample(sol, t, adjusted):
    assert sol.t[0] <= t <= sol.t[-1]
    z = sol.sol(t)
    a, H, phi, u, S, B, D, A, M = z[:9]
    r, p = local(z, adjusted)[:2]
    c2 = sound2(z, adjusted)
    assert r > 0. and r+p > 0. and .2 < c2 < .47
    return np.r_[a, H, phi, u, r, D, M, z[9:12]/a**2, c2]


def counterfactual(name, wall, mu, adjusted):
    def test(t0):
        s = arc(wall, mu, adjusted, t0, "DOP853")
        peak = landmarks(s)[2]
        H_zeros = s.t_events[2]
        assert len(H_zeros) == (2 if peak > 0. else 0)
        return peak, H_zeros

    peak, times = test(2.)
    if name == "center":
        assert -.00021 < peak < -.00018
    else:
        assert .00008 < peak < .00010
        assert 4.58 < times[0] < 4.59 and 5.26 < times[1] < 5.28
    print("start 2.0  peak and H zeros", peak, times)
    peak, times = test(2.5)
    assert .0007 < peak < .0012
    assert 4.14 < times[0] < 4.31 and 6.36 < times[1] < 6.66
    print("start 2.5  peak and H zeros", peak, times)
    lo, hi = (2.098, 2.100) if name == "center" else (1.957, 1.959)
    assert test(lo)[0] < 0. < test(hi)[0]
    print("opposite peak signs at starts", lo, hi)


def calculate():
    records = {}
    for name, angle in k.CASES:
        wall, mu = prepared(angle, "DOP853")
        control, mass = prepared(angle, "Radau")
        for adjusted in (False, True):
            sol = arc(wall, mu, adjusted, 1., "DOP853")
            ref = arc(control, mass, adjusted, 1., "Radau")
            assert not len(sol.t_events[2]) and not len(ref.t_events[2])
            mark = landmarks(sol)
            assert mark[2] < 0. and sol.t[-1] > 8.
            np.testing.assert_allclose(mark, landmarks(ref), atol=2e-10, rtol=1e-7)
            states = {}
            for time in (1, 2, 3, 4, 5, 8):
                states[time] = sample(sol, time, adjusted)
                np.testing.assert_allclose(states[time], sample(ref, time, adjusted),
                                           rtol=2e-7, atol=2e-11)
            speeds = [sound2(z, adjusted) for z in sol.y.T]
            assert .2 < min(speeds) <= max(speeds) < .47
            print(name, "adjusted" if adjusted else "base")
            print("stop, H_stop, H_peak, peak time", mark)
            print("sampled c2 range", min(speeds), max(speeds))
            records[name, adjusted] = (mark, states)
            counterfactual(name, wall, mu, adjusted)
    return records


def compare(records, archive):
    max_err = np.zeros(11)
    landmark_err = np.zeros(4)
    checked = set()
    for run in archive["runs"]:
        key = (run["pulse"], run["adjusted"])
        assert run["start"] == 1 and key not in checked
        checked.add(key)
        mark, states = records[key]
        target = [run[k] for k in ("stop", "stop_H", "peak_H", "peak_time")]
        assert run["boundary"] and not run["zeros"]
        np.testing.assert_allclose(mark, target, rtol=2e-6, atol=2e-10)
        landmark_err = np.maximum(landmark_err, abs(mark-target))
        assert [row["time"] for row in run["samples"]] == list(states)
        for row in run["samples"]:
            target = [row[k] for k in ("a", "H", "phi", "u", "r", "D", "M")]
            target = np.r_[target, row["x"], row["c2"]]
            actual = states[row["time"]]
            np.testing.assert_allclose(actual, target, rtol=2e-7, atol=2e-11)
            max_err = np.maximum(max_err, abs(actual-target))
    assert checked == records.keys()
    print("Maximum differences for stop, H_stop, H_peak, peak time", landmark_err)
    print("Maximum differences for a H phi u r D M x1 x2 x3 c2", max_err)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    compare(calculate(), json.loads((HERE/"FINITE.json").read_text()))
    print("PASS  Four finite responses and later handoff checks")
