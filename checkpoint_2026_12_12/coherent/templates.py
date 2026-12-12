"""A common two-coordinate receiver for the incident signals in wall proper time.

Inputs stop separately. The precomputed receiver runs to T on every trial.
No readout, bulk return or transfer into the scalar is assumed in this test.
"""
from math import log, pi, sqrt
from pathlib import Path
import sys
import json

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'drive'))
import drive as d

T, ETA = .01, .999
FACTORS = np.arange(-6, 11)/4


def incoming(angle, bins, fine):
    """Integrate geometry and primitive of J. Use physical wall time."""
    s = d.s
    start = np.array(d.initial(angle))
    # 18 is the mass integral. 19,20,21 are donor time, J and J² integrals.
    def rhs(t, state):
        a, H, _, _, e = state[:5]
        R, _, X1, X2, v1, v2 = state[12:18]
        m, v, beta, mu, bs, ds = s.geometry(state)
        signal = -s.G1*v1-s.G2*v2
        J = ds*sqrt(s.E0*a)*signal
        derivative = np.zeros_like(state)
        derivative[0] = a*H
        derivative[1] = a**-2 - 2*mu*a**-4 - 4*(1+e)*e - J*J/a**4
        derivative[4] = J*J/a**4-4*H*e
        derivative[12:19] = ds*np.array([
            v, -R*beta/(1+R*R)-2*m/R**3, s.OMEGA*v1, 4*s.OMEGA*v2,
            -s.OMEGA*X1+s.G1*signal/2, -4*s.OMEGA*X2+s.G2*signal/2,
            -2*s.E0*signal**2*bs])
        derivative[19:] = [ds, J, J*J]
        return derivative

    def stop(t, state):
        return state[19]-d.STOP
    stop.terminal = True
    sol = solve_ivp(rhs, (0., T), start, method="DOP853", dense_output=True,
                    rtol=1e-12 if fine else 5e-11, atol=1e-15 if fine else 1e-13,
                    max_step=T/(512 if fine else 176), events=stop)
    assert sol.success and sol.status == 1 and sol.t[-1] < T
    a, H, _, _, e = sol.y[:5]
    mu = np.array([s.geometry(z)[3] for z in sol.y.T])
    assert np.max(abs(H**2+a**-2-e*(2+e)-mu/a**4)) < 1e-10
    assert np.max(abs(mu-sol.y[18])) < 1e-9 and np.min(a-sol.y[12]) > 0
    assert np.max(abs(a**4*e-sol.y[21])) < 1e-10 and sol.y[21,-1] > 0
    primitive = sol.sol(np.minimum(np.linspace(0., T, bins+1), sol.t[-1]))[20]
    return np.diff(primitive)/sqrt(sol.y[21,-1]), sol.t[-1], sol.y[21,-1]


def basis(inputs, dt):
    """Sum and difference of the two normalized, binned end templates."""
    p, q = inputs[:, 0], inputs[:, len(FACTORS)-1]
    p = p/np.linalg.norm(p)
    q = q/np.linalg.norm(q)
    h = np.stack([p+q, q-p], axis=1)
    h /= np.linalg.norm(h, axis=0)*sqrt(dt)
    np.testing.assert_allclose(dt*h.T@h, np.eye(2), atol=1e-12)
    return h


def receiver(h, dt):
    """Backward construction with c=√2 f and z=X/√2."""
    Phi = np.eye(2)
    controls = []
    for row in h[::-1]:
        c = sqrt(ETA)*np.linalg.solve(Phi, row)
        u = dt*(c@c)
        assert 0 <= u < 1
        r = sqrt(1-u)
        A = np.eye(2)-dt*np.outer(c, c)/(1+r)
        Phi = Phi@A
        controls.append((c, A, r))
    np.testing.assert_allclose(Phi@Phi.T, (1-ETA)*np.eye(2), atol=1e-12)
    controls.reverse()
    return controls


def solve(data):
    I = np.stack([row[0] for row in data], axis=1)
    dt = T/len(I)
    h = basis(I, dt)
    controls = receiver(h, dt)
    cost = peak = 0.
    z = np.zeros((2, I.shape[1]))
    for (c, A, r), integral in zip(controls, I):
        cost -= log(r)
        peak = max(peak, np.linalg.norm(c)/(sqrt(2)*r))
        z = A@z+np.outer(c, integral)
    assert abs(cost+log(1-ETA)) < 1e-9
    np.testing.assert_allclose(z, sqrt(ETA)*h.T@I, atol=1e-11)
    fractions = np.sum(z*z, axis=0)
    assert np.max(fractions) <= ETA+1e-12
    sv = np.linalg.svd(I[:, :len(FACTORS)]/sqrt(dt), compute_uv=False)
    return fractions, z[0]**2, peak, sv, z


def evaluate(bins, fine):
    angles = d.s.ANGLE0 + FACTORS*(d.s.ANGLE1-d.s.ANGLE0)
    all_angles = np.r_[angles, angles+pi/2]
    data = [incoming(angle, bins, fine) for angle in all_angles]
    fractions, first, peak, sv, z = solve(data)
    # Cell averages are projections. The missing cross term is bounded
    # by the product of the orthogonal residual norms.
    endpoints = np.array([data[i][0] for i in (0, len(FACTORS)-1)])
    G = endpoints @ endpoints.T/(T/bins)
    assert np.all(np.diag(G) < 1)
    residual = sqrt(np.prod(1-np.diag(G)))
    upper = (1+abs(G[0, 1])+residual)/2
    rows = [dict(factor=FACTORS[i % len(FACTORS)], angle=angle,
                 cutoff=data[i][1], E_J=data[i][2], z1=z[0,i], z2=z[1,i],
                 capture=fractions[i], first=first[i])
            for i, angle in enumerate(all_angles)]
    return dict(T=T, eta=ETA, bins=bins, peak_f=peak, cost_f=-log(1-ETA),
                endpoint_gram=G.tolist(), overlap_residual_bound=residual,
                one_output_upper=upper, singular_values=sv.tolist(),
                two_mode_mean_projection=sum(sv[:2]**2)/len(FACTORS),
                rows=rows[:len(FACTORS)], rotated=rows[len(FACTORS):])


def main():
    coarse = evaluate(16384, False)
    result = evaluate(32768, True)
    rows, rotated = result["rows"], result["rotated"]
    gap = max(abs(a["capture"]-b["capture"])
              for key in ("rows", "rotated") for a, b in zip(coarse[key], result[key]))
    assert gap < 3e-6
    assert min(r["capture"] for r in rows) > .99893
    assert .73 < min(r["capture"] for r in rotated)
    assert max(r["capture"] for r in rotated) < .77
    assert .969 < result["one_output_upper"] < .9692
    assert abs(coarse["one_output_upper"]-result["one_output_upper"]) < 1e-6
    assert 279 < result["peak_f"] < 281
    keys = ("bins", "peak_f", "one_output_upper", "overlap_residual_bound")
    result["checks"] = dict(coarse={k: coarse[k] for k in keys},
                            max_capture_difference=gap)
    if '--write' in sys.argv:
        (HERE/'TEMPLATES.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    else:
        saved = json.loads((HERE/'TEMPLATES.json').read_text())
        for group in ("rows", "rotated"):
            for a, b in zip(saved[group], result[group], strict=True):
                assert a.keys() == b.keys()
                np.testing.assert_allclose([a[k] for k in b], list(b.values()), atol=1e-9, rtol=1e-8)
        for key in result.keys()-{"rows", "rotated", "checks"}:
            np.testing.assert_allclose(saved[key], result[key], atol=1e-9, rtol=1e-8)
    print("templates", result["one_output_upper"], min(r["capture"] for r in rows),
          min(r["capture"] for r in rotated), result["peak_f"], gap)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    main()
