"""Compression on the previous heat-line backgrounds, before the first echo.

Integrate the velocity divergence w itself. Differentiate the coefficients
analytically. Time is wall proper time measured from the end of illumination.
"""
from pathlib import Path
from math import exp
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'material'))
import material as m

ELLS = (1024, 8192, 65536, 524288)


def point(state, mu, adjusted):
    """Linear operator on [delta phi, delta u, delta r, delta D, delta M, w].

    Separate the terms proportional to k^2, including the canonical scalar.
    """
    a, H, phi, u, r, B, D, A = state[:8]
    M, th = state[11], 3*H
    g, gp = m.source.adjustment(phi, adjusted)
    gpp = (6*m.source.B_STAR*(1-2*(phi-.08)/.08)/.08**2
           if adjusted and .08 < phi < .16 else 0.)
    X = 1e6*phi
    b = m.source.coupling(phi)
    bp = -1e6*X*b*(.2/(X**2+.01)+2/(X**2+69**2))
    Y, beta, d = D-B, B-g, D-g
    C = (beta+d)/2
    Z = b*u+th*C
    T = -beta*b-gp*(A+Y)+M/2
    L = -b*d+gp*(A+Y)-M/2
    G = (T-L)/2
    K = 4*r/3+u*T-th*C*C
    F = -(1+b*b)*u+th*L
    assert K > 0 and C != 0 and phi > m.source.WIDTH+m.source.SHOULDER
    assert abs(K-m.parts(state, 0., True, adjusted)[1]) < 2e-16
    # Tangent columns for independent variables. The last is the local
    # expansion, not a metric perturbation of canonical scalar dilution.
    x, U, R, J, N, w = np.eye(6)
    dC = (.5*b-gp)*x+J/2
    db = bp*x
    dY = J-b*x
    dT = -(b-gp)*b*x-beta*db-gpp*(A+Y)*x-gp*dY+N/2
    dL = -db*d-b*(J-gp*x)+gpp*(A+Y)*x+gp*dY-N/2
    dF = -(1+b*b)*U-2*b*u*db+w*L+th*dL
    dZ = db*u+b*U+C*w+th*dC
    dp = R/3-C*C*w-2*th*C*dC+T*U+u*dT
    dz = np.array([U, dF-th*U-m.source.M2*x,
                   2*(Z*dZ+u*U)-4*(th*R+w*r)/3,
                   -w*d-th*(J-gp*x), U-(w*M+th*N)/2])
    # Kdot includes the metric contribution through theta=3H.
    derivative = m.rhs(state, mu, 0., True, adjusted)
    bg = np.array([u, derivative[3], derivative[4], derivative[6], derivative[11],
                   3*derivative[1]])
    Kdot = (dp+R)@bg
    f0 = np.vstack([dz, -(5*H+Kdot/K)*w])
    f2 = np.zeros((6, 6))
    f2[1] = -x
    f2[5] = (dp-F*x)/K
    # Effective modulus for the frozen rate comparison. Only principal
    # compression terms of the r,D,M equations enter this projection.
    modulus = -dp[2:5]@dz[2:5, 5]
    assert abs(modulus-(4*r/9-2*C*Z/3-(u*gp+th*C)*d+M*u/4)) < 1e-16
    return f0, f2, dict(a=a, K=K, C=C, nu=C*C/K, b=b, T=T, L=L, G=G,
                        modulus=modulus)


def probe(sol, mu, adjusted, time, fine, ells=ELLS):
    start = sol.sol(time)
    _, _, values = point(start, mu, adjusted)
    modes = []
    for ell in ells:
        k0 = ell*(ell+2)/start[0]**2
        dt = 1/(values['nu']*k0)
        assert time+dt < sol.t[-1]
        end = sol.sol(time+dt)
        assert (.08 < start[2] < .16) == (.08 < end[2] < .16)
        def ode(s, y):
            state = sol.sol(time+dt*s)
            f0, f2, _ = point(state, mu, adjusted)
            k2 = ell*(ell+2)/state[0]**2
            return (dt*f0+dt*k2*f2)@y
        result = solve_ivp(ode, (0., 1.), np.eye(6)[-1], method='DOP853',
                           max_step=.1 if fine else .25, rtol=2e-12 if fine else 2e-10,
                           atol=1e-20 if fine else 1e-18)
        assert result.success and np.isfinite(result.y).all()
        final = result.y[-1, -1]
        modes.append(dict(ell=ell, dt=dt, theta=final))
    return dict(time=time, adjusted=adjusted, **values, modes=modes)


def run(fine):
    samples = []
    for factor, name in enumerate(('center', 'offset')):
        _, _, climb, mu, opts, _ = m.launch(float(factor), True, fine)
        for adjusted in (False, True):
            sol = m.after(climb, mu, opts, True, adjusted, fine)
            m.check(sol, mu)
            for t in (1, 5, 25):
                row = probe(sol, mu, adjusted, t, fine)
                assert 0 < row['modulus'] < row['K']
                assert abs(row['modes'][-1]['theta']*exp(1)-1) < 6e-6
                samples.append(dict(pulse=name, **row))
    return dict(samples=samples)


def compare(x, ref):
    if isinstance(x, dict):
        assert x.keys() == ref.keys()
        for key in x:
            compare(x[key], ref[key])
    elif isinstance(x, list):
        assert len(x) == len(ref)
        for a, b in zip(x, ref):
            compare(a, b)
    elif isinstance(x, (int, str)):
        assert x == ref
    else:
        assert np.isclose(x, ref, rtol=2e-6, atol=2e-10), (x, ref)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    coarse, data = run(False), run(True)
    compare(data, coarse)
    if len(sys.argv) == 3 and sys.argv[1] == '--output':
        Path(sys.argv[2]).write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    else:
        compare(data, json.loads((HERE/'MODES.json').read_text()))
    print("PASS  48 time-dependent harmonic tests with analytic derivatives")
