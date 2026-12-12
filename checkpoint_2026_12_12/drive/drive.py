"""Physical energies and donor rapidity. Time in the launch is donor proper time."""
import json
from math import asinh, cos, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'wave_capture'))
import simulate as s

EPS = 1/32
DELTA = 1.e-3
K_MIN = 4-3*sqrt(2)*EPS
STOP = 4*pi/s.OMEGA


def response(z):
    a, H, phi, u, r, B, D, A, M, x, y, w = z[:12]
    # g=0. The extension is only for trial steps through first light.
    b = s.coupling(phi)
    h1, h2 = (B+D)/2, (b*(D-B)+M)/2
    n2 = DELTA**2+h1**2+h2**2+D**2*(1+b*b)/4+M*M/16
    f = EPS*sqrt(max(r, 0.)/n2)
    P = -f*(h1*x+h2*y)
    F = -f*(b*x+w)
    return b, h1, h2, f, P, F


def wall(z, mu, j):
    a, H, phi, u, r, B, D, A, M, x, y, w = z[:12]
    b, h1, h2, f, P, F = response(z)
    V, slope = s.potential(phi)
    e, theta = V+u*u/2+r, 3*H
    K = 4*r/3+P
    return np.array([a*H, 1/a**2-2*mu/a**4-3*(1+e)*(u*u+K)-j*j,
                     u, F-theta*u-slope, j*j-theta*K-F*u, b*u,
                     j-theta*D, j, u-theta*M/2,
                     f*(h1*theta+b*u-2*j)-f*f*x-2*H*x,
                     f*h2*theta-f*f*(y+w)-2*H*y,
                     f*u+f*f*y-2*H*w])


def rhs(t, z):
    a, H = z[:2]
    R, _, X1, X2, v1, v2 = z[12:18]
    rest, v, beta, mu, bs, ds = s.geometry(z)
    signal = -s.G1*v1-s.G2*v2
    j = ds*sqrt(s.E0/a**3)*signal
    f = response(z)[3]
    # Keep separate quadratures for mass, elapsed time, heat and incident energy.
    return [*(wall(z, mu, j)/ds), v, -R*beta/(1+R*R)-2*rest/R**3,
            s.OMEGA*v1, 4*s.OMEGA*v2, -s.OMEGA*X1+s.G1*signal/2,
            -4*s.OMEGA*X2+s.G2*signal/2, -2*s.E0*signal**2*bs, 1/ds,
            a**4*((j+f*z[9])**2+(f*z[10])**2)/ds, j*j/ds]


def initial(angle):
    beta0 = s.MU0/(4*s.E0)+s.E0/s.R0**2
    alpha = asinh(sqrt(beta0**2-1-s.R0**2)/sqrt(1+s.R0**2))
    return [*s.arrive(), *([0.]*10), s.R0, alpha, cos(angle), sin(angle),
            0., 0., s.MU0, 0., 0., 0.]


def simulate(factor, fine):
    angle = s.ANGLE0+factor*(s.ANGLE1-s.ANGLE0)
    options = dict(method='DOP853', rtol=4e-13 if fine else 3e-11,
                   atol=1e-17 if fine else 5e-16)
    launch = solve_ivp(rhs, (0., STOP), initial(angle),
                       max_step=STOP/(512 if fine else 176), **options)
    assert launch.success
    z = launch.y
    a, H, phi, u, r = z[:5]
    mu = np.array([s.geometry(v)[3] for v in z.T])
    e = np.array([s.energy(v) for v in z.T])
    rho = r - (z[9:12]**2).sum(axis=0)/2
    S = a**4*rho
    margin = 2*mu+K_MIN*S-a*a
    err = np.max(abs(H**2+1/a**2-mu/a**4-e*(2+e)))
    assert err < 1e-10 and max(abs(mu-z[18])) < 1e-9
    assert max(abs(z[20]-S)) < 2e-10 and min(np.diff(S)) > -2e-13
    assert min(a-z[12]) > 0 and min(a) > 4.699 and max(H) < 0
    assert min(rho) >= -1e-17 and max(e) < .016 and min(margin) > 21.
    assert max(abs(phi)) < 4.e-9 and z[19, -1] < .01
    end = z[:12, -1]
    later = None
    if factor in (0., 1.):
        post = solve_ivp(lambda t, v: wall(v, mu[-1], 0.), (0., .05), end,
                         max_step=.0001 if fine else .00025, **options)
        assert post.success and max(post.y[1]) < 0 and max(abs(post.y[2])) < 7e-9
        later = list(post.y[:, -1])
    return dict(factor=factor, end=list(end), mu=mu[-1], S=S[-1], margin=margin[-1],
                elapsed=z[19, -1], incident=z[21, -1], constraint=err,
                min_margin=min(margin), min_gap=min(a-z[12]), peak_abs_phi=max(abs(phi)),
                scalar_fraction=(s.potential(end[2])[0]+end[3]**2/2)/e[-1],
                outside_fraction=(e[-1]-rho[-1])/e[-1], later=later)


def compare(a, b):
    assert len(a) == len(b) == 17
    for row, ref in zip(a, b):
        assert row.keys() == ref.keys() and row['factor'] == ref['factor']
        for key in row:
            if row[key] is None:
                assert ref[key] is None
            elif key in ('min_margin', 'min_gap', 'peak_abs_phi'):
                np.testing.assert_allclose(row[key], ref[key], rtol=.002)
            elif key in ('scalar_fraction', 'outside_fraction'):
                np.testing.assert_allclose(row[key], ref[key], rtol=3e-6, atol=1e-18)
            else:
                np.testing.assert_allclose(row[key], ref[key], rtol=3e-9, atol=3e-13)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    coarse, fine = [[simulate(i/4, flag) for i in range(-6, 11)] for flag in (False, True)]
    compare(coarse, fine)
    if len(sys.argv) == 3 and sys.argv[1] == '--output':
        Path(sys.argv[2]).write_text(json.dumps(dict(runs=fine), indent=2, allow_nan=False)+'\n')
    elif len(sys.argv) == 1:
        compare(fine, json.loads((HERE/'DRIVE.json').read_text())['runs'])
    else:
        raise SystemExit("usage: drive.py [--output PATH]")
    for key in ('S','margin','peak_abs_phi','scalar_fraction','outside_fraction','elapsed',
                'incident','min_gap','constraint'):
        values = [v[key] for v in fine]
        print(key, min(values), max(values))
