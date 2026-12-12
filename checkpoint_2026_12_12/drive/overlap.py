"""Separate the coupling time, magnitude overlap and sign cancellation.

All kernels are evaluated on the realized driven history. The sign of the
incident wave follows from a separate interval calculation.
"""
from math import exp, expm1, sqrt
from pathlib import Path
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp
import drive as d
from launch_sign import certify

HERE = Path(__file__).resolve().parent


def signal(z):
    return -d.s.G1*z[16] - d.s.G2*z[17]


def moments(t, state):
    z = state[:22]
    a, H, phi, u = z[:4]
    b, C, _, f, _, _ = d.response(z)
    ds = d.s.geometry(z)[-1]
    j = ds*sqrt(d.s.E0/a**3)*signal(z)
    rate = a*a*f*exp(state[22])/ds
    return [*d.rhs(t, z), f*f/ds, a**4*j*j/ds, rate*j, rate*(3*H*C+b*u)]


def sample(row, steps):
    factor = row['factor']
    angle = d.s.ANGLE0 + factor*(d.s.ANGLE1-d.s.ANGLE0)
    z0 = [*d.initial(angle), 0., 0., 0., 0.]

    run = solve_ivp(moments, (0., d.STOP), z0, method='DOP853',
                    rtol=4e-13, atol=1e-17, max_step=d.STOP/steps)
    assert run.success
    y = run.y[:, -1]
    np.testing.assert_allclose(y[:12], row['end'], rtol=2e-8, atol=2e-14)
    tau, energy, signed, residual = y[22:]
    assert tau > 0 and energy > 0 and signed > 0
    assert np.all(signal(run.y)[1:] > 0)
    time_bound = -expm1(-2*tau)
    Xj, Xother = -2*exp(-tau)*signed, exp(-tau)*residual
    X = y[0]**2*y[9]
    np.testing.assert_allclose(X, Xj+Xother, rtol=1e-10, atol=1e-16)
    overlap = 2*exp(-2*tau)*signed**2/(energy*time_bound)
    direct = Xj**2/(2*energy)
    assert 1.65e-6 < time_bound < 1.78e-6 and .308 < overlap < .404
    assert 5.44e-7 < direct < 6.69e-7 and 0 < Xother/Xj < 8.e-6
    np.testing.assert_allclose(time_bound*overlap, direct, rtol=1e-13)
    return dict(factor=factor, tau=tau, energy=energy, Xj=Xj, Xother=Xother,
                time_bound=time_bound, overlap=overlap, direct_fraction=direct,
                full_fraction=X**2/(2*energy))


def compare(a, b):
    assert len(a) == len(b) == 17
    for r, ref in zip(a, b):
        assert r.keys() == ref.keys()
        assert r['factor'] == ref['factor']
        for k in r:
            np.testing.assert_allclose(r[k], ref[k], rtol=1e-6, atol=1e-17)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    print("donor interval lower estimates", certify())
    rows = json.loads((HERE/'DRIVE.json').read_text())['runs']
    assert [r['factor'] for r in rows] == [k/4 for k in range(-6, 11)]
    coarse, fine = [[sample(r, n) for r in rows] for n in (256, 512)]
    compare(coarse, fine)
    if len(sys.argv) == 3 and sys.argv[1] == '--output':
        Path(sys.argv[2]).write_text(json.dumps(dict(runs=fine), indent=2, allow_nan=False)+'\n')
    elif len(sys.argv) == 1:
        compare(fine, json.loads((HERE/'OVERLAP.json').read_text())['runs'])
    else:
        raise SystemExit("usage: overlap.py [--output PATH]")
    for k in fine[0]:
        values = [r[k] for r in fine]
        print(k, min(values), max(values))
