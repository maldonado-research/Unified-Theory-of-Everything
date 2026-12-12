"""Direct potential evolution on 16 donor directions, as a check on GAUGE.md."""
from math import cos, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'coherent'))
import receiver_independent as donor

DURATION = 4*pi/donor.k.OMEGA
CAPS = (200., 220.)
ROOT = sqrt(3)


def rhs(s, z):
    # s is donor time. The coefficient dt converts donor to wall time.
    out = donor.rhs(s, z, ()).tolist()
    a, dt = z[7], out[9]
    j = (-donor.k.G1*z[4]-donor.k.G2*z[5])*sqrt(donor.k.E0/a**3)/dt
    for i, cap in enumerate(CAPS):
        # A and p=dA/dtau are the potential and conformal velocity.
        A, p = z[11+3*i:13+3*i]
        x = ROOT*p/a**2
        f = j/(x**32+1.e-128+(j/cap)**32)**(1/32)
        W = 2*f*j-f*f*x-.01*x
        out.extend((dt*p/a, dt*(-4*A/a+a**2*W/ROOT),
                    dt*a**4*((j-f*x)**2+.01*x*x)))
    return out


def sample(steps, tol):
    z = np.r_[donor.start(0., ()), np.zeros(3*len(CAPS))]
    values = np.empty((16, len(CAPS), 2))
    peak = 0.
    for n in range(16):
        angle = n*pi/16
        z[2:4] = cos(angle), sin(angle)
        res = solve_ivp(rhs, (0., DURATION), z, rtol=tol, atol=1e-15,
                        max_step=DURATION/steps, method='DOP853')
        assert res.success
        E, a = res.y[10], res.y[7]
        for i, bound in enumerate((.99369, .99551)):
            A, p, S = res.y[11+3*i:14+3*i]
            peak = max(peak, np.max(abs(E-1.5*(p*p+4*A*A)-S)))
            eta = 1.5*p[-1]**2/E[-1]
            y = -2*ROOT*A[-1]/a[-1]**2
            assert bound < eta < 1 and .00030 < -y < .00062
            values[n,i] = eta, -y
    return values, peak


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    coarse, err_c = sample(200, 1e-9)
    fine, err_f = sample(420, 1e-11)
    assert err_c < 1e-8 and err_f < 1e-10
    np.testing.assert_allclose(coarse, fine, atol=1e-10, rtol=1e-8)
    np.testing.assert_allclose(fine[:,:,0].min(axis=0), [.996720756, .997910863],
                               rtol=1e-8, atol=1e-10)
    assert .000549 < fine[:,:,1].min() < fine[:,:,1].max() < .000576
    print('Gauge samples, minimum electric fractions at caps 200 and 220',
          fine[:,:,0].min(axis=0), 'peak fine balance error', err_f)
