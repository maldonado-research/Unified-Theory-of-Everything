"""Readout comparison in RELATED.md. Use the pure-radiation center clock.

Perturbed profiles in this auxiliary test are imposed on that same
clock and weight. They are not new solutions of the gravity equations.
"""
from math import cos, pi, sin, sqrt
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'wave_capture'))
import simulate as s

FREQUENCY = s.OMEGA * np.diag([1., 4.])
G = np.array([s.G1, s.G2])
A = np.block([[np.zeros((2, 2)), FREQUENCY],
              [-FREQUENCY, -np.outer(G, G)/2]])
B = np.eye(4)[:, :2]
STOP = 4*pi/s.OMEGA


def direction(factor):
    angle = s.ANGLE0 + factor*(s.ANGLE1-s.ANGLE0)
    return np.array([cos(angle), sin(angle)])


CENTER = direction(0.)


def rates(t, z):
    # Radius, donor velocity, shell radius and expansion, radiation,
    # proper time, mass and a 4 by 2 real donor mode matrix.
    R, v, a, H, e = z[:5]
    Z = z[7:15].reshape(4, 2)
    modes = Z@CENTER
    q = -G@Z[2:]
    m = s.E0*(1+modes@modes)/2
    beta = sqrt(1+R*R+v*v)
    bs = beta+v-2*m/R**2
    mu = 4*m*(beta-m/R**2)
    sigma = bs/(a*(1+e+H))
    assert sigma > 0 and a > R
    power = (q@CENTER)**2
    j2 = sigma**2*s.E0*power/a**3
    return np.r_[v, -R-2*beta*m/R**3-beta*s.E0*power/(2*m),
                 a*H/sigma, (1/a**2-2*mu/a**4-4*(1+e)*e-j2)/sigma,
                 (j2-4*H*e)/sigma, 1/sigma, -2*s.E0*power*bs, (A@Z).ravel(),
                 (s.E0*a*sigma*np.outer(q, q)).ravel(), np.outer(q, q).ravel()]


def run(method, n):
    beta = s.MU0/(4*s.E0)+s.E0/s.R0**2
    v = sqrt(beta*beta-1-s.R0**2)
    z0 = np.r_[s.R0, v, *s.arrive(), 0., 0., s.MU0, B.ravel(), np.zeros(8)]
    launch = solve_ivp(rates, (0., STOP), z0, method=method, dense_output=True,
                       max_step=STOP/n, rtol=3e-11, atol=3e-14)
    assert launch.success
    a, H, e, _, mu = launch.y[2:7]
    assert max(abs(H*H+1/a**2-mu/a**4-e*(2+e))) < 2e-10

    def gram(t):
        return launch.sol(t)[15:19].reshape(2, 2)

    K = gram(STOP)
    assert np.linalg.eigvalsh(K)[0] > 0
    np.testing.assert_allclose(CENTER@K@CENTER, a[-1]**4*e[-1], rtol=2e-10)
    final_modes = expm(A*STOP)@B
    np.testing.assert_allclose(launch.y[19:23, -1].reshape(2, 2),
                               B.T@B-final_modes.T@final_modes, atol=1e-10, rtol=0)

    def normalized(c):
        return c/sqrt(c@K@c)

    low, high = normalized(direction(-1.5)), normalized(direction(2.5))
    center, offset = normalized(CENTER), normalized(direction(1.))
    arc = (1+low@K@high)/2
    k = normalized(low+high)
    assert 0 < low@K@high < 1 and .96896 < arc < .96898
    for endpoint in (low, high):
        assert abs((k@K@endpoint)**2-arc) < 1e-13
    col = k@K
    blind = normalized(np.array([-col[1], col[0]]))
    assert abs(k@K@blind) < 1e-13

    corr = center@K@offset
    rejection = 1-corr**2
    null = normalized(offset-center*corr)
    assert abs(null@K@center) < 1e-13
    assert abs((null@K@offset)**2-rejection) < 1e-13
    assert .00784 < rejection < .00785

    # Reverse the sign only on the interval between two energy quantiles.
    def quantile(p):
        if p <= 0 or p >= 1:
            return STOP*p
        return brentq(lambda t: center@gram(t)@center-p, 0., STOP, xtol=1e-17)

    def signed(p):
        return K-2*(gram(quantile(p+.5))-gram(quantile(p)))

    p = brentq(lambda x: null@signed(x)@center, 0., .5, xtol=1e-14)
    cuts = [quantile(x)/STOP for x in (p, p+.5)]
    assert 0 < cuts[0] < cuts[1] < 1
    assert np.linalg.norm(signed(p)@center) < 1e-11
    print(method, 'Gram', K, 'arc', arc, 'corr', corr, 'rejection', rejection,
          'switches as fractions of donor duration', cuts)
    return np.r_[K.ravel(), arc, corr, rejection, cuts]


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    first = run('DOP853', 512)
    second = run('Radau', 300)
    np.testing.assert_allclose(first, second, atol=1e-10, rtol=0)
