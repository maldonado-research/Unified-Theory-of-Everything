"""Numerical controls for both all-angle rules in TWO.md.

Integrate both passive controllers, then release the geometry-aware
state along its measured direction with the staged scalar damping.
"""
from math import asinh, atan2, cos, log, pi, sin, sinh, sqrt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm

from check_readout import A, B, G, STOP, s
from check_gate import barrier_threshold
from receiver import release

end_modes = expm(STOP*A)@B
M = np.eye(2)-end_modes.T@end_modes


def simulate(angle, cap, steps, fine):
    c = np.array([cos(angle), sin(angle)])
    eta = 1/(1+(93.01/cap)**6)
    delta = .877*s.E0*4.166*(107.64/cap)**6
    beta = s.MU0/(4*s.E0)+s.E0/s.R0**2
    rapidity = asinh(sqrt(beta**2/(1+s.R0**2)-1))
    initial = np.r_[*s.arrive(), 0., s.R0, rapidity, B.ravel(),
                    np.linalg.cholesky((1/eta-1)*M).ravel(), np.zeros(3),
                    (sqrt(delta)*np.eye(2)).ravel(), np.zeros(3),
                    np.zeros(6)]

    def rhs(t, z):
        a, H, e, R, alpha = z[:5]
        Z = z[5:13].reshape(4, 2)
        modes = Z@c
        m = s.E0*(1+modes@modes)/2
        v = sqrt(1+R*R)*sinh(alpha+log(m/s.E0))
        beta = sqrt(1+R*R+v*v)
        mu = 4*m*(beta-m/R**2)
        sigma = (beta+v-2*m/R**2)/(a*(1+e+H))
        q = -G@Z[2:]
        h = sqrt(s.E0*a*sigma)*q
        Y = h@c
        j2 = sigma*Y**2/a**4
        out = np.empty_like(z)
        out[:5] = [a*H/sigma, (1/a**2-2*mu/a**4-4*(1+e)*e-j2)/sigma,
                   (j2-4*H*e)/sigma, v, -R*beta/(1+R*R)-2*m/R**3]
        out[5:13] = (A@Z).ravel()
        for i, template in ((13, q), (20, h)):
            V = z[i:i+4].reshape(2, 2)
            X = z[i+4:i+6]
            g = np.linalg.solve(V, template)/sqrt(2)
            assert sigma*(g@g) < cap**2
            out[i:i+4] = np.outer(template, g).ravel()/sqrt(2)
            out[i+4:i+6] = g*(2*Y-g@X)
            out[i+6] = (Y-g@X)**2
        out[27:31] = np.outer(h, h).ravel()
        out[31:] = q*Y
        return out

    sol = solve_ivp(rhs, [0., STOP], initial, method='DOP853',
                    max_step=STOP/steps, rtol=1e-11, atol=1e-15)
    assert sol.success
    z = sol.y[:, -1]
    N = z[27:31].reshape(2, 2)
    energy = c@N@c
    assert abs(energy-z[0]**4*z[2]) < 1e-10
    fractions = []
    for i, P, b in [(13, M/eta, z[31:]), (20, N+delta*np.eye(2), N@c)]:
        V = z[i:i+4].reshape(2, 2)
        X = z[i+4:i+6]
        bath = z[i+6]
        assert abs(X@X/2+bath-energy) < 1e-10 and bath > 0
        assert np.linalg.norm(V@V.T-P) < 1e-10
        assert np.linalg.norm(V@X/sqrt(2)-b) < 1e-10
        fractions.append(X@X/(2*energy))
    recovered = np.linalg.solve(V@V.T-delta*np.eye(2), V@X/sqrt(2))
    assert np.linalg.norm(recovered-c) < 1e-10
    assert fractions[0] > .98736*eta and fractions[1] > 1/(1+(107.64/cap)**6)
    # Release along the measured unit vector X/|X|, with the orthogonal
    # component initially zero. Its scalar amplitude is positive even
    # under reversal of the incident signal. Preserve the bath integral.
    a, H, e, R, alpha = z[:5]
    modes = z[5:13].reshape(4, 2)@c
    m = s.E0*(1+modes@modes)/2
    v = sqrt(1+R*R)*sinh(alpha+log(m/s.E0))
    mu = 4*m*(sqrt(1+R*R+v*v)-m/R**2)
    assert abs(H*H+1/a**2-e*(2+e)-mu/a**4) < 1e-10
    locked = z[26]/(a**4*e)
    assert 0 < locked < 1 and abs(1-locked-fractions[1]) < 1e-10
    row = dict(factor=(angle-s.ANGLE0)/(s.ANGLE1-s.ANGLE0), a=a, H=H, mu=mu,
               e=e, locked=locked, barrier=barrier_threshold(a, H, mu, e))
    trial = release(row, None, 'staged', fine, rotation=5000., wait=0.)
    assert trial['turn'] is not None and 0 < trial['turn'] < 5.1
    assert sqrt(2*mu) < trial['turn_radius'] < a
    return np.r_[fractions, z[17:19], z[24:26], trial['turn'], trial['turn_radius']]


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    for angle in (s.ANGLE0, s.ANGLE1, s.ANGLE0+pi/2, atan2(-s.G1,4*s.G2), s.ANGLE0+pi):
        first = simulate(angle, 300, 128, False)
        second = simulate(angle, 300, 400, True)
        np.testing.assert_allclose(first[:6], second[:6], atol=1e-9, rtol=0)
        np.testing.assert_allclose(first[6:], second[6:], atol=1e-6, rtol=0)
        print('angle', angle, 'fractions', second[:2], 'turn time and radius', second[6:])
        if angle == s.ANGLE0:
            center = second
    np.testing.assert_allclose(second[2:6], -center[2:6], atol=1e-9, rtol=0)
    np.testing.assert_allclose(second[6:], center[6:], atol=1e-7, rtol=0)
