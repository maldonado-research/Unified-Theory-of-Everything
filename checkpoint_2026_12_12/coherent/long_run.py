"""Staged release through t=18,000 in log radius. See LONG.md."""
from math import exp, pi, sin, sqrt

import numpy as np
from scipy.integrate import solve_ivp

from receiver_independent import k, launch


def run(row, fine):
    a0, mu = row['a'], row['mu']
    omega = 5000.
    assert row['eta'] >= .9936
    state = [0., row['H'], 0., 0., row['X']/a0**2, row['S']/a0**4]
    error = 0.

    def integrate(rhs, start, end, z, step, events=None, stiff=False):
        sol = solve_ivp(rhs, (start, end), z, method='Radau' if stiff else 'DOP853',
                        events=events, max_step=step if fine else 2*step,
                        rtol=1e-11 if fine else 3e-10,
                        atol=1e-16 if fine else 3e-15)
        assert sol.success
        return sol

    def check(N, H, phi, u, B):
        nonlocal error
        y = np.exp(-2*N)/a0**2
        e = np.array([k.potential(p)[0] for p in phi])+.5*u*u+B
        residual = abs(H*H+y-mu*y*y-e*(2+e))
        assert min(B) > 0 and max(residual) < 1e-10
        error = max(error, max(residual))

    # Extend each smooth segment only for internal trial points. Steps
    # finish at the drive cutoff and the two joins of the potential.
    def initial_stage(mode, t0, end, z, step, event=None):
        def rhs(t, state):
            N, H, phi, u, x, r = state
            y = exp(-2*N)/a0**2
            if mode == 'shoulder':
                b = (phi-k.WIDTH)/k.SHOULDER
                dist = sqrt(2*k.HEIGHT/k.M2)-k.SHOULDER*b**3*(1-b/2)
                V = k.M2*dist**2/2
                slope = -k.M2*dist*b*b*(3-2*b)
                gamma = 1+7*b
            else:
                b = phi/k.WIDTH
                V = k.HEIGHT*b*b*(3-2*b)
                slope = 6*k.HEIGHT*b*(1-b)/k.WIDTH
                gamma = 1.
            w = omega*sin(omega*t)**2 if mode == 'rotation' else 0.
            e = V+(x*x+u*u)/2+r
            return (H, y-2*mu*y*y-(1+e)*(3*u*u+2*x*x+4*r),
                    u, w*x-slope-(3*H+gamma)*u, -w*u-2*H*x, gamma*u*u-4*H*r)

        sol = integrate(rhs, t0, end, z, step, event)
        N, H, phi, u, x, r = sol.y
        check(N, H, phi, u, r+x*x/2)
        assert max(H) < 0 and min(r) > 0 and min(u) >= -1e-14
        if event is not None:
            assert sol.status == 1
        return sol.t[-1], sol.y[:, -1]

    def crest(t, z):
        return z[2]-k.WIDTH

    def shoulder(t, z):
        return z[2]-k.WIDTH-k.SHOULDER

    def zero(t, z):
        return z[1]

    crest.terminal = shoulder.terminal = True
    t, z = initial_stage('rotation', 0., pi/omega, state, .02/omega)
    assert z[2] < k.WIDTH
    t, z = initial_stage('climb', t, .025, z, .00006, crest)
    t, z = initial_stage('shoulder', t, .029, z, .00001, shoulder)
    N, H, phi, u, x, r = z
    # After rotation both x²/2 and radiation redshift as a^-4.
    state = [N, H, phi, u, r+x*x/2]

    def rhs(t, z):
        N, H, p, u, B = z
        y = exp(-2*N)/a0**2
        V, slope = k.potential(p)
        e = V+u*u/2+B
        return (H, y-2*mu*y*y-(1+e)*(3*u*u+4*B),
                u, -slope-(3*H+8)*u, 8*u*u-4*H*B)

    early = integrate(rhs, t, 20., state, .08, zero, stiff=True)
    check(*early.y)
    assert early.t_events[0].size == 1
    turn, low = early.t_events[0][0], early.y_events[0][0]
    amin = a0*exp(low[0])
    acc = rhs(turn, low)[1]
    assert turn < 4.449 and amin > 4.56 and acc > .0019
    last = integrate(rhs, 20., 18000., early.y[:, -1], 40., zero, stiff=True)
    check(*last.y)
    assert last.t[-1] == 18000. and last.t_events[0].size == 0 and min(last.y[1]) > 0
    assert min(early.y[3]) > 0 and min(last.y[3]) > 0 and max(last.y[2]) < k.STAR
    N, H, p, u, B = last.y[:, -1]
    # This comparison assumes H>0 only after t=20. The first solution
    # evolves H without selecting a branch, even at the turn.
    if fine:
        def positive(z):
            N, p, u, B = z
            y = exp(-2*N)/a0**2
            e = k.potential(p)[0]+u*u/2+B
            return sqrt(e*(2+e)+mu*y*y-y)

        def reduced(t, z):
            N, p, u, B = z
            h = positive(z)
            return h, u, -k.potential(p)[1]-(3*h+8)*u, 8*u*u-4*h*B

        comparison = integrate(reduced, 20., 18000., early.y[[0, 2, 3, 4], -1],
                               40., stiff=True)
        final = comparison.y[:, -1]
        np.testing.assert_allclose(final, [N, p, u, B], rtol=2e-7)
        np.testing.assert_allclose(positive(final), H, rtol=2e-7)
        assert abs(final[0]-N) < 1e-6
        print('constraint branch differences N H', abs(final[0]-N), abs(positive(final)-H))
    # Positive acceleration is a check on the accepted mesh only.
    for part in (early, last):
        times = part.t >= turn
        acceleration = [rhs(time, z)[1]+z[1]**2
                        for time, z in zip(part.t[times], part.y[:, times].T)]
        assert min(acceleration) > 0
    assert N-low[0] > 348
    return np.array([turn, amin, acc, N-low[0], H, p, u, B]), error


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    for f in (0., 1., 2.5):
        row = launch(f, [200])[200]
        rough, err1 = run(row, False)
        fine, err2 = run(row, True)
        print(f, row['eta'], 'turn amin acceleration e_folds H phi u B', fine)
        print('absolute differences', abs(fine-rough), 'constraint errors', err1, err2)
        np.testing.assert_allclose(rough, fine, rtol=1e-6)
        assert abs(rough[3]-fine[3]) < 1e-5
        assert err1 < 1e-11 and err2 < 1e-12
    print('PASS  staged release through t=18000 from cutoff for three F=200 launches')
