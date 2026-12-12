"""Can the finite-response state preserve both old outputs at fixed energy?

Reconstruct two background pulses by separate solvers. The old force is the
whole scalar source including the dissipative -u. At zero use the right
limit after illumination. See TRANSFER.md for the normalization.
"""
from math import sqrt
import numpy as np
import finite as primary
import finite_independent as separate


def direct(z, mu):
    """Wall trajectory with physical energy. Infer outputs from the old law."""
    m = primary.m
    a, H, phi, u, r = z[:5]
    assert 0 < phi < .08 and r > 0
    V, slope = m.source.potential(phi)
    pressure_delta = m.parts(z, 0., True, False)[3]
    F = m.rhs(z, mu, 0., True, False)[3] + slope + 3*H*u
    state = np.r_[z[:8], z[11], np.zeros(3)]
    _, ell, fq, *_ = primary.coefficients(state, False, 1/32, .001)
    U = np.stack([ell, fq])
    target = -np.array([pressure_delta, F])
    x, _, rank, _ = np.linalg.lstsq(U, target, rcond=None)
    assert rank == 2
    np.testing.assert_allclose(U@x, target, atol=1e-14, rtol=1e-11)
    e = V + u*u/2 + r
    # N >= delta even if all the memory variables are reset.
    b = m.source.coupling(phi)
    fmax = sqrt(r)/(32*.001)
    free_force = F**2/(2*r*(1+b*b)*fmax**2)
    return np.array([pressure_delta/r, F**2/(2*r*(fq@fq)), x@x/(2*r),
                     3*(1+e)*(abs(pressure_delta)-sqrt(2)*r/32),
                     pressure_delta**2/(2*r*(ell@ell)), free_force])


def inverse(wall, mu, t):
    """Comoving energies. Recover stress from acceleration and use a Gram solve."""
    k = separate.k
    z = wall(t)
    a, H, phi, u = z[:4]
    V, _ = k.potential(phi)
    r, _, _, b, _, h, q, f = separate.local(separate.handoff(wall, t), False)
    e = V + u*u/2 + r
    dH = k.wall(z, mu, 0., False, True)[1]
    P = (1/a**2-2*mu/a**4-dH)/(3*(1+e))-u*u-4*r/3
    # Below the adjustment the scalar source is independent of g and g'.
    F = -(1+b*b)*u-3*H*(b*z[7]+z[10]/2)
    U = f*np.stack([h, q])
    G = U@U.T
    target = np.array([-P, -F])
    multiplier = np.linalg.solve(G, target)
    # Independently evaluate the acceleration at the nearer pressure bound.
    sign = np.sign(P)
    cap = 1/a**2-2*mu/a**4-3*(1+e)*(u*u+4*r/3+sign*sqrt(2)*r/32)
    return np.array([P/r, F**2/(2*r*G[1, 1]), target@multiplier/(2*r),
                     sign*(cap-dH), P**2/(2*r*G[0, 0]),
                     .032**2*(F/r)**2/(2*(q@q))])


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    m = primary.m
    print("factor t delta_p/r force_cost joint_cost excess_Hdot pressure_cost reset_force_bound max_relative_diff")
    cases = separate.k.CASES
    count, blocked, pressure_only = 0, 0, 0
    for j in range(-6, 11):
        factor = j/4
        angle = cases[0][1] + factor*(cases[1][1]-cases[0][1])
        _, pulse, climb, mu, opts, _ = m.launch(factor, True, True)
        if j in (0, 4):
            post = m.after(climb, mu, opts, True, False, True)
            wall, mass = separate.prepared(angle, "Radau")
            assert post.t[0] < 1 and post.t[-1] > 2.5
            times = (0., 1., 2., 2.5)
        else:
            launch = separate.k.illuminate(angle, "Radau", True)
            mass = launch.y[-1, -1]
            def wall(t):
                assert t == 0.
                return launch.y[:11, -1]
            times = (0.,)
        for t in times:
            z = post.sol(t) if t else pulse.y[:12, -1]
            y = direct(z, mu)
            ref = inverse(wall, mass, t)
            assert np.all(y != 0)
            err = np.max(abs((y-ref)/y))
            print(factor, t, *(f"{v:.10g}" for v in y), f"{err:.3g}")
            assert err < 1e-7
            assert y[1] > 40 and y[2] >= max(y[1], y[4])
            assert y[1] >= y[5]
            # Joint output bound allowing memory resets, Eq. (1).
            reset_cost = 512*y[0]**2 + y[5]
            assert 9 < reset_cost <= y[2]*(1+1e-12)
            assert (y[3] > 0) == (abs(y[0]) > sqrt(2)/32)
            if t > 0:
                assert y[0] > .22 and y[3] > .00019
                assert 75 < y[2] < 89
            else:
                assert 8.9 < y[5] < 97
                assert 246 < y[1] < 2505 and 248 < y[2] < 2532
                blocked += int(y[3] > 0)
                pressure_only += int(y[4] > 1)
            count += 1
    print("samples, immediate pressure exclusions (universal, fixed)", count, blocked, pressure_only)
    assert count == 23 and blocked == 6 and pressure_only == 8


if __name__ == "__main__":
    main()
