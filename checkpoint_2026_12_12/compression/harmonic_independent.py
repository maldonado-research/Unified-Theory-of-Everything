"""Independent scalar harmonic check on the moving heat-line background.

The donor, comoving energies and heat endpoint come from the independent
material solver. Complex-step directional derivatives act on the local
nonlinear equations. The divergence of momentum (W) is evolved directly.
All modes start at unit expansion perturbation with zero material and
scalar perturbations. We stop one initial diffusion time later.
"""

import json
from math import e
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "material"))
import kinetic_independent as k

ELLS = (1024, 8192, 65536, 524288)
TIMES = (1, 5, 25)
FIELDS = ("K", "C", "nu", "a", "b", "T", "L", "G", "modulus")
EPS = 1e-25


def background(z):
    a, H, phi, u, wave, heat, B, D, A, eta, M = z
    assert phi > k.WIDTH+k.SHOULDER and eta < 5.
    return np.array([phi, u, (wave+heat)/a**4, D, M, 3*H])


def local(z, adjusted, variation=None):
    """Five material rates, pressure, force, inertia and coupling C.

    H in the scalar equation is the prescribed metric rate. Only material
    expansion responds to the last component of the derivative direction.
    """
    y = background(z)
    A, B = z[8], z[6]
    phi0 = y[0]
    if variation is not None:
        y = y+1j*EPS*variation
        # First-order primitive increment B' = b at the base point.
        B = B+1j*EPS*variation[0]*k.coupling(phi0)
    phi, u, r, D, M, theta = y
    assert phi0 != .08 and phi0 != .16
    if not adjusted or phi0 < .08:
        g, gp = 0., 0.
    elif phi0 < .16:
        x = (phi-.08)/.08
        g, gp = k.B_STAR*x*x*(3-2*x), 6*k.B_STAR*x*(1-x)/.08
    else:
        g, gp = k.B_STAR, 0.
    b, Y = k.coupling(phi), D-B
    C = B-g+Y/2
    Z = b*u+theta*C
    F = b*(-b*u-theta*(D-g))+theta*gp*(A+Y)-u-theta*M/2
    p = r/3-C*Z+Y*b*u/2-gp*u*(A+Y)+M*u/2
    K = r+p
    # Local energy balance is equivalent to the two separate bath rates.
    dr = -theta*K-u*F
    rates = [u, F-k.M2*(phi-k.STAR)-3*z[1]*u, dr, -theta*(D-g), u-theta*M/2]
    return np.array([*rates, p, F, K, C])


def derivative(z, adjusted, direction):
    return local(z, adjusted, direction).imag/EPS


def diagnostics(z, mu, adjusted):
    """Compute the first correction to exp(-1) as the step tends to zero."""
    a, H = z[:2]
    initial = local(z, adjusted)
    F, K, C = initial[6:]
    assert K > 0. and C != 0.
    rates = k.wall(z, mu, 0., adjusted, True)
    direct = np.r_[rates[2:4], (rates[4]+rates[5])/a**4-4*H*background(z)[2],
                   rates[7], rates[10]]
    np.testing.assert_allclose(initial[:5], direct, atol=1e-15, rtol=1e-10)
    assert abs(K-k.early(z, False, adjusted)[1]) < 1e-14
    f_theta = derivative(z, adjusted, np.r_[np.zeros(5), 1.])
    assert abs(f_theta[5]+C*C) < 1e-16 and f_theta[0] == 0.
    dp = derivative(z, adjusted, np.r_[f_theta[:5], 0.])[5]-F*f_theta[0]
    dK, dC = derivative(z, adjusted, np.r_[direct, 3*rates[1]])[7:]
    coefficient = -4*H-dK/(2*K)-dC/C+(e-2)*dp/(C*C)
    T = derivative(z, adjusted, np.eye(6)[1])[5]
    L = f_theta[6]
    modulus = -derivative(z, adjusted, np.r_[0., 0., f_theta[2:5], 0.])[5]
    assert abs(dp - (T*L-modulus)) < 1e-15
    values = [K, C, C*C/K, a, k.coupling(z[2]), T, L, (T-L)/2, modulus]
    return values, coefficient


def mode(z0, mu, adjusted, ell, K0, C0):
    """Time-dependent geometry and material variables, scaled to s in [0,1]."""
    k20 = ell*(ell+2)/z0[0]**2
    T = K0/(C0*C0*k20)
    # The field perturbation starts at order T^2. Its derivative, and the
    # other four material perturbations, start at order T. Use W/K0 last.
    scales = np.array([T*T, T, T, T, T])

    def scaled_rhs(s, state):
        z = state[:11]
        F, K, C = local(z, adjusted)[6:]
        assert K > 0. and abs(C) > 0.
        a, H = z[:2]
        W = K0*state[-1]
        dz = state[11:16]*scales
        shifted = derivative(z, adjusted, np.r_[dz, W/K])
        k2 = ell*(ell+2)/a**2
        shifted[1] -= k2*dz[0]
        dW = -5*H*W+k2*(shifted[5]-F*dz[0])
        return np.r_[T*k.wall(z, mu, 0., adjusted, True), T*shifted[:5]/scales, T*dW/K0]

    init = np.r_[z0, np.zeros(5), 1.]
    sol = solve_ivp(scaled_rhs, (0., 1.), init, method="DOP853",
                    max_step=.1, atol=1e-16, rtol=3e-13)
    assert sol.success
    end = sol.y[:, -1]
    K_end = local(end[:11], adjusted)[7]
    return T, K0*end[-1]/K_end


def calculate():
    cases = {}
    for name, angle in k.CASES:
        launch = k.illuminate(angle, "DOP853", True)
        mu = launch.y[-1, -1]
        for adjusted in (False, True):
            wall = solve_ivp(lambda t, z: k.wall(z, mu, 0., adjusted, True),
                             (0., max(TIMES)), launch.y[:11, -1], method="DOP853",
                             max_step=.02, rtol=5e-13, atol=1e-16, dense_output=True)
            assert wall.success
            k.check_constraint(wall.y, mu)
            for t in TIMES:
                z0 = wall.sol(t)
                values, coeff = diagnostics(z0, mu, adjusted)
                K, C = values[:2]
                runs = np.array([mode(z0, mu, adjusted, ell, K, C) for ell in ELLS])
                estimate = (e*runs[:, 1]-1)/runs[:, 0]
                # See CORRECTION.md for the analytic coefficient.
                error = abs(estimate-coeff)
                assert np.all(error[1:] < error[:-1])
                assert error[-1] < 3e-6*abs(coeff)
                print(name, "adjusted" if adjusted else "base", t,
                      f"first correction {coeff:.9g}   highest mode {estimate[-1]:.9g}")
                cases[name, adjusted, t] = (values, runs)
    return cases


def compare(cases, archive):
    rows = archive["samples"]
    assert len(rows) == len(cases) == 12
    seen = set()
    max_abs = np.zeros(len(FIELDS)+2)
    for row in rows:
        key = (row["pulse"], row["adjusted"], row["time"])
        assert key in cases and key not in seen
        seen.add(key)
        values, runs = cases[key]
        inputs = np.array([row[k] for k in FIELDS])
        assert tuple(x["ell"] for x in row["modes"]) == ELLS
        modes = np.array([(x["dt"], x["theta"]) for x in row["modes"]])
        np.testing.assert_allclose(values, inputs, rtol=3e-8, atol=1e-14)
        np.testing.assert_allclose(runs[:, 0], modes[:, 0], rtol=3e-8, atol=0.)
        np.testing.assert_allclose(runs[:, 1], modes[:, 1], rtol=3e-8, atol=1e-9)
        max_abs = np.maximum(max_abs, np.r_[abs(inputs-values), abs(modes-runs).max(axis=0)])
    print("Maximum absolute differences")
    for field, err in zip((*FIELDS, "dt", "theta"), max_abs):
        print(field, f"{err:.6g}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    compare(calculate(), json.loads(HERE.joinpath("MODES.json").read_text()))
    print("PASS  12 moving backgrounds and 48 scalar harmonics")
