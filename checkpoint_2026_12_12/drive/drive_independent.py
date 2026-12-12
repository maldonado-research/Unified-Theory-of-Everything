"""Comoving check of a shell driven from first light, base interaction.

The evolving wall variables are a,H,phi,u,S=a^4 rho,B,D,A,M,
X=a^2 x and an auxiliary integral of d(a^4 r)/dt. Donor velocity and
a mass integral use the conventions in material/kinetic_independent.py.
"""
from math import cos, pi, sin, sqrt
from pathlib import Path
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'material'))
import kinetic_independent as k


def start(factor):
    dt = quad(lambda r: 1/(1+r*r-k.MU0/r**2), k.R0, k.A0)[0]
    light = brentq(lambda t: quad(lambda z: sqrt(k.MU0-z*z)/(k.MU0-z*z-z),
                                  0, t)[0]-dt, 0, .1, xtol=1e-16)
    a = sqrt(k.MU0-light*light)
    beta = k.MU0/(4*k.E0)+k.E0/k.R0**2
    v = sqrt(beta*beta-1-k.R0**2)
    angle = k.CASES[0][1] + factor*(k.CASES[1][1]-k.CASES[0][1])
    return np.r_[a, -light/a**2, np.zeros(11),
                 k.R0, v, cos(angle), sin(angle), 0., 0., k.MU0]


def wall(z, mu, signal=0., bs=1.):
    a, H, phi, u, S, B, D, A, M, X, Y, Z = z[:12]
    # Solver steps and Jacobian trial values can lie outside the energy cone
    # near first light. Check physical states separately.
    r = max(0., S+(X*X+Y*Y+Z*Z)/2)/a**4
    V, slope = k.potential(phi)
    e = V+u*u/2+r
    ds = bs/(a*(1+e+H))
    j = ds*sqrt(k.E0/a**3)*signal
    b = k.coupling(phi)
    C, G = (B+D)/2, (b*(D-B)+M)/2
    norm2 = 1e-6+C*C+G*G+(1+b*b)*D*D/4+M*M/16
    f = sqrt(r/norm2)/32
    P = -f*(C*X+G*Y)/a**2
    F = -f*(b*X+Z)/a**2
    theta = 3*H
    return ds, np.array([a*H, 1/a**2-2*mu/a**4-3*(1+e)*(u*u+4*r/3+P)-j*j,
                         u, F-theta*u-slope,
                         (a*a*j+f*X)**2+(f*Y)**2,
                         b*u, j-theta*D, j, u-theta*M/2,
                         a*a*f*(theta*C+b*u-2*j)-f*f*X,
                         a*a*f*theta*G-f*f*(Y+Z),
                         a*a*f*u+f*f*Y,
                         a**4*(j*j-theta*P-F*u)])


def launch_rhs(s, z):
    R, v, x, y, p, q, mu = z[13:]
    beta = sqrt(1+R*R+v*v)
    mass = k.E0*(1+x*x+y*y+p*p+q*q)/2
    signal = -k.G1*p-k.G2*q
    bs = beta+v-2*mass/R**2
    ds, wrhs = wall(z, mu, signal, bs)
    assert ds > 0.
    dv = -R-2*beta*mass/R**3-beta*k.E0*signal**2/(2*mass)
    return np.array([*(wrhs/ds), v, dv, k.OMEGA*p, 4*k.OMEGA*q,
                     -k.OMEGA*x+k.G1*signal/2, -4*k.OMEGA*y+k.G2*signal/2,
                     -2*k.E0*signal**2*bs])


def check(z, mu):
    a, H, phi, u, S = z[:5]
    E = S+np.sum(z[9:12]**2, axis=0)/2
    assert min(S) >= 0. and min(np.diff(S)) >= -1.e-13
    assert max(abs(E-z[12])) < 1.e-10
    e = np.array([k.potential(t)[0] for t in phi])+u*u/2+E/a**4
    assert max(abs(H**2+1/a**2-mu/a**4-e*(2+e))) < 5e-10
    assert max(abs(phi)) < 7e-9 and max(H) < 0.
    assert np.all(np.diff(a) <= 0)
    r = E/a**4
    B, D, M, X, Y = z[5], z[6], z[8], z[9], z[10]
    b = k.coupling(phi)
    C, G = (B+D)/2, (b*(D-B)+M)/2
    norm2 = 1e-6+C*C+G*G+(1+b*b)*D*D/4+M*M/16
    P = -np.sqrt(r/norm2)*(C*X+G*Y)/(32*a**2)
    assert np.all(abs(P) <= sqrt(2)*r/32)
    # S is monotone. The contraction margin uses the *instantaneous*
    # mass here. Its future monotonicity is used only after switch-off.
    margin = 2*mu+(4-3*sqrt(2)/32)*S-a*a
    assert min(margin) > 21.
    assert np.all(a*a-2*mu-3*(1+e)*a**4*(u*u+4*r/3+P) <= -margin+1e-11)


def pulse(factor):
    duration = 4*pi/k.OMEGA
    sol = solve_ivp(launch_rhs, (0., duration), start(factor), method="Radau",
                    rtol=8e-10, atol=2.e-16, max_step=duration/300)
    assert sol.success
    R, v, x, y, p, q, mu = sol.y[13:]
    mass = k.E0*(1+x*x+y*y+p*p+q*q)/2
    assert np.max(np.abs(mu-4*mass*(np.sqrt(1+R*R+v*v)-mass/R**2))) < 1e-8
    check(sol.y, mu)
    return sol


def post(launch):
    mu = launch.y[-1, -1]

    def turn(t, z):
        return z[3]

    turn.direction = -1
    sol = solve_ivp(lambda t, z: wall(z, mu)[1], (0., .05),
                    launch.y[:13, -1], method="Radau",
                    rtol=5e-11, atol=2e-16, max_step=.0005, events=turn)
    assert sol.success and len(sol.t_events[0]) == 2
    assert .005 < sol.t_events[0][0] < .006
    assert max(sol.y_events[0][:, 2]) < 7e-9
    check(sol.y, mu)
    return sol


def physical(z):
    a, H, phi, u, S, B, D, A, M = z[:9]
    X = z[9:12]
    return np.array([a, H, phi, u, (S+X@X/2)/a**4, B, D, A, M, *(X/a**2)])


def first_light(factor):
    """Compare six leading terms from VACUUM.md using a separate short solve."""
    z0 = start(factor)
    a, H = z0[:2]
    R, v, c, s = z0[13:17]
    sigma0 = (sqrt(1+R*R+v*v)+v-2*k.E0/R**2)/(a*(1+H))
    J = sigma0**2*sqrt(k.E0/a**3)*k.OMEGA*(k.G1*c+4*k.G2*s)
    kap = abs(J)/sqrt(3)/.032
    b0 = k.coupling(0)

    def rhs(s, z):
        # Last component is elapsed wall time from arrival.
        a, H, phi, u = z[:4]
        r = (z[4]+.5*z[9:12]@z[9:12])/a**4
        R, v, x, y, p, q = z[13:19]
        mass = k.E0*(1+x*x+y*y+p*p+q*q)/2
        bs = sqrt(1+R*R+v*v)+v-2*mass/R**2
        dt = a*(1+k.potential(phi)[0]+r+u*u/2+H)/bs
        return np.r_[launch_rhs(s, z[:-1]), dt]

    sol = solve_ivp(rhs, (0., 1e-7), np.r_[z0, 0.], method="DOP853",
                    rtol=1e-11, atol=1e-48, max_step=1e-9, dense_output=True)
    assert sol.success
    errors = []
    for s in (1e-7, 1e-8, 1e-9):
        z = sol.sol(s)
        a, H, phi, u, S, B, D, A, M, X, Y, Z = z[:12]
        t = z[-1]
        r = (S+.5*z[9:12]@z[9:12])/a**4
        b = k.coupling(phi)
        C, G = (B+D)/2, (b*(D-B)+M)/2
        f = sqrt(r/(1e-6+C*C+G*G+D*D*(1+b*b)/4+M*M/16))/32
        F = -f*(b*X+Z)/a**2
        P = -f*(C*X+G*Y)/a**2
        actual = np.array([r, X/a**2, F, P, u, phi])
        leading = np.array([J**2*t**3/3, -4*kap*J/7*t**3.5, 4*b0*kap**2*J/7*t**5,
                            kap**2*J**2/7*t**7, 2*b0*kap**2*J/21*t**6,
                            2*b0*kap**2*J/147*t**7])
        errors.append(abs(actual/leading-1))
    errors = np.array(errors)
    assert np.max(errors[-1]) < 1.3e-5
    assert np.all(errors[1:] < .11*errors[:-1])
    print(factor, "max relative errors for leading terms", errors.max(axis=1))


def calculate():
    comparisons = []
    for n in range(-6, 11):
        sol = pulse(n/4)
        z = sol.y[:, -1]
        a, H, S, mu = z[0], z[1], z[4], z[-1]
        margin = 2*mu+(4-3*sqrt(2)/32)*S-a*a
        assert -.014 < H < -.013
        assert 21.25 < margin < 21.26
        later = None
        if n in (0, 4):
            first_light(n/4)
            arc = post(sol)
            later = physical(arc.y[:, -1])
            print(n/4, "post-pulse maxima at", arc.t_events[0])
        comparisons.append(dict(factor=n/4, end=physical(z), S=S, mu=mu,
                                margin=margin, later=later))
    return comparisons


def compare(rows, reference):
    assert len(rows) == len(reference) == 17
    state_diff = np.zeros(12)
    other_diff = np.zeros(3)
    for row, ref in zip(rows, reference):
        assert row["factor"] == ref["factor"]
        for key in ("end", "later"):
            actual, target = row[key], ref[key]
            if actual is None:
                assert target is None
                continue
            assert len(target) == 12
            np.testing.assert_allclose(actual, target, rtol=2e-9, atol=1e-17)
            state_diff = np.maximum(state_diff, abs(actual-target))
        for i, key in enumerate(("mu", "S", "margin")):
            err = abs(row[key]-ref[key])
            assert err < 1e-9
            other_diff[i] = max(other_diff[i], err)
    print("Maximum differences for a H phi u r B D A M x1 x2 x3", state_diff)
    print("Maximum differences for mu S margin", other_diff)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    compare(calculate(), json.loads((HERE/"DRIVE.json").read_text())["runs"])
    print("PASS  17 comoving Radau launches and two short continuations")
