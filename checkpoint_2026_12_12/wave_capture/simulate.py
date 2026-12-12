"""Closed-shell capture. Evolve the source modes, shell and internal radiation together."""
from math import asinh, cos, exp, log, pi, sin, sinh, sqrt
from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

E0, OMEGA = 0.9781151496823585, 1511.7043847258083
G1, G2 = 66.53692346204019, 116.64192840712242
ANGLE0, ANGLE1 = 0.01452122900046797, 0.09640482586421788
HEIGHT, WIDTH, SHOULDER, M2 = .01272, .0012, .00003, .0025
STAR = WIDTH + SHOULDER/2 + sqrt(2*HEIGHT/M2)
A0, R0, MU0 = 4.7, .999*4.7, 4.7**2


def coupling(phi):
    x = 1e6*phi
    return 95*(x*x+.01)**(-.1)/(1+(x/69)**2)


def primitive(phi):
    # Logarithmic coordinate resolves the core through the far tail.
    return quad(lambda t: coupling(1e-7*np.sinh(t))*1e-7*np.cosh(t),
                0., np.arcsinh(1e7*phi), epsabs=1e-16, epsrel=1e-13)[0]


B_STAR = primitive(STAR)
K = 9*B_STAR**2/16
H_STAR = 2*K/(1-K*K)


def potential(phi):
    if phi <= WIDTH:
        x = phi/WIDTH
        return HEIGHT*x*x*(3-2*x), 6*HEIGHT*x*(1-x)/WIDTH
    if phi < WIDTH+SHOULDER:
        x = (phi-WIDTH)/SHOULDER
        d = sqrt(2*HEIGHT/M2)-SHOULDER*x**3*(1-x/2)
        return M2*d*d/2, -M2*d*x*x*(3-2*x)
    return M2*(phi-STAR)**2/2, M2*(phi-STAR)


def adjustment(phi, changed):
    """A second metric coupling, inactive before phi=0.08."""
    if not changed or phi <= .08:
        return 0., 0.
    if phi >= .16:
        return B_STAR, 0.
    x = (phi-.08)/.08
    return B_STAR*x*x*(3-2*x), 6*B_STAR*x*(1-x)/.08


def arrive():
    delay = quad(lambda r: 1/(1+r*r-MU0/r**2), R0, A0)[0]
    def gap(tau):
        return quad(lambda t: sqrt(MU0-t*t)/(MU0-t*t-t), 0, tau)[0]-delay
    tau = brentq(gap, 0, .1, xtol=1e-16)
    return sqrt(MU0-tau*tau), -tau/(MU0-tau*tau)


def energy(z):
    return potential(z[2])[0]+.5*z[3]**2+z[4]


def wall(z, mu, j, changed=False, original=False):
    a, H, phi, u, r, B, D, A = z[:8]
    V, slope = potential(phi)
    g, gp = adjustment(phi, changed)
    b, theta = coupling(phi), 3*H
    C, Y = (B+D)/2-g, D-B
    if original:  # December 12 HDblast #227 control
        out, pressure, force = j-b*u, 0., b*(2*j-b*u)
    else:
        out = j-b*u-theta*C
        pressure = C*(j+out)+b*u*Y/2-gp*u*(A+Y)
        force = b*(2*j-b*u-theta*(D-g))+theta*gp*(A+Y)
    e, p = V+u*u/2+r, u*u/2-V+r/3+pressure
    return np.array([a*H, a**-2-2*mu/a**4-3*(1+e)*(e+p)-j*j, u,
                     force-slope-(1+theta)*u, out*out+u*u-4*H*r,
                     b*u, j-theta*(D-g), j, 1/a, a**3*j*j, a**3*out*out,
                     -theta*a**3*p])


def geometry(z):
    R, alpha, x1, x2, v1, v2 = z[12:18]
    rest = E0*(1+x1*x1+x2*x2+v1*v1+v2*v2)/2
    v = sqrt(1+R*R)*sinh(alpha+log(rest/E0))
    beta = sqrt(1+R*R+v*v)
    mu = 4*rest*(beta-rest/R**2)
    bs = beta+v-2*rest/R**2
    ds = bs/(z[0]*(1+energy(z)+z[1]))
    return rest, v, beta, mu, bs, ds


def early(factor, fine, original=False):
    """Independent donor ODE in donor proper time, followed by wall proper time."""
    angle = ANGLE0+factor*(ANGLE1-ANGLE0)
    beta0 = MU0/(4*E0)+E0/R0**2
    alpha = asinh(sqrt(beta0**2-1-R0**2)/sqrt(1+R0**2))
    z0 = [*arrive(), *([0.]*10), R0, alpha, cos(angle), sin(angle), 0., 0., MU0]
    duration = 4*pi/OMEGA

    def rhs(s, z):
        R, _, x1, x2, v1, v2 = z[12:18]
        rest, v, beta, mu, bs, ds = geometry(z)
        signal = -G1*v1-G2*v2
        j = ds*sqrt(E0/z[0]**3)*signal
        return [*(wall(z, mu, j, original=original)/ds), v,
                -R*beta/(1+R*R)-2*rest/R**3, OMEGA*v1, 4*OMEGA*v2,
                -OMEGA*x1+G1*signal/2, -4*OMEGA*x2+G2*signal/2,
                -2*E0*signal**2*bs]

    opts = dict(method='DOP853', rtol=4e-13 if fine else 3e-11, atol=5e-16 if fine else 2e-14)
    launch = solve_ivp(rhs, (0., duration), z0, max_step=duration/(480 if fine else 128), **opts)
    assert launch.success
    rays = np.asarray([geometry(z) for z in launch.y.T]).T
    mu = rays[3, -1]
    tail = launch.y[:12, -1]
    assert (min(launch.y[0]-launch.y[12]) > 0 and rays[4:].min() > 0
            and min(1+launch.y[12]**2-rays[3]/launch.y[12]**2) > 0
            and max(abs(launch.y[-1]-rays[3])) < 2e-8)
    assert max(launch.y[1]) < 0 and max(launch.y[2]) < WIDTH and tail[3] > 0

    def check(values, masses):
        a, H, _, _, r = values[:5]
        e = np.array([energy(z) for z in values.T])
        err = max(abs(H*H+1/a**2-masses/a**4-e*(2+e)))
        budget = max(abs(e-(values[9]+values[11])/a**3))
        assert err < 5e-10 and budget < 5e-10 and min(r) > -1e-13
        return max(err, budget)

    error = check(launch.y, rays[3])
    row = dict(factor=factor, energy=tail[9], missed=tail[10]/tail[9], mu=mu,
               tail_u=tail[3], tail_phi=tail[2], tail_r=tail[4])
    def gate(t, z): return z[2]-WIDTH-SHOULDER
    def reverse(t, z): return z[3]
    gate.terminal = reverse.terminal = True
    reverse.direction = -1
    climb = solve_ivp(lambda t, z: wall(z, mu, 0., original=original), (0., .2), tail,
                      max_step=6e-5 if fine else .00022, events=(gate, reverse), **opts)
    assert climb.status == 1 and max(climb.y[1]) < 0
    error = max(error, check(climb.y, mu))
    if len(climb.t_events[1]):
        assert climb.y[2, -1] < WIDTH
        row.update(turned=False, stop_time=climb.t[-1], stop_phi=climb.y[2, -1], residual=error)
        return row, {}

    def turn(t, z): return z[1]
    turn.direction = 1
    ends = {}
    for changed in ([False, True] if not original and factor in (0., 1.) else [False]):
        sol = solve_ivp(lambda t, z: wall(z, mu, 0., changed, original),
                        (climb.t[-1], 25.), climb.y[:, -1], events=turn,
                        max_step=.05 if fine else .12, **opts)
        assert sol.success and len(sol.t_events[0]) == 1 and min(sol.y[3]) > 0
        turn_state = sol.y_events[0][0]
        assert turn_state[2] < .08 and sol.y[1, -1] > 0
        error = max(error, check(sol.y, mu))
        end = sol.y[:, -1]
        assert abs(primitive(end[2])-end[5]) < 2e-10
        ends[changed] = end
        if not changed:
            row.update(turned=True, turn_time=sol.t_events[0][0], turn_a=turn_state[0],
                       turn_phi=turn_state[2], turn_conformal=turn_state[8],
                       a25=end[0], H25=end[1])
        else:
            assert abs(row['turn_a']-turn_state[0]) < 1e-8
    row['residual'] = error
    return row, ends


# Integrate B(phi)-B(STAR) directly to avoid a spurious constant from subtraction.
nodes, weights = np.polynomial.legendre.leggauss(10)


def beta_tail(x):
    s = np.log1p(x/STAR)
    p = STAR*np.exp(.5*s*(1+nodes))
    return .5*s*float(weights@(p*coupling(p)))


def late(end, mu, changed, fine):
    """After t=25 use the expanding Friedmann root and a stiff solver."""
    a, H, phi, u, r, B, D, A, eta = end[:9]
    assert phi > .16 and H > 0
    assert abs(beta_tail(phi-STAR)+B_STAR-primitive(phi)) < 3e-16
    d25 = D-int(changed)*B_STAR
    z0 = [log(a), phi-STAR, u, log(r), eta]

    def state(z):
        N, x, u, logr, eta = z
        d = d25*exp(3*(z0[0]-N))
        y, r = exp(-2*N), exp(logr)
        V = .5*M2*x*x
        e = V+u*u/2+r
        H = sqrt(e*(2+e)+y*(mu*y-1))
        return H, x, u, y, r, d, eta, e

    def rhs(t, z):
        H, x, u, y, r, d, eta, e = state(z)
        b = coupling(STAR+x)
        beta = beta_tail(x)+(0. if changed else B_STAR)
        out = -b*u-1.5*H*(beta+d)
        return (H, u, -(1+3*H+b*b)*u-M2*x-3*H*b*d, (out*out+u*u)/r-4*H, sqrt(y))

    sol = solve_ivp(rhs, (25., 12000.), z0, method='Radau' if fine else 'BDF',
                    dense_output=True, rtol=2e-10 if fine else 1e-8,
                    atol=[1e-11, 1e-15, 1e-17, 1e-11, 1e-11],
                    max_step=40 if fine else 70)
    assert sol.success and min(sol.y[1])+STAR > .16
    H, x, u, y, r, d, eta, e = state(sol.y[:, -1])
    assert mu >= 0 and 0 < y and mu*y < .5 and abs(x) < .1 and r > 0 and H > 0
    E = .5*(M2*x*x+u*u)
    result = dict(H=H, x=x, u=u, y=y, r=r, d=d, eta=eta, scalar_energy=E,
                  a25=a, H25=state(z0)[0])
    if changed:
        L = E+M2*(x*u+x*x/2)
        assert e+L+d*d < 1.9e-8 and H <= .0002
        ratio = (L+d*d)/r
        assert ratio < 1e-10
        # Integrate the analytic bounds on d arctan(aH) / d eta.
        angle = np.arctan2(H, sqrt(y))
        lo, hi = eta+angle/(1+3e-8), eta+angle/(1-3e-8)
        assert eta < 5 < lo and hi < 6.2
        result.update(S=e+L+d*d, time_ceiling=(H+3000*L+d*d)/y,
                      ratio=ratio, conformal_lower=lo, conformal_upper=hi)
    else:
        L = E+(3e-9*d)**2/8
        assert y <= K*K/16 and K/2 < H < .1 and abs(d) < B_STAR/8 and L < 1.25e-5
        assert eta+2*sqrt(y)/K < 5
        result.update(L=L, future_conformal_bound=2*sqrt(y)/K)
    times = np.geomspace(25., 12000., 160)
    return result, np.array([[t, state(sol.sol(t))[0]] for t in times])


def compare_rows(a, b):
    assert a.keys() == b.keys()
    for key in b:
        if key == 'residual':
            continue
        if key in ('d', 'y', 'time_ceiling', 'future_conformal_bound'):
            assert abs(a[key]/b[key]-1) < 3e-5, (key, a[key], b[key])
        else:
            assert np.isclose(a[key], b[key], atol=2e-10, rtol=2e-6), (key, a[key], b[key])


def calculate():
    rows, controls, outcomes = [], [], {}
    for i in range(-6, 11):
        f = i/4
        row, ends = early(f, True)
        rough, earlier = early(f, False)
        compare_rows(rough, row)
        rows.append(row)
        if f not in (0., 1.):
            continue
        ctrl, _ = early(f, True, original=True)
        # Archived #227 scan/results.json, both reference cases.
        a, t = [(4.599859541927459, 3.6314465790735535),
                (4.600828263046548, 3.5833682751644313)][int(f)]
        assert abs(ctrl['turn_a']-a) < 1e-8 and abs(ctrl['turn_time']-t) < 1e-7
        controls.append(ctrl)
        for changed in (False, True):
            info, trace = late(ends[changed], row['mu'], changed, True)
            check, check_trace = late(earlier[changed], rough['mu'], changed, False)
            compare_rows(check, info)
            err = max(abs(trace[:, 1]/check_trace[:, 1]-1))
            assert err < 3e-6
            info.update(max_relative_H_difference=float(err))
            name = ('offset' if f else 'center')+('_adjusted' if changed else '_base')
            outcomes[name] = info
    return dict(star=STAR, B_star=B_STAR, k=K, H_star=H_STAR, controls=controls, mixtures=rows,
                t12000=outcomes)


def check_against(actual, saved):
    if isinstance(actual, dict):
        assert actual.keys() == saved.keys()
        for key in actual:
            if key in ('residual', 'max_relative_H_difference'):
                assert actual[key] < (5e-10 if key == 'residual' else 3e-6)
            else:
                check_against(actual[key], saved[key])
    elif isinstance(actual, list):
        assert len(actual) == len(saved)
        for a, b in zip(actual, saved):
            check_against(a, b)
    elif isinstance(actual, (bool, np.bool_)):
        assert bool(actual) is saved
    else:
        tol = 5e-10 if abs(saved) >= 1e-6 else 1e-300
        assert np.isclose(actual, saved, rtol=3e-5, atol=tol), (actual, saved)


if __name__ == '__main__':
    import argparse
    if not __debug__:
        raise SystemExit('Assertions must be active')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Write a new record instead of comparing')
    args = parser.parse_args()
    results = calculate()
    if args.output:
        args.output.write_text(json.dumps(results, indent=2, sort_keys=True, allow_nan=False)+'\n')
    else:
        check_against(results, json.loads(Path(__file__).with_name('RESULTS.json').read_text()))
    print(sum(x['turned'] for x in results['mixtures']), 'of 17 turns, 2 archive controls, 4 late states checked')
