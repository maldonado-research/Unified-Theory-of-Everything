"""Independent checks of the homogeneous pressure combinations.

The donor inputs and variables follow ../first_echo/check_independent.py.
Only the signed incident pulse is applied. No echoed wave is imposed.
The comoving energies W (wave) and Q (heat) evolve separately. Q here
is unrelated to the square root of the volume, written as a**1.5. The
state m vanishes for the original closure. After the pulse t is elapsed
proper time. The checks stop at the first mirror return or t=40.

K_wave = 4 r_wave / 3 + P_wave, K_heat = 4 r_heat / 3 + m u / 2.
K = K_wave + K_heat. The allocation fraction scales K_heat algebraically.
The launch gap is the minimum of K within the negative K_wave interval.
At first light K = 0, so there is no uniform positive lower bound.
Sign scans and local optimizations are numerical diagnostics.
"""

from math import asinh, cos, cosh, pi, sin, sinh, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar

E0, OMEGA = 0.9781151496823585, 1511.7043847258083
G1, G2 = 66.53692346204019, 116.64192840712242
A0, R0, MU0 = 4.7, .999*4.7, 4.7**2
HEIGHT, WIDTH, SHOULDER, M2 = .01272, .0012, .00003, .0025
STAR = WIDTH + SHOULDER/2 + sqrt(2*HEIGHT/M2)
CASES = [("center", .01452122900046797), ("offset", .09640482586421788)]


def coupling(phi):
    x = 1e6*phi
    return 95*(x*x+.01)**(-.1)/(1+(x/69)**2)


B_STAR = quad(lambda t: 1e-7*cosh(t)*coupling(1e-7*sinh(t)),
              0, asinh(1e7*STAR), epsabs=1e-16, epsrel=1e-13)[0]


def potential(phi):
    if phi <= WIDTH:
        x = phi/WIDTH
        return HEIGHT*x*x*(3-2*x), 6*HEIGHT*x*(1-x)/WIDTH
    if phi < WIDTH+SHOULDER:
        x = (phi-WIDTH)/SHOULDER
        d = sqrt(2*HEIGHT/M2)-SHOULDER*x**3*(1-x/2)
        return M2*d*d/2, -M2*d*x*x*(3-2*x)
    return M2*(phi-STAR)**2/2, M2*(phi-STAR)


def wall(z, mu, j, adjusted=False, string=False):
    a, H, phi, u, W, Q, B, D, A, eta, m = z[:11]
    x = min(1., max(0., (phi-.08)/.08))
    if not adjusted:
        x = 0.
    g, gp = B_STAR*x*x*(3-2*x), 6*B_STAR*x*(1-x)/.08
    C, b = (B+D)/2-g, coupling(phi)
    Z = b*u+3*H*C
    V, slope = potential(phi)
    r = (W+Q)/a**4
    e = V+u*u/2+r
    p = u*u/2-V+r/3+C*(2*j-Z)+(D-B)*b*u/2-gp*u*(A+D-B)
    F = b*(2*j-b*u-3*H*(D-g))+3*H*gp*(A+D-B)
    # m = -w_heat / a^(3/2). Variation at fixed w_heat gives
    # u*(-3*H*m/2) + 3*H*(m*u/2) = 0 in the extra power.
    p += m*u/2
    F -= 1.5*H*m
    return np.array([a*H, 1/a**2-2*mu/a**4-3*(1+e)*(e+p)-j*j,
                     u, F-slope-(1+3*H)*u, a**4*(j-Z)**2, a**4*u*u,
                     b*u, j-3*H*(D-g), j, 1/a, (u-1.5*H*m) if string else 0.])


def launch_rhs(s, z, string):
    a, H, phi, u, W, Q = z[:6]
    R, v, x, y, p, q, mu = z[11:]
    beta = sqrt(1+R*R+v*v)
    M = E0*(1+x*x+y*y+p*p+q*q)/2
    signal = -G1*p-G2*q
    bs = beta+v-2*M/R**2
    e = potential(phi)[0]+u*u/2+(W+Q)/a**4
    ds = bs/(a*(1+e+H))
    j = ds*sqrt(E0/a**3)*signal
    # Differentiate the donor rapidity relation using M' = -E0*signal^2/2.
    dv = -R-2*beta*M/R**3-beta*E0*signal**2/(2*M)
    return np.r_[wall(z, mu, j, string=string)/ds,
                 [v, dv, OMEGA*p, 4*OMEGA*q, -OMEGA*x+G1*signal/2,
                  -4*OMEGA*y+G2*signal/2, -2*E0*signal**2*bs]]


def check_constraint(states, mu):
    a, H, phi, u, W, Q = states[:6]
    e = np.array([potential(z)[0] for z in phi])+u*u/2+(W+Q)/a**4
    assert np.max(np.abs(H*H+a**-2-mu/a**4-e*(2+e))) < 5e-10


def illuminate(angle, method, string):
    delay = quad(lambda r: 1/(1+r*r-MU0/r**2), R0, A0)[0]
    light = brentq(lambda t: quad(lambda z: sqrt(MU0-z*z)/(MU0-z*z-z),
                                  0, t)[0]-delay, 0, .1, xtol=1e-16)
    a = sqrt(MU0-light*light)
    beta = MU0/(4*E0)+E0/R0**2
    v = sqrt(beta*beta-1-R0**2)
    z0 = np.r_[a, -light/a**2, np.zeros(9), R0, v, cos(angle), sin(angle), 0., 0., MU0]
    duration = 4*pi/OMEGA
    opts = dict(method=method, rtol=2e-12 if method == "DOP853" else 5e-11,
                atol=2e-16, dense_output=True)
    launch = solve_ivp(lambda s, z: launch_rhs(s, z, string), (0., duration), z0,
                       max_step=duration/500, **opts)
    assert launch.success
    R, v, x, y, p, q, masses = launch.y[11:]
    M = E0*(1+x*x+y*y+p*p+q*q)/2
    assert np.max(np.abs(masses-4*M*(np.sqrt(1+R*R+v*v)-M/R**2))) < 1e-8
    check_constraint(launch.y, masses)
    assert np.max(launch.y[2]) < WIDTH
    return launch


def indicators(H, u, rw, rh, beta, d, b, j, switch, m):
    # Expand the interaction pressure before adding the two radiation terms.
    pressure = (beta+d)*j-beta*b*u-.75*H*(beta+d)**2-switch
    wave = pressure+4*rw/3
    heat = 4*rh/3+m*u/2
    both = wave+heat
    return np.array([wave, both, both+u*u, heat])


def early(z, incident, adjusted=False):
    a, H, phi, u, W, Q, B, D, A, eta, m = z[:11]
    if incident:
        R, v, x, y, p, q, mu = z[11:]
        M = E0*(1+x*x+y*y+p*p+q*q)/2
        bs = np.sqrt(1+R*R+v*v)+v-2*M/R**2
        e = HEIGHT*(phi/WIDTH)**2*(3-2*phi/WIDTH)+u*u/2+(W+Q)/a**4
        j = bs*(-G1*p-G2*q)*np.sqrt(E0/a**3)/(a*(1+e+H))
    else:
        j = 0.
    f = np.clip((phi-.08)/.08, 0., 1.) if adjusted else 0.
    g, gp = B_STAR*f*f*(3-2*f), 6*B_STAR*f*(1-f)/.08
    return indicators(H, u, W/a**4, Q/a**4, B-g, D-g, coupling(phi), j,
                      gp*u*(A+D-B), m)


def measure_pulse(launch):
    def values(s):
        return early(launch.sol(s), True)

    grid = np.linspace(0., launch.t[-1], 16385)
    wave, both, total, heat = values(grid)
    assert both[0] == total[0] == 0.
    assert min(both[1:]) > 0. and min(total[1:]) > 0.
    assert min(heat[wave < 0]) > 0.
    brackets = np.flatnonzero(np.diff(wave < 0))
    assert len(brackets) == 2
    lo, hi = [brentq(lambda s: values(s)[0], grid[k], grid[k+1], xtol=1e-15)
              for k in brackets]

    def refine(series, fn):
        k = np.argmin(series)
        result = minimize_scalar(fn, bounds=(grid[k-1], grid[k+1]), method="bounded",
                                 options={"xatol": 1e-14})
        assert result.success and lo < result.x < hi
        return result

    dip = refine(wave, lambda s: values(s)[0])
    # Algebraic allocation only, without changing the background trajectory.
    ratio = np.divide(wave, heat, out=np.zeros_like(wave), where=wave < 0)

    def allocation(s):
        w, _, _, q = values(s)
        return w/q

    req = refine(ratio, allocation)
    gap = minimize_scalar(lambda s: values(s)[1], bounds=(lo, hi), method="bounded",
                          options={"xatol": 1e-14})
    assert gap.success and gap.fun > 0.
    return np.array([lo, hi, dip.x, dip.fun, req.x, -req.fun, gap.x, gap.fun])


def post(launch, adjusted, string, method):
    mu = launch.y[-1, -1]
    start = launch.y[:11, -1]

    def mirror(t, z):
        return z[9]-5.

    mirror.terminal = True
    mirror.direction = 1

    def bounce(t, z):
        return z[1]

    bounce.direction = 1

    sol = solve_ivp(lambda t, z: wall(z, mu, 0., adjusted, string),
                    (0., 40.), start, method=method, rtol=2e-12 if method == "DOP853" else 5e-11,
                    atol=2e-16, max_step=.025, dense_output=True, events=(mirror, bounce))
    assert sol.success and bool(sol.status) == string
    assert len(sol.t_events[1]) == 1
    check_constraint(sol.y, mu)

    def values(t):
        return early(sol.sol(t), False, adjusted)

    end = sol.t[-1]
    grid = np.unique(np.r_[sol.t, np.linspace(0., end, 16001)])
    wave, both, total, heat = values(grid)
    assert min(both) > 0. and min(total) > 0. and min(heat) > 0.

    def minimum(sample, index):
        i = np.argmin(sample)
        if i in (0, len(sample)-1):
            return grid[i], sample[i]
        result = minimize_scalar(lambda t: values(t)[index], bounds=(grid[i-1], grid[i+1]),
                                 method="bounded", options={"xatol": 1e-10})
        assert result.success
        return result.x, result.fun

    floors = np.array([minimum(wave, 0), minimum(both, 1)])
    roots = [brentq(lambda t: values(t)[0], grid[i], grid[i+1])
             for i in np.flatnonzero(np.diff(wave < 0))]
    final = sol.y[:, -1]
    endpoint = np.r_[end, final[:4], final[9], final[10], values(end)[1]]
    t0 = sol.t_events[1][0]
    bounce_point = np.r_[t0, sol.sol(t0)[[0, 2, 9]]]
    times = [t for t in (0., 1., 5., 25., 32., 35., 40.) if t <= end]
    fixed = np.array([np.r_[t, sol.sol(t)[:4], sol.sol(t)[10], values(t)[1]]
                      for t in times])
    return endpoint, bounce_point, floors, np.array(roots), fixed


def check_landmarks(name, string, adjusted, endpoint, floors, roots):
    if string:
        expected = {"center": (28.37794, 28.37884), "offset": (31.26363, 31.26106)}
        assert abs(endpoint[0]-expected[name][int(adjusted)]) < 2e-4
        assert abs(endpoint[5]-5.) < 1e-12 and endpoint[2] > 0.
        assert .08 < endpoint[3] < .16
        assert 3.4e-5 < floors[1, 1] < 3.6e-5
        if name == "offset" and adjusted:
            assert len(roots) == 1 and 28.29 < roots[0] < 28.30
            assert floors[0, 1] < -4e-7
            return
    else:
        assert endpoint[0] == 40. and endpoint[5] < 5.
        if name == "center" and not adjusted:
            np.testing.assert_allclose(roots, [30.78455, 33.61863], atol=2e-4)
            assert -1.06e-9 < floors[0, 1] < -1.05e-9
            return
    assert len(roots) == 0 and floors[0, 1] > 0.


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    np.set_printoptions(precision=11, linewidth=150)
    for name, angle in CASES:
        for string in (False, True):
            first = illuminate(angle, "DOP853", string)
            second = illuminate(angle, "Radau", string)
            pulse = measure_pulse(first)
            np.testing.assert_allclose(pulse, measure_pulse(second), rtol=2e-7, atol=2e-12)
            assert -8e-5 < pulse[3] < -4e-5
            if not string:
                target = .723975 if name == "center" else .424985
                assert abs(pulse[5]-target) < 2e-5
            print(name, "string" if string else "original")
            print("launch  s_lo s_hi s_min K_wave_min s_alloc fraction s_gap K_gap", pulse)
            for adjusted in (False, True):
                result = post(first, adjusted, string, "DOP853")
                control = post(second, adjusted, string, "Radau")
                for x, y in zip(result, control):
                    np.testing.assert_allclose(x, y, rtol=2e-6, atol=2e-13)
                endpoint, turn, floors, roots, fixed = result
                check_landmarks(name, string, adjusted, endpoint, floors, roots)
                print("adjusted" if adjusted else "base")
                print("turn  t a phi eta", turn)
                print("stop  t a H phi u eta m K", endpoint)
                print("post  t_min K_min for wave and combined", floors)
                print("wave zeros after pulse", roots)
                print("fixed times  t a H phi u m K", fixed)
    print("PASS  Pressure combinations through first echo or t=40")
