"""Check the early history available to the first echo.

Uses the two adjusted reference inputs in ../wave_capture/NUMERICS.md.
The donor variables are radial velocity and integrated mass parameter.
After launch the independent variable is conformal time. W and Q record
comoving wave energy and heat separately. This never advances past the
first echo and does not prove an interval enclosure of any trajectory.
"""

from math import asinh, cos, cosh, pi, sin, sinh, sqrt, tan

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

E0, OMEGA = 0.9781151496823585, 1511.7043847258083
G1, G2 = 66.53692346204019, 116.64192840712242
A0, R0, MU0 = 4.7, .999*4.7, 4.7**2
HEIGHT, WIDTH, SHOULDER, M2 = .01272, .0012, .00003, .0025
STAR = WIDTH + SHOULDER/2 + sqrt(2*HEIGHT/M2)
# name, donor angle, nominal cutoff eta, W and Q acceptance windows
CASES = [
    ("center", .01452122900046797, 1.14384290947, (.01858, .01861), (.295, .297)),
    ("offset", .09640482586421788, 1.11056831472, (.02606, .02609), (.280, .282)),
]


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


def wall(z, mu, j):
    # First ten components evolve in proper time. The last one is eta.
    a, H, phi, u, W, Q, B, D, A, eta = z[:10]
    x = min(1., max(0., (phi-.08)/.08))
    g, gp = B_STAR*x*x*(3-2*x), 6*B_STAR*x*(1-x)/.08
    C, b = (B+D)/2-g, coupling(phi)
    Z = b*u+3*H*C
    V, slope = potential(phi)
    r = (W+Q)/a**4
    e = V+u*u/2+r
    p = u*u/2-V+r/3+C*(2*j-Z)+(D-B)*b*u/2-gp*u*(A+D-B)
    F = b*(2*j-b*u-3*H*(D-g))+3*H*gp*(A+D-B)
    return np.array([a*H, 1/a**2-2*mu/a**4-3*(1+e)*(e+p)-j*j,
                     u, F-slope-(1+3*H)*u, a**4*(j-Z)**2, a**4*u*u,
                     b*u, j-3*H*(D-g), j, 1/a])


def launch_rhs(s, z):
    a, H, phi, u, W, Q = z[:6]
    R, v, x, y, p, q, mu = z[10:]
    beta = sqrt(1+R*R+v*v)
    M = E0*(1+x*x+y*y+p*p+q*q)/2
    signal = -G1*p-G2*q
    bs = beta+v-2*M/R**2
    e = potential(phi)[0]+u*u/2+(W+Q)/a**4
    ds = bs/(a*(1+e+H))
    j = ds*sqrt(E0/a**3)*signal
    # Differentiate the donor rapidity relation using M' = -E0*signal^2/2.
    dv = -R-2*beta*M/R**3-beta*E0*signal**2/(2*M)
    return np.r_[wall(z, mu, j)/ds,
                 [v, dv, OMEGA*p, 4*OMEGA*q, -OMEGA*x+G1*signal/2,
                  -4*OMEGA*y+G2*signal/2, -2*E0*signal**2*bs]]


def check_constraint(states, mu):
    a, H, phi, u, W, Q = states[:6]
    e = np.array([potential(z)[0] for z in phi])+u*u/2+(W+Q)/a**4
    assert np.max(np.abs(H*H+a**-2-mu/a**4-e*(2+e))) < 5e-10


def run(case, method):
    name, angle, cutoff, w_range, q_range = case
    delay = quad(lambda r: 1/(1+r*r-MU0/r**2), R0, A0)[0]
    light = brentq(lambda t: quad(lambda z: sqrt(MU0-z*z)/(MU0-z*z-z),
                                  0, t)[0]-delay, 0, .1, xtol=1e-16)
    a = sqrt(MU0-light*light)
    beta = MU0/(4*E0)+E0/R0**2
    v = sqrt(beta*beta-1-R0**2)
    z0 = np.r_[a, -light/a**2, np.zeros(8), R0, v, cos(angle), sin(angle), 0., 0., MU0]
    duration = 4*pi/OMEGA
    opts = dict(method=method, rtol=2e-12 if method == "DOP853" else 5e-11,
                atol=2e-16, dense_output=True)
    launch = solve_ivp(launch_rhs, (0., duration), z0, **opts, max_step=duration/500)
    assert launch.success
    R, v, x, y, p, q, masses = launch.y[10:]
    M = E0*(1+x*x+y*y+p*p+q*q)/2
    assert np.max(np.abs(masses-4*M*(np.sqrt(1+R*R+v*v)-M/R**2))) < 1e-8
    check_constraint(launch.y, masses)
    mu = masses[-1]
    start = launch.y[:10, -1]
    # d tau / d eta = a. The retained heat never enters the return integral.
    tail = solve_ivp(lambda eta, z: z[0]*wall(z, mu, 0.), (start[9], 2.),
                     start, **opts, max_step=.001)
    assert tail.success and np.max(np.abs(tail.t-tail.y[9])) < 1e-10
    check_constraint(tail.y, mu)
    W, Q = tail.sol(cutoff)[4:6]
    W2 = tail.y[4, -1]
    assert w_range[0] < W < w_range[1] and q_range[0] < Q < q_range[1]
    assert tail.sol(cutoff)[2] < .08 < tail.y[2, -1]
    assert W <= W2 < 1
    fraction = start[4]/W
    assert .995 < fraction < 1.
    s99 = brentq(lambda s: launch.sol(s)[4]-.99*W, 0, duration, xtol=1e-16)
    eta99 = launch.sol(s99)[9]
    assert 0. < eta99 < start[9] < .002
    # R is the conformal derivative of w=a^(3/2)(D-B).
    # Integrate p minus w so the forcing no longer differentiates w.
    # This independent check never uses the reconstructed signed R samples.
    def track(z, eta, y, rate):
        w = z[0]**1.5*(z[7]-z[6])
        v = tan(cutoff-eta)
        p = w+y[0]
        return rate*np.array([-1.5*v*p,2.25*v*p*p,4.5*v*v*p*p])
    def transport(s,y):
        z = launch.sol(s)
        return track(z,z[9],y,launch_rhs(s,z)[9])
    aux = dict(method='DOP853', rtol=3e-11,atol=2e-16)
    p1 = solve_ivp(transport,(0,duration),np.zeros(3),max_step=duration/192,**aux)
    p2 = solve_ivp(lambda t,y:track(tail.sol(t),t,y,1.),(start[9],cutoff),
                   p1.y[:,-1],max_step=.003,**aux)
    assert p1.success and p2.success
    final = tail.sol(cutoff)
    shift, clock, size = p2.y[:,-1]
    endpoint = shift+final[0]**1.5*(final[7]-final[6])
    import json
    from pathlib import Path
    rows = json.loads(Path(__file__).with_name('RESPONSE.json').read_text())[name]['cases']
    expected = [rows[0][k] for k in ('p_end','clock_coefficient','radius_squared_coefficient')]
    np.testing.assert_allclose([endpoint,clock,size],expected,rtol=3e-6,atol=1e-12)
    np.testing.assert_allclose(-3*endpoint**2,rows[1]['clock_coefficient'],rtol=6e-6,atol=1e-14)
    print(f"{name} {method}  cutoff={cutoff:.11f}  W={W:.12g}  Q={Q:.12g}  "
          f"W(2)={W2:.12g}  pulse_end={start[9]:.10g}  "
          f"pulse_fraction={fraction:.10g}  eta99={eta99:.10g}")
    return W, Q, W2, start[9], fraction, eta99


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for case in CASES:
        first = run(case, "DOP853")
        second = run(case, "Radau")
        np.testing.assert_allclose(first, second, rtol=2e-7, atol=2e-12)
    print("PASS  Adjusted wave energy, separate heat and early emission times")
