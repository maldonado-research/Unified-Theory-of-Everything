"""Nonlinear uniform marker check and causal timing for the central pulse."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from transfer import MU, ROW, REFERENCE, bath, donor, paths, tortoise, integrate


def nonlinear(scale):
    """Vary n in the homogeneous system using physical rather than comoving stores."""
    def rhs(t, y):
        a, H, p, u, x, D, rho, Z, E = y
        c = a/4.7/scale**(1/3)
        b = bath.b_field(p,D,1/c**2,bath.START,bath.RISE,bath.SEED,.04)
        V, slope = donor.potential(p)
        g = bath.g(p)
        R = x*x/2+D+rho+E/c**4
        e = V+u*u/2+R
        return (a*H, a**-2-2*MU/a**4-(1+e)*(3*u*u+4*R), u,
                x*b-slope-3*H*u-g*Z/c**4, -b*u-(2*H+.01)*x, .01*x*x-4*H*D,
                -4*H*rho, 100*(g*u-Z/c), g*Z*u)

    t = 0.
    y = [ROW['a'],ROW['H'],0.,0.,ROW['x'],ROW['D'],ROW['rho'],0.,0.]
    for index, target, step in [(2,bath.W,3e-6),(2,bath.CREST,4e-5),
                                (2,bath.SHOULDER,8e-6),(1,0.,.004)]:
        def event(t, y):
            return y[index]-target
        event.direction = 1
        event.terminal = True
        sol = solve_ivp(rhs, (t,4.), y, method='DOP853', max_step=step, events=event,
                        atol=1e-18, rtol=5e-13)
        assert sol.status == 1
        t, y = sol.t[-1], sol.y[:,-1]
    a,H,p,u,x,D,rho,Z,E = y
    R = x*x/2+D+rho+E/(a/4.7/scale**(1/3))**4
    V = donor.potential(p)[0]
    return np.array([t, p, rhs(t,y)[1], R+V+u*u/2, R/3-V+u*u/2, np.log(R)])


def causal():
    """First possible radial echo of a perturbation starting at the trigger."""
    history = paths.history()
    def hit(fun):
        return brentq(fun, 0., history.end, xtol=1.e-15)
    gate = hit(lambda T: history.wall(T)[2]-REFERENCE['start'])
    advanced = gate+tortoise(history.wall(gate)[0], MU)
    contact = hit(lambda T: T+tortoise(history.donor(T)[0], MU)-advanced)
    outgoing = contact-tortoise(history.donor(contact)[0], MU)
    arrival = hit(lambda T: T-tortoise(history.wall(T)[0], MU)-outgoing)
    assert gate < contact < arrival
    return history.wall(arrival)[2]


def run():
    echo = causal()
    print('First possible echo', echo)
    assert .0038834 < echo < .0038836 and REFERENCE['exit'] < echo < REFERENCE['crest']
    r = integrate(0, 8, 1.e-12, record=True)
    keys = ('proper_shift','field','acceleration','energy','pressure','material')
    linear = np.array([r[k] for k in keys])
    print('Uniform tangent',linear,'errors',r['errors'])
    assert max(r['errors'].values()) < 1.e-10
    for h in (.0002, .0001):
        fd = (nonlinear(1+h)-nonlinear(1-h))/(2*h)
        print('Paired solves',h,fd,'relative difference',fd/linear-1)
        np.testing.assert_allclose(fd, linear, rtol=3.e-6 if h > .0001 else 1.e-6, atol=1.e-12)
    early = integrate(20, 12, 3.e-13, onset=True)
    print('Early coefficient ratios', early)
    assert np.max(abs(early-1)) < .002


if __name__ == '__main__':
    run()
