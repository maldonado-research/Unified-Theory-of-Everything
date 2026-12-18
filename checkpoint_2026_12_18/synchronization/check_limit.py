"""Test the two activation scalings and the first correction in LIMIT.md."""
from copy import copy

import numpy as np
import sympy as sy

from next_order import corrected, propagation
from predict import gate
import receiver as rr

if not __debug__:
    raise RuntimeError("Enable assertions")


def algebra():
    z, h, l, H, gamma, S, Sp, Spp, I = sy.symbols("z h l H gamma S Sp Spp I")
    delta = sy.Rational(-2, 3)
    b = delta+sy.Rational(4, 3)
    D = l+2*delta*h*z
    D1 = (gamma-4*H)*l*z-8*H*delta*h*z*z
    t = sy.Symbol('t')  # tags the next order, leaving l and h independent
    X = 1-t*gamma*z
    volume = 1-4*t*H*z
    dd = D-t*2*delta*gamma*h*z**2
    sigma = D*S+2*h*I
    assert sy.expand(sigma.diff(z)+sigma.diff(I)*S+sigma.diff(S)*Sp-D*Sp-h*b*S) == 0
    assert sy.expand((dd*volume-X*(D+t*D1)).diff(t).subs(t, 0)) == 0

    # Differentiate the integrated answer back to the local scalar source.
    correction = D1*S-gamma*z**2*D*Sp
    local = (correction.diff(z)+correction.diff(S)*Sp+correction.diff(Sp)*Spp
             -D1.diff(z)*S-3*H*sigma-h*b*(gamma+4*H)*z*S-2*h*gamma*z*z*Sp)
    source = (volume*X*(h*b*(S-t*gamma*z*z*Sp)+dd*(Sp-t*gamma*z*z*Spp))
              -3*t*H*sigma)
    assert sy.expand(local-source.diff(t).subs(t, 0)) == 0
    assert sy.expand(local-source.diff(t).subs(t, 0)+2*h*gamma*z*z*Sp) != 0

    # The readout and its clock term, evaluated without a time discretization.
    k, a, m, q, beta, hm, K = sy.symbols("k a m q beta hm K", positive=True)
    gain = 2*q/(3*a**2)*k*m/(3*a**3*q**2)*a**sy.Rational(3, 2)*q
    assert sy.simplify(gain-2*k*m/(9*a**sy.Rational(7, 2))) == 0
    j = -l*I**2/3
    T = -3*beta*j-K*(j+l*I**2)/(3*hm)
    assert sy.expand(T.diff(I)*S-2*l*(beta-2*K/(9*hm))*I*S) == 0
    j0, j1, M0, M1 = sy.symbols('j0 j1 M0 M1')
    theta = (-3*(beta+3*t*H*hm*z)*(j0+t*j1)
             - K*(1-2*t*H*z)*(M0+t*M1)/(3*hm*(1-4*t*H*z)))
    assert sy.expand(theta.diff(t).subs(t, 0)+3*beta*j1+9*H*hm*z*j0
                     +K*(M1+2*H*z*M0)/(3*hm)) == 0


def compare(r, shrink, scaled):
    # Same activation state. In the second direction compensate the change
    # in delta d(0) by the passive radiation perturbation. Only the unused
    # radiation diagnostic assumes the original split. The evolution uses de.
    r = copy(r)
    old = rr.WIDTH, rr.DURATION
    try:
        rr.WIDTH, rr.DURATION = np.array(old)/shrink
        r.width = rr.WIDTH
        r.t = np.linspace(0., rr.DURATION, r.n+1)
        r.init = r.init.copy()
        if scaled:
            r.init[18] /= shrink
        h = r.width/(.01*r.init[4]**2)
        exact = r.solve()[0][0]
        retained, second = corrected(r, r.t/h, gate, arrival=True)
        return np.array([max(abs(y-exact))/max(abs(exact)) for y in (retained, second)])
    finally:
        rr.WIDTH, rr.DURATION = old


def test():
    algebra()
    r = rr.Receiver(20, .025, 800)
    assert r.init[15] == 1 and r.init[18] == -4*r.init[5]/3
    assert rr.donor.potential(0) == (0., 0.)
    assert r.law(0., r.init[5], 0)[:3] == (0., 0., 0.)
    exterior, dust, core, slip = propagation(r)
    assert min(exterior, dust, core) > 0.
    numerical = (-3*r.dui[0]+4*r.dui[1]-r.dui[2])/(4*r.dui[0]*r.t[1])
    assert abs(numerical-slip) < 2e-8
    baseline = compare(r, 1, False)
    print('original width, retained and corrected', baseline)
    assert .00311 < baseline[0] < .00313 and .00321 < baseline[1] < .00324
    for scaled in (False, True):
        errors = np.array([compare(r, n, scaled) for n in (32, 64, 128)])
        print('scaled direction' if scaled else 'fixed activation', errors)
        assert np.all(np.isfinite(errors))
        assert np.all(errors > 0.)
        assert np.all((errors[:-1, 1]/errors[1:, 1] > 3.6)
                      & (errors[:-1, 1]/errors[1:, 1] < 4.4))
        assert errors[-1, 1] < errors[-1, 0]/3
    print('Activation limits, clock slip and direct corrected arrival checks passed')


if __name__ == '__main__':
    test()
