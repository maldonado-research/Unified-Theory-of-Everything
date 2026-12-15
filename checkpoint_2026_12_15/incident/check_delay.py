"""Rational timing bounds and a two-clock replay in the guarded shell model."""
from fractions import Fraction as Q
from math import atan, isclose, tan
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'memory'))
from memory import MU, PATH, trajectory

if not __debug__:
    raise RuntimeError("Enable assertions")


def bounds():
    # Extension from trigger saturation until the field reaches 0.04 W.
    a0, a1 = Q("4.699"), Q("4.7")
    D, T = Q(".00075"), Q(".000782")
    p = Q(".0000016")
    X = Q(".16088")*(a0/a1)**2*(1-Q(".01")*Q(".011"))-50*p
    assert X > Q(".160")
    low = Q(".160")*50*Q(".995")
    high, err = Q("8.2"), Q(".086")
    cmin = Q(".9978")
    assert Q(".162")*50/cmin**4 < high
    assert low-err > Q("7.87")
    phi_lo = low*Q(3,20)*D**2-err*T**2/2
    phi_hi = (high*Q(3,20)+err/2)*T**2
    assert phi_lo > Q(".000000645") and phi_hi < Q(".0000008")
    fast, slow = Q(".00018"), Q(".00025")
    duration = T+slow
    assert duration < Q(".00114")
    u = Q(".0058")
    assert Q(".0035")+(high+err)*slow < u
    assert 53000*p+3*Q(".017")*u+101*duration*u/cmin**4 < err
    assert phi_lo+Q(".0029")*slow+Q("7.87")*slow**2/2 > p
    assert phi_hi+Q(".0035")*fast+(high+err)*fast**2/2 < p

    # Guarded background, also allowing smooth changes to the trigger.
    tmax = Q(".011")
    assert Q(".0095")+duration < tmax
    a = Q("4.698")
    assert a0-a1*Q(".017")*tmax > a
    assert Q(".01303")+Q(".017")*6*Q(".014")*tmax < Q(".014")
    Hdot = 1/a**2+2*Q("9.402")/a**4+Q("1.014")*6*Q(".014")
    assert Q(".01348")+Hdot*tmax < Q(".017")
    assert Q(".0134")-Hdot*tmax > 0
    Umax = (Q(".0095")+duration)/(a*Q(".996"))
    assert Umax < Q(".002255")
    assert tmax/(a*Q(".996")) < Q(".003")
    slope = Q(".92")/Q("1.08")
    assert slope < Q(".983")/Q("1.017")
    gap = (Q("4.699")-Q("4.6966"))/(1+a1**2)
    assert 2*gap/slope*a*Q(".996") > Q(".00114")
    assert (Q("4.6931")-Q("4.64"))/(1+Q("4.6931")**2) > Umax
    assert Q("1.024")**2 > 1+1/Q("4.64")**2
    assert Q("1.024")*(Umax+Q(".0004")) < Q(".00272")

    # Central cutoff box. Use the inherited dust speed bound for the bootstrap.
    a0, a1 = Q("4.69950"), Q("4.69952")
    re0, re1 = Q("4.69512"), Q("4.69514")
    m0, m1 = Q(".489057"), Q(".489059")
    mu0, mu1 = Q("9.3959"), Q("9.3961")
    d0, d1 = Q(".0001924"), Q(".00019454")
    assert d0 < (a0-re1)/(1+a1**2-mu0/a1**2)
    assert (a1-re0)/(1+re0**2-mu1/re0**2) < d1
    tmax = Q(".001371")+duration
    Umax = tmax/(a*Q(".996"))
    r0 = Q("4.693")
    assert Umax < Q(".003")
    assert re0-Q(".16")*Q("23.1")*Umax/Q("1.08") > r0
    bi0, bi1 = mu0/(4*m1)+m0/re1**2, mu1/(4*m0)+m1/r0**2
    bo0, bo1 = mu0/(4*m1)-m1/r0**2, mu1/(4*m0)-m0/re1**2
    lo, hi = Q(".101"), Q(".107")
    assert bi0**2-1-re1**2 > (lo*bo1)**2
    assert bi1**2-1-r0**2 < (hi*bo0)**2
    assert Q(".001370")/(Q("4.7")*Q("1.014")*(1+hi))-d1 > Q(".000064")
    # First response to a query at cutoff.
    earliest = 2*d0*(1+lo)/(1-lo)*a*Q(".996")
    assert earliest > Q(".002205") == Q(".001371")+T+Q(".000052")
    assert Q(".001371")+Q(".00080") < earliest
    assert 1/a**2-2*mu0/Q("4.7")**4-4*Q(".012") < 0
    assert Q(".160")**2/2 > Q(".012")
    latest = 2*d1*(1+hi)/(1-hi)*Q("4.7")*Q("1.001")
    assert latest < Q(".00227") < Q(".001370")+D+fast


def central(refine):
    _, knots, (U,V,cut,vi), report = trajectory(0,refine,early=True)
    times = np.array([y[-1] for y in knots])
    re = knots[0][9]
    assert 4.69950 < knots[0][0] < 4.69952 and 4.69512 < re < 4.69514
    assert 9.3959 < MU < 9.3961 and .489057 < PATH['m'] < .489059
    m = PATH['m']
    assert .001370 < report['joins'][0] < .001371
    result = []
    # Independent quadratures in donor radius, with no inverse clock interpolation.
    def rates(r):
        bi = MU/(4*m)+m/r**2
        bo = bi-2*m/r**2
        k = (bi**2-1-r**2)**.5
        return (1/(k*(bo-k)),1/(k*(bo+k)),1/(k*(bi-k)))
    for i in np.searchsorted(times, report['joins'][:3]):
        r = knots[i][9]
        du,dv,dxi = [quad(lambda x:rates(x)[j],r,re)[0] for j in range(3)]
        T = (U[i]+cut[i])/2
        initial = tan(2*atan(r)-atan(re)-vi[i])
        assert abs(du-U[i]+U[0]) < 3e-12
        assert abs(dv-cut[i]+cut[0]) < 3e-12
        assert abs(tan(atan(re)-dxi)-initial) < 7e-11
        assert abs((du+dv)/2-PATH['last_ray_delay']-T) < 3e-12
        result.append([times[i],T,cut[i]-V[0],initial])
    assert result[0][1] > .000064
    assert result[0][2] < result[1][2] < 0 < result[2][2]
    assert result[0][3] > result[1][3] > result[2][3] > 4.64
    reply = brentq(PchipInterpolator(times,cut-V[0]),result[1][0],result[2][0],xtol=1e-16)
    assert .002205 < reply < .00227
    return np.array(result), reply


if __name__ == '__main__':
    bounds()
    coarse, t0 = central(1)
    fine, t1 = central(2)
    assert abs(t0-t1) < 1e-10 and isclose(t1, .00223636, abs_tol=1e-8)
    assert np.max(np.abs(coarse-fine)) < 1e-10
    print("Receiver time, donor static time, advanced margin, limiting initial radius")
    for row in fine:
        print(' '.join(f'{x:.11g}' for x in row))
    print("Cutoff reply",f'{t1:.11g}')
