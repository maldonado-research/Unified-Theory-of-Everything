"""First scalar round trip, Doppler factor, junction and comoving response."""
from fractions import Fraction as Q
import math
from pathlib import Path
import sys

from scipy.optimize import brentq
import sympy as s

if not __debug__:
    raise RuntimeError("Enable assertions")

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'checkpoint_2026_12_14'/'tensor'))
import paths


def bounds():
    # Uniform launch brackets and the pressureless continuation.
    m0, m1 = Q(".489057"), Q(".489059")
    mu0, mu1 = Q("9.391"), Q("9.402")
    r0, r1 = Q("4.68"), Q("4.6966")
    a0, a1 = Q("4.69"), Q("4.7")
    F = 1+a1*a1
    d0 = (Q("4.699")-r1)/F
    d1 = (a1-Q("4.6931"))/(1+r0**2-mu1/r0**2)
    assert 0 < d0 < d1 < Q(".0004")
    assert Q("4.6931")-Q(".16")*F*Q(".0034") > r0
    blo, bhi = mu0/(4*m1)+m0/r1**2, mu1/(4*m0)+m1/r0**2
    assert Q("4.59") < mu0/(4*m1)-m1/r0**2 < mu1/(4*m0) < 5
    assert blo**2-1-r1**2 > (5*Q(".08"))**2
    assert bhi**2-1-r0**2 < (Q("4.59")*Q(".16"))**2
    assert (1+a0**2-mu1/a0**2)/(a1*Q("1.016")) > Q("4.69")
    assert F/a0 < Q("4.93")
    Ti = Q(".0095")/Q("4.69")
    lo = Q("1.08")*d0/Q(".92")
    hi = (Q("1.16")*d1+Q(".16")*Ti)/Q(".84")
    assert Ti+hi < Q(".003")
    assert (Ti+2*hi)*Q("4.93") < Q(".044")
    assert Q(".00112") < 2*lo*Q("4.69")/Q("1.017")
    assert 2*hi*Q("4.93") < Q(".00811")
    assert (Q(".84")/Q("1.16"))*a0/(a1*Q("1.016")) > Q(".71")
    assert (Q(".92")/Q("1.08"))*(a1*Q("1.033"))/(a0*Q(".983")) < Q(".90")


def zero(expr):
    assert s.cancel(expr) == 0, expr


def algebra():
    # Junction calculation with radial functions differentiated explicitly.
    k, a, mu, h, H, beta, pdot = s.symbols("k2 a mu h H beta pdot")
    x = mu/a**2
    K = k/a**2
    f = 1+a**2-x
    q = k-3+6*x
    D = q/(3*a**2)-f.diff(a)/(2*a)
    G = s.Rational(3, 2)+a*q.diff(a)/q
    L = 1/(2*a*q)
    U = 2*((G-1)*D-a*D.diff(a)-q/(3*a**2))
    half = s.Rational(1, 2)
    Az = L*(3*h+(half-G)*beta)
    Ay = -L*(D+U)/2 + beta*Az
    Hd = (1-2*x)/a**2+3*beta*h
    Ld = a*H*L.diff(a)
    zero(G+half-2*(k-3)/q)
    zero(D+f/a**2-K/3)
    zero((Ld*H+L*Hd-Ay-L*(G+half)*K/3).expand().subs(beta**2, H**2+f/a**2))
    zero(h*H/(2*a**3)-q*h*L*H/a**2)
    # Jhat' from momentum conservation for arbitrary instantaneous data.
    J, de, dp, Y, w = s.symbols("J de dp Y w")
    hd = pdot-3*H*h
    Delta = de-3*H*J
    A = Ay*Y-6*a**3*Az*Delta+L*H*w
    Jhat_d = (-3*H*J-dp-h*A + (hd*L*H+h*Ld*H+h*L*Hd)*Y+h*L*H*w)
    pred = ((pdot/h-3*H)*(J+h*L*H*Y)-(dp+pdot*J/h)
            +h*L*(G+half)*K*Y/3+6*a**3*h*Az*Delta)
    zero((Jhat_d-pred).expand().subs(beta**2, H**2+f/a**2))

    # Exact evolution for comoving density on the entire smooth branch.
    normal = beta*Y-6*a**3*Delta
    psic = -L*(D*Y+beta*normal)-H*J/h
    W = q/a**2*(J+h*L*H*Y)
    Wd = (q/a**2).diff(a)*a*H*(J+h*L*H*Y)+q/a**2*Jhat_d
    predicted = ((pdot/h-7*H)*W+3*h*(3*h+beta)*Delta
                 -q/a**2*(dp+pdot*J/h)-2*h*(k-3)*psic/a**2)
    zero((Wd-predicted).expand().subs(beta**2, H**2+f/a**2))
    # Only terms proportional to w can contribute at first order in Y.
    u, R, Vp, force = s.symbols("u R Vp F")
    psi_dot = -L*(K/3+H**2)
    shift, lapse = -L, H*L
    dN = 3*psi_dot-K*shift
    du = 3*u*psi_dot+(force-Vp)*lapse-u*K*shift
    dR = 4*R*dN/3-force*u*lapse
    dp_lead = u*du-Vp*u*lapse+dR/3
    zero(du-(-3*H*u+force-Vp)*lapse)
    zero(dR-(-4*H*R-u*force)*lapse)
    zero(dp_lead-(u*(force-2*Vp-3*H*u)+(-4*H*R-u*force)/3)*lapse)
    # Leading comoving pressure ratio for the echo increment.
    Delta, p_c, B, Delta_d, chi, s_c = s.symbols("Delta p_c B Delta_d chi s_c")
    psi_d = (Delta_d+3*H*(Delta+p_c))/(3*h)+K*B/3
    du_source = 3*u*psi_d-u*K*B
    zero(du_source.diff(Delta_d)-u/h)
    zero(du_source.diff(B))
    dn_source = 3*psi_d + K*(3*u*chi/(4*R)-B)
    zero(dn_source.diff(Delta_d)-1/h)
    zero(dn_source.diff(B))
    dp = u*s_c-Vp*chi+(Delta-u*s_c-Vp*chi)/3
    ratio = (u**2+4*R/9)/(u**2+4*R/3)
    zero((dp.subs({s_c:u*Delta/h, chi:0})-ratio*Delta).subs(h,u**2+4*R/3))

    # Differentiate the general response and check the two integrals.
    t, n, y = s.symbols('t n y', positive=True)
    coeff = h*(G+half)*K*y/(6*a**3*(n+1)*(n+2))
    zero(s.diff(coeff*t**(n+2), t, 2) - q/a**2*h*L*(G+half)*K*y*t**n/3)
    psi = -L*K*y/3
    zero(coeff+2*h*(k-3)*psi/(a**2*(n+1)*(n+2)))
    # Local proper derivatives and leading reflected master traces.
    Vw, Vd, Uw, Ud, I, sigma, g = s.symbols('Vw Vd Uw Ud I sigma g')
    B = 8*I*(Vd/Vw)**8
    doppler = Vd*Uw/(Ud*Vw)
    y9 = 2*g*sigma*I*doppler**8*(Uw/Ud)/9
    zero(9*y9-2*g*(sigma*B/8)*(Uw/Ud)**9)
    zero(8*2*g*I*doppler**8-2*g*B*(Uw/Ud)**8)


def central(fine):
    history = paths.history('center', fine)
    row = paths.LAUNCH['center']
    mu = history.mu
    X = row['x']*(row['a']/4.7)**2
    d = row['D']*(row['a']/4.7)**4
    onset = -50*math.log1p(-2*(2.4e-6-d)/X**2)
    aw, donor = history.wall, history.donor

    def root(fn):
        return brentq(fn, 0., .004, xtol=1.e-16)

    def x(radius):
        return paths.tortoise(radius, mu)

    def rays(t):
        Ti = root(lambda T: aw(T)[2]-t)
        Td = root(lambda T: T+x(donor(T)[0])-Ti-x(aw(Ti)[0]))
        Tr = root(lambda T: T-x(aw(T)[0])-Td+x(donor(Td)[0]))
        return Ti, Td, Tr, aw(Tr)[2]

    Ti, Td, Tr, ret = rays(onset)
    ai, vi, _ = aw(Ti)
    ar, vr, _ = aw(Tr)
    rd, wd, _ = donor(Td)

    def null_rates(r, v):
        beta = math.sqrt((1+r**2-mu/r**2)/(1-v*v))
        return 1/(beta*(1+v)), 1/(beta*(1-v))

    Vwi = null_rates(ai, vi)[1]
    Uwr = null_rates(ar, vr)[0]
    Ud, Vd = null_rates(rd, wd)
    D = Vd*Uwr/(Ud*Vwi)
    eps = 1.e-7
    assert abs(2*eps/(rays(onset+eps)[3]-rays(onset-eps)[3])-D) < 5.e-8
    assert .71 < D < .9 and .00112 < ret-onset < .00811
    Xi = X*math.exp(-.01*onset)
    T = 4*2.4e-6/(.03*Xi**2)
    A2 = 3*50*Xi*(4.7/ai)**4*(.01*Xi**2/2.e-7)**2
    C = 2*A2**2*T/9
    I = C/(56*math.sqrt(ai))
    sigma = 3*history.m/(2*rd**3)
    q = 20*22-3+6*mu/ar**2
    g = ar**1.5*q
    Y9 = 2*g*sigma*I*D**8*(Uwr/Ud)/9
    Psi9 = -(20*22/ar**2)*Y9/(6*ar*q)
    delta11_per_h = (2*(20*22-3)/q)*(20*22/ar**2)*Y9/(6*ar**3*10*11)
    return [onset, Ti, Td, Tr, ret, ret-onset, D, Uwr/Ud, I, sigma, Y9, Psi9,
            delta11_per_h]


if __name__ == '__main__':
    bounds()
    algebra()
    coarse, fine = central(False), central(True)
    for v, w in zip(coarse, fine, strict=True):
        assert math.isclose(v, w, rel_tol=2.e-7), (v,w)
    for value, ref in zip(fine, (
            .001370047395, .000287838208, .000555408677, .000815907572, .003883474287,
            .002513426892, .830608487, .910288459, 3.77368492e10, .00709573448,
            5.49485495e10, -8.83399611e7, 3.17845755e7), strict=True):
        assert math.isclose(value, ref, rel_tol=3.e-7)
    print("First scalar reception", ' '.join(f'{x:.11g}' for x in fine))
