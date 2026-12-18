"""Local launch on the initial slice through the first correction in LIMIT.md."""
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'checkpoint_2026_12_15'/'incident'))
from receiver import MU, PATH, R0, WIDTH, path


def propagation(r):
    """Exterior, dust and core diagonals per receiver time, then U_i''/(2U_i')."""
    a, H = r.init[:2]
    R, m, md = r.R[0], r.m, PATH['m']
    bo, bi, speed = path(R)
    ds = r.ds[0]
    du = ds/(bo-speed)
    dui = r.dui[0]

    # Radial primitive in incident/TRANSMISSION.md.
    def P(radius, mass):
        numerator = (18*mass**2 + radius**4*(4*m*m+15*m-96*mass)
                     + radius**2*(11*m-6)*mass)
        return -radius/4 - numerator/(4*radius**3*(6*mass+m*radius**2))

    exterior = du*(P(a, MU)-P(R, MU))/2
    ho = 12*MU/(m*R**2+6*MU)
    dust = ds*(5*md/(2*R**3)+ho*(bo+speed)/R)
    core = dui*(P(R, 0.)-P(np.tan(-r.Ui[0]), 0.))/2

    # U_i' = U_w' (bo-speed)/(bi-speed), U_w' = 1/[a(H-beta)].
    # At activation beta' - H' = 4R(H-beta) - (1-2x)/a^2, R = radiation.
    X, d = r.init[4:6]
    radiation = (.5*X**2+d+R0)/(a/4.7)**4
    dw = -H+4*radiation-(1-2*MU/a**2)*du/a
    dbo = 2*md/R**3
    dv = (-bi*dbo-R)/speed
    log_ratio = (dbo-dv)/(bo-speed)-(-dbo-dv)/(bi-speed)
    slip = (dw-speed*ds*log_ratio)/2
    return exterior, dust, core, slip


def corrected(r, z, gate, *, arrival=False):
    """Return displacement and scaled derivative on an increasing grid from onset."""
    z = np.asarray(z, dtype=float)
    if z.ndim != 1 or z.size < 4 or z[0] != 0 or not np.all(np.diff(z) > 0):
        raise ValueError('Expected an increasing grid from zero with at least four points')

    def integral(f):
        return cumulative_simpson(f, x=z, initial=0.)

    a, H, _, _, X, d = r.init[:6]
    gamma, delta = .01, -2/3
    h = getattr(r, 'width', WIDTH)/(gamma*X**2)
    l = r.init[18]/(gamma*X**2)
    c = a/4.7
    F = 50*X/c**4
    radiation = (.5*X**2+d+R0)/c**4
    hm, beta = 4*radiation/3, -1-radiation
    k, x = r.m+3, MU/a**2
    q = r.m+6*x
    G = 1.5-12*x/q
    scale = h*F**2/(2*k*r.m/(9*a**3.5))
    B = k/(3*a*a*hm)
    S, Sp, I, J = gate(z)

    # Leading scalar response, including the regular forcing.
    D = l + 2*delta*h*z
    s = D*S + 2*h*I
    sp = D*Sp + (2/3)*h*S
    psi = D*I + (10/3)*h*J
    jp = -(2/3)*I*s
    j = integral(jp)
    M, Mp = j+I*psi, jp+S*psi+I*s
    T, Tp = -3*beta*j-B*M, -3*beta*jp-B*Mp
    Tpp = (2*beta-B/3)*(S*s+I*sp)-B*(Sp*psi+S*s)

    # First correction. Integrate the moving trigger by parts so only S' is needed.
    b = 4/3+delta
    decay = gamma+4*H
    D1 = (gamma-4*H)*l*z-8*H*delta*h*z*z
    D1p = (gamma-4*H)*l-16*H*delta*h*z
    U1p = -3*H*I-decay*z*S-gamma*z*z*Sp
    U1 = integral(U1p)
    s1 = (D1*S-gamma*z*z*D*Sp
          - integral(D1p*S+3*H*s+h*b*decay*z*S+2*h*gamma*z*z*Sp))
    psi1 = integral(s1)
    j1p = -4*H*j-(2/3)*(U1*s+I*s1)
    M1p = j1p+S*psi1+I*s1+U1p*psi+U1*s
    T1p = -3*beta*j1p-9*H*hm*(j+z*jp)-B*(M1p+2*H*(M+z*Mp))

    log_A = -(2+12*x/q)*H
    correction = T1p+3.5*H*z*Tp-((G-1)*beta+log_A)*T
    if arrival:
        # Retained and corrected I_w in receiver time, for independent checks.
        return scale*Tp, scale*(Tp+h*correction)
    exterior, dust, core, slip = propagation(r)
    correction += (exterior+dust+core)*T-slip*z*z*Tpp
    # Only the small correction uses numerical differentiation. Enforce
    # the zero initial slope of the smooth gate at the quiet front.
    slope = CubicSpline(z, correction, bc_type=((1, 0.), 'not-a-knot'))(z, 1)
    return scale*(Tp+h*correction), scale*(Tpp+h*slope)
