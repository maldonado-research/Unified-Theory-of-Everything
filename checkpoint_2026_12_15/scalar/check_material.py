"""Scalar matter checks. Run with SymPy and assertions enabled."""
from sympy import Matrix, Rational as Q, cancel, diff, expand, symbols, zeros

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def check_equations():
    # One pair suffices in each additive rotation/work identity.
    H, Hd, c, g, V, Vp, Vpp, u, k2 = symbols("H Hd c g V Vp Vpp u k2")
    w, l, Y, pi, label = symbols("Omega lambda Y pi Q")
    y, dp, q, N, chi, s, v = symbols("dY dpi dQ N chi s v")
    A, B, Psid = symbols("A B4 Psid")
    E = (Y**2+pi**2)/2
    R = (label+E)/c**4
    hm = 4*R/3
    h = hm+u**2
    F = -g*l*Y/c**4
    m = hm*v
    J = m-u*chi
    r = hm*N+(q+Y*y+pi*dp)/c**4
    de, pressure = u*s+Vp*chi+r, u*s-Vp*chi+r/3
    dF = 4*F*N/3-g*l*y/c**4
    chidot = s+u*A
    Ndot = 3*Psid+k2*(v-B)
    ydot = l*g*chidot-w*(dp+pi*(A+N/3))/c
    dpdot = w*(y+Y*(A+N/3))/c
    sdot = -3*H*s-(k2+Vpp)*chi+3*u*Psid+(F-Vp)*A+dF-k2*u*B
    mdot = -3*H*m-r/3-hm*A+F*chi
    rdot = -4*H*r+hm*Ndot-F*chidot-u*dF
    flow = {V: Vp*u, Vp: Vpp*u, u: F-Vp-3*H*u, H: Hd, c: H*c,
            Y: l*g*u-w*pi/c, pi: w*Y/c, label: 0,
            chi: chidot, s: sdot, N: Ndot, q: 0, y: ydot, dp: dpdot}

    def dt(expr):
        return sum(diff(expr, x)*rate for x, rate in flow.items())

    def variation(expr):
        dx = {c: -c*N/3, Y: y, pi: dp, label: q, u: s, V: Vp*chi}
        return sum(diff(expr, x)*z for x, z in dx.items())

    assert expand(dt(E)-l*g*Y*u) == 0
    assert expand(dt(R)+4*H*R+u*F) == 0
    assert expand(variation(R)-r) == 0
    assert expand(variation(F)-dF) == 0
    assert expand(variation(u**2/2+V+R)-de) == 0
    assert expand(variation(u**2/2-V+R/3)-pressure) == 0
    for x in (Y, pi):
        assert expand(dt({Y: y, pi: dp}[x])-A*flow[x]-variation(flow[x])) == 0

    # Time flux -a^3(u+s-3u Psi), spatial flux a grad(chi+B4 u).
    dbox = -sdot-3*H*s+3*u*Psid+A*(flow[u]+3*H*u)-k2*(chi+u*B)
    assert expand(dbox-Vpp*chi+dF) == 0
    assert expand(dt(r)-rdot) == 0
    assert expand(dt(de)+3*H*(de+pressure)-3*h*Psid-k2*(J-h*B)) == 0
    assert expand(mdot-dt(u*chi)+3*H*J+pressure+h*A) == 0
    assert expand(dt(u**2/2-V+R/3).subs(H, 0)-2*u*(F/3-Vp)) == 0

    # Arbitrary infinitesimal change of time slicing of the background.
    T, Td = symbols("T Td")
    gauge = {A: -Td, B: T, Psid: Hd*T+H*Td, v: T, N: 3*H*T,
             chi: -u*T, s: -flow[u]*T, y: -flow[Y]*T, dp: -flow[pi]*T, q: 0}

    def shifted(expr):
        return expand(expr.xreplace(gauge))

    for z, dz in ((R, r), (F, dF), (u**2/2+V+R, de), (u**2/2-V+R/3, pressure)):
        assert expand(shifted(dz)+dt(z)*T) == 0
    for z, rhs in ((Y, ydot), (pi, dpdot), (u, sdot)):
        assert expand(shifted(rhs)+dt(flow[z])*T+flow[z]*Td) == 0
    assert expand(shifted(chidot)+flow[u]*T+u*Td) == 0
    assert expand(shifted(mdot)-dt(hm)*T-hm*Td) == 0
    assert expand(shifted(Ndot)-3*(Hd*T+H*Td)) == 0
    assert expand(shifted(J)-h*T) == 0
    # Losing either the shift in the wave equation or the local clock fails.
    assert shifted(sdot+k2*u*B)-shifted(sdot) != 0
    assert shifted(ydot+w*pi*N/(3*c))-shifted(ydot) != 0

    # Check the reduced exponential state separately.
    Z, z = symbols("Z z")
    F0, dF0 = -g*Z/c**4, -g*(z+4*Z*N/3)/c**4
    zdot = 100*(g*chidot-(z+Z*(A+N/3))/c)
    Zdot = 100*(g*u-Z/c)
    assert expand(zdot-A*Zdot-variation(Zdot)-diff(Zdot, Z)*z) == 0
    assert expand(variation(F0)+diff(F0, Z)*z-dF0) == 0

    # A stress-invisible displacement. Align the first axis with lambda,
    # retaining arbitrary total R (all orthogonal energy is in 'label').
    eps = symbols("eps")
    same_stress = {chi: 0, s: 0, y: eps, dp: 0, q: 0, v: 0, A: 0, B: 0,
                   N: -eps*Y/(c**4*hm), Psid: 0, H: 0}
    assert all(cancel(z.xreplace(same_stress)) == 0 for z in (r, de, pressure, J))
    force = -eps*g/c**4*(l-(l*Y)**2/(l*(label+E)))
    assert cancel(dF.xreplace(same_stress)-force) == 0
    assert cancel(dt(pressure).xreplace(same_stress)-2*u*force/3) == 0
    # Stress derivative identities with fixed zero metric perturbations.
    de0, dp0, dp1, j0 = symbols("de0 dp0 dp1 j0")
    jdot = -3*H*j0-dp0
    edot = -3*H*(de0+dp0)+k2*j0
    flow.update({de0: edot, j0: jdot, dp0: dp1, k2: -2*H*k2})
    null = {H: 0, de0: 0, j0: 0, dp0: 0}
    assert expand(dt(jdot).xreplace(null)+dp1) == 0
    assert expand(dt(edot).xreplace(null)) == 0
    assert expand(dt(dt(edot)).xreplace(null)+(6*Hd+k2)*dp1) == 0

    # Exact compensation of the initial internal energy by the marker.
    base, change = symbols("base change", positive=True)
    frac = (base/(base+change))**Q(3, 4)
    assert cancel(frac**Q(4, 3)*(base+change)-base) == 0
    assert cancel(diff(frac, change).subs(change, 0)*eps*Y
                  + 3*eps*Y/(4*base)) == 0
    # Here hm times the second time derivative of v is -rdot/3.
    pressure_rate = 2*u*force/3
    assert cancel(-rdot.xreplace(same_stress)/3-pressure_rate/2) == 0


def local_gravity():
    # Jets in the analytic family with unit lapse and vanishing shift.
    H, Hd, e, p, pd, k, curvature = symbols("H Hd e p pd k curvature")
    de, dp, dp1, dp2, j, psi, psi1 = symbols("de dp dp1 dp2 j psi psi1")
    v, vd, hm = symbols("v vd hm")
    h = e+p
    dR6 = (1-2*e-3*p)*de-3*(1+e)*dp
    flow = {
        H: Hd, e: -3*H*h, p: pd, k: -2*H*k, curvature: -2*H*curvature,
        de: -3*H*(de+dp)+3*h*psi1+k*j, dp: dp1, dp1: dp2,
        j: -3*H*j-dp, psi: psi1, psi1: -4*H*psi1+curvature*psi-dR6,
        v: vd, vd: dp1/(2*hm),  # this last jet is needed only on the slice
    }

    def dt(expr):
        return sum(diff(expr, x)*rate for x, rate in flow.items())

    def initial(expr):
        return expand(expr.subs({H: 0, psi: 0, psi1: 0, dp: 0, de: 0,
                                 j: 0, v: 0, vd: 0}))

    assert initial(dt(psi1)) == initial(dt(de)) == initial(dt(j)) == 0
    assert initial(dt(dt(psi1))-3*(1+e)*dp1) == 0
    assert initial(dt(dR6)+3*(1+e)*dp1) == 0
    assert initial(dt(dt(dt(de)))-(9*h*(1+e)-6*Hd-k)*dp1) == 0
    assert initial(dt(dt(-psi1-k*v/3))+(3*(1+e)+k/(6*hm))*dp1) == 0
    assert 9*Q('.00102')*Q('1.016') < 6*Q('.00226')+8/Q('4.7')**2


def check_energy():
    k, mu2, omega = symbols("k mu2 Omega")
    # Principal wave, acoustic and internal blocks in the squared norm.
    A, S = zeros(6), zeros(6)
    A[0, 1], A[1, 0] = 1, -(k**2+mu2)
    A[2, 3], A[3, 2] = k**2, -Q(1, 3)
    A[4, 5], A[5, 4] = -omega, omega
    S[0, 0], S[1, 1] = k**2+mu2, 1
    S[2, 2], S[3, 3] = 1, 3*k**2
    S[4, 4], S[5, 5] = 1, 1
    assert A.T*S + S*A == zeros(6)
    # Integration by parts for the past drive uses an orthogonal flow.
    I = Matrix([[0, -1], [1, 0]])
    assert I.T == -I and I.T*I == S[4:6, 4:6]


def check_bounds():
    lo, hi, g, gl = Q('.966'), Q('1.224'), Q('2.829'), Q('2.828')
    trigger = Q('2.4e-6')
    assert gl**2 < 8 < g**2
    assert 4*trigger/(3*hi**4) > Q('1.4e-6')
    assert Q('4.542')/Q('4.7') > lo
    G = 1/Q('4.7')**2-2*Q('9.391')/Q('4.7')**4
    assert 0 < G < Q('.0068') and Q('.0134')/G > Q('1.97')
    assert Q('4.824')/lo < Q('5.5')
    assert Q('.044')/lo < Q('.046')
    err = Q('.001')*Q('.162')
    Fs = Q('.007925')
    assert lo**4*Fs > g*err
    for z in (4, 22):
        assert 100*(g/lo**2-z)+g*z*z < -50
    assert (Q('.41')-Q('.046'))*50 > 22-4
    D = Q('.8868')
    assert 1-4*g/100 > D
    assert Q('.008')+g*err/lo < Q('.0086')
    assert lo**3*Fs-g*err/lo > Q('.0066')
    assert 8/(D*lo**3) < Q('10.1')
    assert (Q('1.97')-Q('.044'))*8 > 15
    assert (Q('1.97')-Q('.41'))*Q('10.1') > 15
    Llo, Lhi = Q('.00065'), Q('.001076')
    assert Q('.0086')/8+Q('.028')/2**15 < Lhi
    assert Q('.0066')/Q('10.1')*(1-Q(1, 2**15)) > Llo
    assert Lhi/D < Q('.001214')
    Zmax = Q('.00502')
    assert 4*Q('.001214')+err < Zmax
    assert g*Zmax/lo**4 < Q('.01631')
    slope = Q('.0000032')
    assert 2*Llo*(Fs-Q('.01631')/3) > slope
    curvature = 3*Q('.0068')*2*Q('.00051')
    assert slope/curvature > Q('.15')
    assert 2*slope**2 > Q('.00099')**2*curvature
    L = Q('9.9')
    assert (100*(1-Q(2, 2**599))-Q('.373'))*(1-Q('1e-8')) > L**2
    assert 100*(1+Q('1e-8')) < 101
    contrast = L-Zmax**2/(L*trigger)
    assert 2*Llo*gl*contrast/3 > Q('.010')


if __name__ == '__main__':
    check_equations()
    local_gravity()
    check_energy()
    check_bounds()
    print("Material equations, gauge shifts, pressure fold, hidden stress and norm checks passed")
