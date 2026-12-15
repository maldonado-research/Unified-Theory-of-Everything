"""Linear response to a marker pattern from the end of spherical loading.

The characteristic data use the vacuum extension described in TRANSFER.md.
Units are those of the archived central launch. Each perturbation is a
derivative with respect to the initial fractional marker coefficient.
"""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from numpy.polynomial import chebyshev as cheb

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'scalar'))
from characteristics import MU, ROW, bath, donor, paths, potential, tortoise
from autonomous import AREA, RISE, SEED, START, W

if not __debug__:
    raise RuntimeError("Enable assertions")

REFERENCE = paths.TURNS['center']
OFFSET = tortoise(4.7, MU)


def panels(n):
    """Differentiate and integrate a degree-n interpolant on the unit interval."""
    x = -np.cos(np.arange(n+1)*np.pi/n)
    basis = cheb.chebvander(x, n)
    eye = np.eye(n+1)
    deriv = cheb.chebval(x, cheb.chebder(eye)).T
    integrals = cheb.chebval(x, cheb.chebint(eye, lbnd=-1)).T
    inv = np.linalg.inv(basis)
    z = (x+1)/2
    D, I = 2*deriv@inv, .5*integrals@inv
    assert max(abs(D@(z**4)-4*z**3)) < 1e-10
    assert max(abs(I@(z**4)-z**5/5)) < 1e-12
    return z, D, I


def radial():
    q = np.linspace(0, .55, 2049)
    sol = solve_ivp(lambda t, r: -(1+r*r-MU/r**2), (0., q[-1]), [4.7],
                    t_eval=q, method='DOP853', rtol=2e-13, atol=1e-15)
    r = sol.y[0]
    assert min(r) > paths.horizon(MU)
    assert max(abs(tortoise(r, MU)-OFFSET+q)) < 1e-10
    return CubicSpline(q, r, extrapolate=False)


def couplings(phi, d, phase):
    """Return B=b/M and partial derivatives, g and g', and V''."""
    q = min(1., max(0., phi/W))
    v = max(0., (q-.04)/.96)
    y = min(1., max(0., (d-START)/RISE))
    gate = y*y*(3-2*y)
    B = bath.b_field(phi, d, 1., START, RISE, SEED, .04)
    Bphi = (60*AREA*v*(1-v)*(1-2*v)/(.96*W)**2
            -6*SEED*gate*q*(1-q)/W)
    Bd = SEED*6*y*(1-y)*(1-q)**2*(1+2*q)/RISE
    g = bath.g(phi)
    if phase == 0:
        Vpp = 6*donor.HEIGHT*(1-2*phi/donor.WIDTH)/donor.WIDTH**2
        gp = 0.
    elif phase == 1:
        w = (phi-donor.WIDTH)/donor.SHOULDER
        a = np.sqrt(2*donor.HEIGHT/donor.M2)-donor.SHOULDER*w**3*(1-w/2)
        Vpp = donor.M2*((w*w*(3-2*w))**2-6*a*w*(1-w)/donor.SHOULDER)
        gp = 3.5/(donor.SHOULDER*g)
    else:
        Vpp, gp = donor.M2, 0.
    return B, Bphi, Bd, g, gp, Vpp


def equations(ell):
    """Wall and material equations for a supplied value of partial_U Phi."""
    homogeneous = ell == 0
    k2 = ell*(ell+2)
    m = k2-3
    a0, H0 = ROW['a'], ROW['H']
    c0 = a0/4.7
    X0, d0, r0 = c0*c0*ROW['x'], c0**4*ROW['D'], c0**4*ROW['rho']
    y0 = np.zeros(21)
    y0[:9] = a0, H0, 0., 0., X0, d0, 0., 0., 0.
    y0[15:20] = 1., 0., -2*X0/3, -4*d0/3, 0.
    dr0 = -4*r0/3

    def wall(y, phase, incoming, observe=False):
        a, H, phi, u, X, d, Z, E, T = y[:9]
        Y, normal, chi, s, de, mom, N, dz, dx, dd, dE = y[9:20]
        c = a/4.7
        V, Vp = donor.potential(phi)
        B, Bphi, Bd, g, gp, Vpp = couplings(phi, d, phase)
        F = (X*B-g*Z)/c**4
        R = (X*X/2+d+r0+E)/c**4
        e = R+V+u*u/2
        hm = 4*R/3
        h = hm+u*u
        beta = -(1+e)
        Hd = a**-2-2*MU/a**4+3*beta*h
        frac = MU/a**2
        f = 1+a*a-frac
        background = [a*H, Hd, u, F-Vp-3*H*u, -.01*X-B*u,
                      .01*X*X, 100*(g*u-Z/c), g*Z*u, -a*beta/f]
        q = m+6*frac
        wave = a**1.5*q
        L = 1/(2*a*q)
        G = 1.5-12*frac/q
        D0 = q/(3*a**2)-1-frac/a**2
        U0 = 2*((G-1)*D0+(2*m-q+12*frac)/(3*a**2))
        K = k2/a**2
        J = mom-u*chi
        Ud, Vd = 1/(a*(-beta+H)), 1/(a*(-beta-H))
        w = 2*wave*Ud*incoming-normal+G*(beta+H)*Y
        shift = -L*w
        A = L*(-(D0+U0)*Y/2+(3*h+(.5-G)*beta)*normal+H*w)
        psi = -L*(D0*Y+beta*normal)
        psi_t = H*Y/(6*a**3)+3*beta*J+K*shift/3-H*A
        if homogeneous:
            # ell=0 cross-check only, in proper time with fixed spacetime mass.
            A = shift = 0.
            psi = -Y
            psi_t = -normal
            dnormal = -2*Y/a**2+8*frac*Y/a**2-3*h*de+3*beta*(de+u*s-Vp*chi+(de-u*s-Vp*chi)/3)
            w = normal
        else:
            dnormal = beta*w-6*a*q*J
        r = de-u*s-Vp*chi
        dp = u*s-Vp*chi+r/3
        dN = 3*psi_t+K*(mom/hm-shift)
        dB = Bphi*chi+Bd*dd
        dF = 4*F*N/3+(B*dx+X*dB-g*dz-gp*chi*Z)/c**4
        dchi = s+u*A
        slope = -3*H*s-(K+Vpp)*chi+3*u*psi_t+A*(F-Vp)+dF-u*K*shift
        de_t = -3*H*(de+dp)+3*h*psi_t+K*(J-h*shift)
        dmom = -3*H*mom-r/3-hm*A+F*chi
        lin = [w, dnormal, dchi, slope, de_t, dmom, dN,
               100*(g*dchi+gp*chi*u-(dz+Z*(A+N/3))/c),
               -.01*(dx+A*X)-B*dchi-u*dB, .01*(2*X*dx+A*X**2),
               (gp*chi*Z+g*dz)*u+g*Z*dchi, A]
        if observe:
            theta = -psi_t-H*A-K*(mom/hm-shift)/3
            constraint = normal-beta*Y+6*a**3*(de-3*H*J)
            if homogeneous:
                constraint = 2*H*normal+2*beta*de+(4*frac-2)*Y/a**2
            matter = r-hm*N-(X*dx+dd+dr0+dE)/c**4
            Rdot = -4*H*R-u*F
            pdot = u*(F-2*Vp-3*H*u)+Rdot/3
            ap = (-r/3+F*chi+(u*F-Rdot/3)*mom/hm)/hm
            at_turn = ((-beta-3*h)*de+3*beta*dp+2*m*psi/(3*a**2)
                       -K*ap/3-3*beta*pdot*theta/Hd)
            if homogeneous:
                at_turn = dnormal-3*beta*pdot*theta/Hd
            return np.array([theta, constraint, matter, de, dp, r, A, Hd, at_turn,
                             (r-Rdot*theta/Hd)/R, chi-u*theta/Hd, -theta/Hd, psi,
                             H*H-e*(2+e)-frac/a**2+1/a**2, pdot])
        return np.array(background+lin)
    return wall, y0


def integrate(ell, n, tol, span=.9, record=False, onset=False):
    """Advance the background and linear response together, splitting at joins."""
    homogeneous = ell == 0
    z, D, I = panels(n)
    radius = radial()
    wall, base = equations(ell)
    m = ell*(ell+2)-3
    a0 = base[0]
    r0 = (a0/4.7)**4*ROW["rho"]
    # The extension's last retarded time is U(0)+span.
    Uend = span-tortoise(a0, MU)
    y0 = np.r_[base, np.zeros(n+1)]
    phase = 0

    def rhs(t, y, observe=False):
        P = y[21:]
        if observe:
            return wall(y, phase, P[0], True)
        rates = wall(y, phase, P[0])
        if homogeneous:
            return np.concatenate((rates, np.zeros_like(P)))
        a,H,T,Y = y[0],y[1],y[8],y[9]
        wave = a**1.5*(m+6*MU/a**2)
        speed = a*H/(1+a*a-MU/a**2)
        Ud, Vd = rates[8]-speed, rates[8]+speed
        length = Uend-T+tortoise(a, MU)
        Phi = Y/wave+length*(I@P)
        radii = radius(OFFSET-tortoise(a, MU)+z*length/2)
        dP = Ud*(1-z)/length*(D@P)-.25*Vd*potential(radii, m)*Phi
        return np.concatenate((rates, dP))

    def event(index, value):
        def fn(t, y):
            return y[index]-value
        fn.direction = 1
        fn.terminal = True
        return fn

    t, y = 0., y0
    logs = []
    pieces = []
    for index, value, step, phase in [
            (5, START, .0004, 0), (5, START+RISE, .00006, 0),
            (2, .04*W, 1.e-5, 0), (2, W, 2.e-6, 0),
            (2, bath.CREST, .00012, 0), (2, bath.SHOULDER, .00005, 1),
            (1, 0., .012, 2)]:
        sol = solve_ivp(rhs, (t, 4.), y, method='DOP853', rtol=tol,
                        atol=1.e-40 if onset else tol*1.e-7, max_step=step, events=event(index, value),
                        dense_output=True)
        assert sol.status == 1 and sol.t[-1] > t
        pieces.append(sol.sol)
        t, y = sol.t[-1], sol.y[:, -1]
        logs.append((t, rhs(t, y, True)))
        if onset and len(logs) == 2:
            ti = logs[0][0]
            ai, Hi, _, _, Xi = pieces[0](ti)[:5]
            A2 = 3*SEED*Xi*(4.7/ai)**4*(.01*Xi**2/RISE)**2
            delay = 4*START/(3*.01*Xi**2)
            qi = m+6*MU/ai**2
            C = 2*A2**2*delay/9
            tau = 1.e-6
            state = pieces[1](ti+tau)
            chi, de = state[11], state[13]
            J = state[14]-state[3]*chi
            Delta = de-3*state[1]*J
            dp = rhs(ti+tau, state, True)[4]
            return np.array([chi/(-A2*delay*tau**3/3), dp/(-C*tau**5),
                             de/(Hi*C*tau**6/2), J/(C*tau**6/6),
                             Delta/(qi*C*tau**7/(42*ai**2)), state[9]/(qi*C*ai*tau**8/56)])
    assert abs(t-REFERENCE['end']) < 3.e-7
    assert abs(y[0]-REFERENCE['radius']) < 1.e-8
    assert Uend-y[8]+tortoise(y[0], MU) > 0
    obs = logs[-1][1]
    # Compare at the same scalar field value, before first possible return.
    te = logs[3][0]
    ye = pieces[3](te)
    ae, He, pe, ue, Xe, de_label, Ze, Ee = ye[:8]
    Re = (.5*Xe**2+de_label+r0+Ee)/(ae/4.7)**4
    he = ue*ue+4*Re/3
    Je = ye[14]-ue*ye[11]
    Fe = -bath.g(pe)*Ze/(ae/4.7)**4
    dt = -ye[11]/ue
    relative = (logs[3][1][5]+(-4*He*Re-ue*Fe)*dt)/Re
    report = dict(ell=ell, turn=t, energy=obs[3], pressure=obs[4]+obs[14]*obs[11],
                  acceleration=obs[8], material=obs[9], field=obs[10],
                  proper_shift=obs[11]+y[20], potential=obs[12],
                  release_shift=dt+ye[20], release_density=ye[13]-3*He*he*dt,
                  release_comoving=ye[13]-3*He*Je, release_material=relative)
    if record:
        times = np.linspace(0., t, 241)
        def sample(v):
            j = np.searchsorted([s[0] for s in logs], v)
            return rhs(v, pieces[j](v), True)
        delta = .0002
        secant = sum(w*sample(t-j*delta)[0] for j, w in enumerate([25,-48,36,-16,3]))/(12*delta)
        ddH = -3*np.sqrt(1+y[0]**-2-MU/y[0]**4)*obs[14]
        other = secant-obs[6]*obs[7]-ddH*obs[0]/obs[7]
        traces = np.stack([sample(v) for v in times])
        report['errors'] = dict(acceleration=abs(other-obs[8]), **{
            label: float(max(abs(np.concatenate((traces[:,k], [s[1][k] for s in logs])))))
            for label,k in [('junction',1),('material',2),('background',13)]})
        report['times'] = times.tolist()
        report['expansion'] = traces[:,0].tolist()
        report['joins'] = [j for j,_ in logs]
    return report


def run():
    result = {'rate': 100, 'marker': 'derivative at zero initial contrast',
              'extension': 'vacuum with zero outgoing data on the initial incoming ray',
              'rows': []}
    for ell in (2,12,20,48):
        runs = [integrate(ell, n, tol, span=span, record=True)
                for n,tol,span in ((12,3e-9,.9), (24,3e-11,.9), (40,1e-12,.97))]
        row = runs[-1]
        outputs = ('energy','pressure','material','proper_shift','acceleration',
                   'field','potential','release_density','release_comoving',
                   'release_material','release_shift')
        diff = {}
        for label, trial in zip(('coarse','middle'), runs[:2], strict=True):
            diff[label] = {k: abs(trial[k]/row[k]-1) for k in outputs}
            print(ell, label, 'relative differences', *[f'{k}={v:.3g}' for k,v in diff[label].items()])
            assert max(diff[label].values()) < (.002 if label=='coarse' else 2e-5)
        row['differences'] = diff
        print(ell, 'diagnostics', row['errors'], flush=True)
        assert row['errors']['acceleration'] < 1.e-8
        assert max(row['errors'][k] for k in ('junction','material','background')) < 1.e-11
        assert row['release_comoving'] > 0
        assert abs(row['joins'][3]-REFERENCE['exit']) < 1.e-9
        result['rows'].append(row)
    return result


if __name__ == '__main__':
    output = run()
    path = HERE/'PYTHON_REFERENCE.json'
    if sys.argv[1:] == ['--record']:
        path.write_text(json.dumps(output, allow_nan=False, indent=2)+'\n')
    elif not sys.argv[1:]:
        expected = json.loads(path.read_text())
        for k in ('rate','marker','extension'):
            assert expected[k] == output[k]
        for row, ref in zip(output['rows'], expected['rows'], strict=True):
            assert row.keys() == ref.keys() and row['ell'] == ref['ell']
            for name in row.keys()-{'differences','errors'}:
                np.testing.assert_allclose(row[name],ref[name],rtol=5e-6,atol=1e-11)
        print('Marker response and two independent constraints passed')
    else:
        raise SystemExit('usage: transfer.py [--record]')
